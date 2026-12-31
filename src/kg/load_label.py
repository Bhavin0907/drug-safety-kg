"""Phase 2 step 2.8: load FDA-label relations (step 2.6) into Neo4j as edges with provenance.

Input: data/processed/label_relations.parquet (one row per relation, collapsed over its evidence
sentences). Every relation that survives the exclusions below becomes one edge with source "FDA label";
nothing is merged with the curated or FAERS edges (Novelty 1: the same fact from two sources is two edges).

Exclusions, applied in this order and counted:
  combination_label    relation from a combination-product label (decision 2026-12-29: flagged, not loaded)
  ambiguous_end        subject or object maps to more than one identifier
  outcome_of           OUTCOME_OF rows are not edges; affirmed ones are folded into the INTERACTS_WITH edge
                       of the same label, partner and sentence as outcome_pt_keys
  non_drug_subject     target relations (INHIBITS, INDUCES, METABOLIZED_BY) whose subject is a class
  self_interaction     INTERACTS_WITH whose partner is the label drug itself
  no_node              an end has no node in the graph (no new nodes are created here)

Edges written (relationship type: endpoints):
  CAUSES               Drug -> Reaction
  CONTRAINDICATED_IN   Drug -> Condition (MedDRA PT via Condition.meddra_pt, DrugCentral concept via
                       Condition.dc_concept_ids)
  INTERACTS_WITH       Drug -> Drug stored lower -> higher RxCUI, as for DrugCentral (direction carries
                       no meaning; label_rxcui records whose label states it); Drug -> DrugClass
  INHIBITS, INDUCES, METABOLIZED_BY   Drug -> Target
Negated relations are loaded with polarity = "negated"; every claim reader excludes them
(src/kg/common.py affirmed(), tests/test_negation_guard.py).

Re-runnable: each (type, "FDA label") is deleted and re-created; nodes and other sources are untouched.
After a load run, in order: term_filter.py --label-contraindications, then confidence.py --source "FDA label".
Counts go to docs/kg/label_load_counts.json (committed) and logs/kg_load_label.log.
"""
from __future__ import annotations

import json
import subprocess
from collections import Counter

import pandas as pd

from src.extract.dictionaries import norm_key
from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging
from src.kg.common import EVIDENCE_CLASS, delete_edges, driver, write
from src.kg.load_curated import lists_ok

log = get_logger("kg_load_label")
SOURCE = "FDA label"
COUNTS = REPO_ROOT / "docs" / "kg" / "label_load_counts.json"
TARGET_RELS = {"INHIBITS", "INDUCES", "METABOLIZED_BY"}
LOADED_RELS = ["CAUSES", "CONTRAINDICATED_IN", "INTERACTS_WITH", *sorted(TARGET_RELS)]
EDGE_Q = ("UNWIND $rows AS r MATCH (a:{la} {{{ka}: r._a}}) MATCH (b:{lb} {{{kb}: r._b}}) "
          "CREATE (a)-[e:{rel}]->(b) SET e = r, e.source_date = date(r.source_date) REMOVE e._a, e._b")
KEYS = {"Drug": "rxcui", "Reaction": "pt_key", "Condition": "condition_id", "Target": "target_id",
        "DrugClass": "class_id"}


def node_maps(s) -> dict:
    """Identifier (as written by Phase 2) -> graph node key, per label; None marks an identifier with
    several candidate nodes."""
    def add(m, k, v):
        m[k] = v if m.get(k, v) == v else None
    drug, cond, react, klass, target = {}, {}, {}, {}, {}
    for r in s.run("MATCH (d:Drug) RETURN d.rxcui AS k, coalesce(d.merged_rxcuis, []) AS m"):
        add(drug, f"rxcui:{r['k']}", r["k"])
        for x in r["m"]:
            add(drug, f"rxcui:{x}", r["k"])
    for r in s.run("MATCH (c:Condition) RETURN c.condition_id AS k, c.meddra_pt AS pt, "
                   "coalesce(c.dc_concept_ids, []) AS dc"):
        if r["pt"]:
            add(cond, f"pt:{norm_key(r['pt'])}", r["k"])
        for x in r["dc"]:
            add(cond, f"dc_concept:{int(x)}", r["k"])
    for r in s.run("MATCH (x:Reaction) RETURN x.pt_key AS k"):
        react[f"pt:{r['k']}"] = r["k"]
    for r in s.run("MATCH (x:DrugClass) RETURN x.class_id AS k"):
        klass[r["k"]] = r["k"]
    for r in s.run("MATCH (x:Target) RETURN x.target_id AS k"):
        target[r["k"]] = r["k"]
    # Phase 2 writes DrugCentral DDI classes by numeric id; the graph keys them by name (Phase 3)
    dc = pd.read_parquet(PROCESSED / "dict_classes.parquet", columns=["norm_ids", "norm_name"]).explode("norm_ids")
    dc = dc[dc.norm_ids.astype(str).str.startswith("dc_ddiclass:")].drop_duplicates()
    for i, name in zip(dc.norm_ids, dc.norm_name):
        k = f"dc_ddiclass:{name}"
        if k in klass:
            add(klass, i, k)
    return {"Drug": drug, "Condition": cond, "Reaction": react, "DrugClass": klass, "Target": target}


def object_label(rel: str, okey: str) -> str:
    if rel == "CAUSES":
        return "Reaction"
    if rel == "CONTRAINDICATED_IN":
        return "Condition"
    if rel in TARGET_RELS:
        return "Target"
    return "Drug" if okey.startswith("rxcui:") else "DrugClass"


def sentences(ids) -> set[str]:
    return {e.rsplit(":", 1)[0] for e in ids}


def fold_outcomes(r: pd.DataFrame, react: dict) -> pd.Series:
    """For every INTERACTS_WITH row: pt_keys of affirmed OUTCOME_OF rows of the same label and partner that
    share an evidence sentence with it."""
    out = r[(r.rel_type == "OUTCOME_OF") & (r.polarity == "affirmed") & ~r.is_combination]
    by = {}
    for set_id, partner, okey, ev in zip(out.set_id, out.subject_key, out.object_key, out.evidence_ids):
        pk = react.get(okey)
        if pk:
            by.setdefault((set_id, partner), []).append((sentences(ev), pk))
    res = {}
    for i, set_id, okey, ev in zip(r.index, r.set_id, r.object_key, r.evidence_ids):
        sent = sentences(ev)
        res[i] = sorted({pk for s, pk in by.get((set_id, okey), []) if s & sent})
    return pd.Series(res, dtype=object)


def main() -> None:
    start_logging(log)
    r = pd.read_parquet(PROCESSED / "label_relations.parquet")
    log.info("label relations: %d (relations version %s, extractor %s)", len(r), sorted(r.relations_version.unique()),
             sorted(r.extractor_version.unique()))
    excl = Counter()
    with driver() as d, d.session() as s:
        maps = node_maps(s)
        log.info("node maps: %s", {k: len(v) for k, v in maps.items()})

        ddi = r.rel_type == "INTERACTS_WITH"
        r["outcome_pt_keys"] = None
        r.loc[ddi, "outcome_pt_keys"] = fold_outcomes(r, maps["Reaction"]).reindex(r.index[ddi])

        def drop(mask, why):
            nonlocal r
            for t, n in r[mask].groupby(["rel_type", "polarity"]).size().items():
                excl[(why, *t)] += int(n)
            log.info("excluded %-17s %6d", why, int(mask.sum()))
            r = r[~mask]

        drop(r.is_combination, "combination_label")
        drop(r.ambiguous_object | r.ambiguous_subject | r.object_key.str.contains("|", regex=False)
             | r.subject_key.str.contains("|", regex=False), "ambiguous_end")
        drop(r.rel_type == "OUTCOME_OF", "outcome_of")
        drop(r.rel_type.isin(TARGET_RELS) & ~r.subject_key.str.startswith("rxcui:"), "non_drug_subject")
        if not r.subject_key.str.startswith("rxcui:").all():
            raise SystemExit("subjects other than drugs left after the exclusions")
        r = r.assign(la="Drug", lb=[object_label(t, o) for t, o in zip(r.rel_type, r.object_key)])
        r["_a"] = r.subject_key.map(maps["Drug"])
        r["_b"] = [maps[lb].get(o) for lb, o in zip(r.lb, r.object_key)]
        drop(ddi.reindex(r.index) & (r._a == r._b) & r._a.notna(), "self_interaction")
        drop(r._a.isna() | r._b.isna(), "no_node")

        # Drug-Drug interactions: lower -> higher RxCUI, as the DrugCentral ingredient edges
        dd = (r.rel_type == "INTERACTS_WITH") & (r.lb == "Drug")
        r["label_rxcui"] = r._a
        swap = pd.Series(False, index=r.index)
        swap[dd] = r._a[dd].astype(int) > r._b[dd].astype(int)
        r.loc[swap, ["_a", "_b"]] = r.loc[swap, ["_b", "_a"]].to_numpy()

        version = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                 cwd=REPO_ROOT).stdout.strip()
        if subprocess.run(["git", "status", "--porcelain", "src/kg/load_label.py"], capture_output=True, text=True,
                          cwd=REPO_ROOT).stdout.strip():
            version += "-dirty"                  # the loader differs from the commit named
        e = pd.DataFrame({
            "edge_id": r.relation_id, "source": SOURCE, "source_version": "openFDA SPL set " + r.set_id + " v" + r.version,
            "source_date": pd.to_datetime(r.source_date, format="%Y%m%d").dt.strftime("%Y-%m-%d"),
            "source_date_basis": "label effective_time", "source_ref": r.set_id, "spl_id": r.spl_id,
            "label_version": r.version, "evidence_class": EVIDENCE_CLASS[SOURCE],
            "extraction_method": "rules (Phase 2 steps 2.5-2.6)", "extractor_version": r.extractor_version,
            "relations_version": r.relations_version, "loader_version": version,
            "rule_ids": r.rule_ids, "evidence_ids": r.evidence_ids, "n_evidence": r.n_evidence,
            "sections": r.sections, "any_highlights": r.any_highlights, "polarity": r.polarity,
            "certainty": r.certainty, "ddi_type": r.ddi_type, "significance": r.significance, "placebo": r.placebo,
            "population_ids": r.population_ids, "object_text": r.object_text, "label_rxcui": r.label_rxcui,
            "outcome_pt_keys": r.outcome_pt_keys, "_a": r._a, "_b": r._b,
            "rel_type": r.rel_type, "la": r.la, "lb": r.lb})
        for c in ["rule_ids", "evidence_ids", "sections", "population_ids"]:
            e[c] = e[c].map(list)
        if e.edge_id.duplicated().any():
            raise SystemExit("duplicate relation_id")

        loaded = Counter()
        for rel in LOADED_RELS:
            delete_edges(s, rel, SOURCE, log)
        for (rel, la, lb), g in e.groupby(["rel_type", "la", "lb"], sort=True):
            g = g.drop(columns=["rel_type", "la", "lb"])
            if rel == "INTERACTS_WITH":
                g["outcome_pt_keys"] = g.outcome_pt_keys.map(lambda v: list(v) if v is not None else [])
            else:
                g = g.drop(columns=["outcome_pt_keys"])
            if rel != "INTERACTS_WITH":
                g = g.drop(columns=["ddi_type", "significance", "label_rxcui"])
            if rel == "CONTRAINDICATED_IN":
                # flags of config/confidence.yaml flag_penalties; both are DrugCentral data-quality checks
                g["combination_carryover"] = False      # by construction: combination-label relations are not loaded
                # indication_overlap stays unset until term_filter.py --label-contraindications has run, so an
                # unrun check cannot pass for a negative one (confidence.py stops on an unset flag)
                g["indication_overlap_status"] = "not_checked"
            lists_ok(g, f"{rel} {la}->{lb}")
            n = write(s, EDGE_Q.format(la=la, ka=KEYS[la], lb=lb, kb=KEYS[lb], rel=rel), g, log, f"{rel} {la}->{lb}")
            for pol, k in g.polarity.value_counts().items():
                loaded[(rel, la, lb, pol)] += int(k)
            log.info("%s %s->%s: %d edges", rel, la, lb, n)

        got = {(x["t"], x["p"]): x["n"] for x in s.run(
            "MATCH ()-[e]->() WHERE e.source = $s RETURN type(e) AS t, e.polarity AS p, count(e) AS n", s=SOURCE)}
    want = Counter()
    for (rel, _, _, pol), n in loaded.items():
        want[(rel, pol)] += n
    if dict(want) != got:
        raise SystemExit(f"graph counts {got} differ from loaded {dict(want)}")
    ddi_rows = e[e.rel_type == "INTERACTS_WITH"]
    out = {
        "input_relations": int(len(pd.read_parquet(PROCESSED / "label_relations.parquet", columns=["relation_id"]))),
        "excluded": [{"reason": k[0], "rel_type": k[1], "polarity": k[2], "n": v} for k, v in sorted(excl.items())],
        "loaded": [{"rel_type": k[0], "from": k[1], "to": k[2], "polarity": k[3], "n": v} for k, v in sorted(loaded.items())],
        "loaded_total": int(sum(loaded.values())),
        "interactions_with_outcomes": int((ddi_rows.outcome_pt_keys.map(lambda v: len(v) if v is not None else 0) > 0).sum()),
        "labels": int(e.source_ref.nunique()),
        "loader_version": version,
    }
    COUNTS.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    log.info("loaded %d edges from %d labels; counts in %s", out["loaded_total"], out["labels"],
             COUNTS.relative_to(REPO_ROOT))


if __name__ == "__main__":
    main()
