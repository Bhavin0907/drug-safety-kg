"""Phase 3 cleanup: flag FAERS reaction terms that are not adverse events (flag, never delete).

Rules (config/term_filter.yaml, version-tagged):
  indication          the reported term is one of the same drug's DrugCentral indications (any tier),
                      matched by condition name, by the condition's SIDER MedDRA term, or by UMLS CUI;
                      the route, condition_id and tier are recorded in term_flag_detail
  device, procedure,  the term matches the category's include pattern and not its exclude pattern
  lab_test,
  pregnancy_process

Contraindications: the indication rule is also applied to DrugCentral CONTRAINDICATED_IN edges. An edge
whose condition is also an indication of the same drug (same Condition node, or the same name) gets
indication_overlap = true and indication_overlap_detail (condition_id:tier:route); every other
DrugCentral contraindication gets indication_overlap = false.
With --label-contraindications only FDA-label CONTRAINDICATED_IN edges (Phase 2 step 2.8) are checked, by the
same rule against the same DrugCentral indications; nothing else is touched. They are loaded with
indication_overlap unset and indication_overlap_status = "not_checked", so an unrun check is never read as a
negative one (confidence.py stops on an unset flag); this mode sets the flag and status = "checked".
Report: kg/term_filter_label.json.

Every REPORTED_WITH edge gets term_flagged (bool), term_flags (rule names), term_flag_detail and
term_filter_version; Reaction nodes get term_categories. Counts, statistics and confidence are not
touched. Re-running resets these properties on every FAERS edge first.

The log shows edges and terms per rule, the overlap between rules, what the broad lab-result pattern
would add (counted only), and the top 20 FAERS pairs by ROR before and after the filter.
Run after faers_evidence.py and confidence.py. Log: logs/kg_term_filter.log; report: kg/term_filter.json.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict

import pandas as pd
import yaml

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg.common import KG, driver, write

log = get_logger("kg_term_filter")
CONFIG = REPO_ROOT / "config" / "term_filter.yaml"

INDICATION_Q = """
MATCH (d:Drug)-[i:INDICATED_FOR {source: 'DrugCentral'}]->(c:Condition)
MATCH (d)-[e:REPORTED_WITH]->(r:Reaction)
WITH i, c, e, r,
     toLower(c.name) = toLower(r.pt_name) AS by_name,
     (c.meddra_pt IS NOT NULL AND toLower(c.meddra_pt) = toLower(r.pt_name)) AS by_meddra_pt,
     (c.umls_cui IS NOT NULL AND c.umls_cui IN coalesce(r.sider_umls_cuis, [])) AS by_umls_cui
WHERE by_name OR by_meddra_pt OR by_umls_cui
RETURN e.edge_id AS edge_id, c.condition_id AS condition_id, i.evidence_tier AS tier,
       by_name, by_meddra_pt, by_umls_cui
"""
RESET_Q = ("MATCH ()-[e:REPORTED_WITH]->() CALL (e) { SET e.term_flagged = false, e.term_flags = [], "
           "e.term_flag_detail = [], e.term_filter_version = $v } IN TRANSACTIONS OF 20000 ROWS")
RESET_NODES_Q = "MATCH (r:Reaction) REMOVE r.term_categories"
NODE_Q = "UNWIND $rows AS r MATCH (n:Reaction {pt_key: r.pt_key}) SET n.term_categories = r.cats"
EDGE_Q = ("UNWIND $rows AS r MATCH ()-[e:REPORTED_WITH {edge_id: r.edge_id}]->() "
          "SET e.term_flagged = true, e.term_flags = r.flags, e.term_flag_detail = r.detail")
CONTRA_Q = """
MATCH (d:Drug)-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->(c:Condition)
MATCH (d)-[i:INDICATED_FOR {source: 'DrugCentral'}]->(c2:Condition)
WHERE c2 = c OR toLower(c2.name) = toLower(c.name)
RETURN x.edge_id AS edge_id, d.name AS drug, c.name AS condition,
       c2.condition_id + ':' + i.evidence_tier + ':' + CASE WHEN c2 = c THEN 'same_condition' ELSE 'name' END AS detail
"""
CONTRA_RESET_Q = ("MATCH ()-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->() SET x.indication_overlap = false, "
                  "x.indication_overlap_detail = [], x.term_filter_version = $v")
LABEL_CONTRA_Q = CONTRA_Q.replace("CONTRAINDICATED_IN {source: 'DrugCentral'}", "CONTRAINDICATED_IN {source: 'FDA label'}")
LABEL_CONTRA_RESET_Q = ("MATCH ()-[x:CONTRAINDICATED_IN {source: 'FDA label'}]->() SET x.indication_overlap = false, "
                        "x.indication_overlap_detail = [], x.indication_overlap_status = 'checked', "
                        "x.term_filter_version = $v")
CONTRA_EDGE_Q = ("UNWIND $rows AS r MATCH ()-[x:CONTRAINDICATED_IN {edge_id: r.edge_id}]->() "
                 "SET x.indication_overlap = true, x.indication_overlap_detail = r.detail")
TOP_Q = """
MATCH (d:Drug)-[e:REPORTED_WITH {stats_status: 'computed'}]->(r:Reaction)
WHERE $all OR NOT e.term_flagged
RETURN d.name AS drug, r.pt_name AS reaction, e.a AS a, e.n_reaction AS n_reaction,
       round(e.ror, 1) AS ror, round(e.ror_ci_low, 1) AS ror_ci_low, e.term_flags AS flags
ORDER BY e.ror DESC LIMIT 20
"""


def categories(terms: pd.DataFrame, cfg: dict) -> dict[str, list[str]]:
    out = defaultdict(list)
    for cat, c in cfg["categories"].items():
        inc, exc = re.compile(c["include"]), re.compile(c["exclude"])
        for k, t in zip(terms.pt_key, terms.pt):
            if inc.search(t) and not exc.search(t):
                out[k].append(cat)
    return dict(out)


def label_contraindications(v: str) -> None:
    """The contraindication indication-overlap rule on FDA-label CONTRAINDICATED_IN edges only."""
    with driver() as d, d.session() as s:
        before = s.run("MATCH ()-[x:CONTRAINDICATED_IN {source: 'FDA label'}]->() RETURN x.indication_overlap_status AS st, "
                       "count(*) AS n").data()
        co = pd.DataFrame([dict(r) for r in s.run(LABEL_CONTRA_Q)], columns=["edge_id", "drug", "condition", "detail"])
        s.run(LABEL_CONTRA_RESET_Q, v=v).consume()
        cg = co.groupby("edge_id").agg(detail=("detail", lambda x: sorted(set(x)))).reset_index()
        write(s, CONTRA_EDGE_Q, cg, log, "FDA label CONTRAINDICATED_IN indication_overlap")
        after = s.run("MATCH ()-[x:CONTRAINDICATED_IN {source: 'FDA label'}]->() RETURN count(x) AS n, "
                      "sum(CASE WHEN x.indication_overlap THEN 1 ELSE 0 END) AS f, "
                      "count(x.indication_overlap) AS set, "
                      "sum(CASE WHEN x.indication_overlap_status = 'checked' THEN 1 ELSE 0 END) AS checked").single()
    if after["set"] != after["n"] or after["checked"] != after["n"]:
        raise SystemExit(f"indication_overlap not set on every label contraindication: {dict(after)}")
    log.info("FDA label CONTRAINDICATED_IN edges %d (status before: %s); indication_overlap %d (%d drugs)",
             after["n"], {r["st"]: r["n"] for r in before}, after["f"], co.drug.nunique())
    for r in co.drop_duplicates().itertuples():
        log.info("  %s | %s | %s", r.drug, r.condition, r.detail)
    (KG / "term_filter_label.json").write_text(json.dumps(
        {"version": v, "edges": after["n"], "indication_overlap": after["f"], "drugs": int(co.drug.nunique()),
         "status_before": {str(r["st"]): r["n"] for r in before}, "rows": co.drop_duplicates().to_dict("records")},
        indent=2, default=str), encoding="utf-8")


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label-contraindications", action="store_true",
                    help="only check FDA-label CONTRAINDICATED_IN edges (Phase 2 step 2.8)")
    args = ap.parse_args()
    start_logging(log)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    v = cfg["version"]
    log.info("config %s (%s)", CONFIG.name, v)
    if args.label_contraindications:
        label_contraindications(v)
        return
    report: dict = {"version": v}
    with driver() as d, d.session() as s:
        terms = pd.DataFrame([dict(r) for r in s.run(
            "MATCH (r:Reaction) WHERE r.in_faers RETURN r.pt_key AS pt_key, toUpper(r.faers_pt_name) AS pt, "
            "COUNT { (r)<-[:REPORTED_WITH]-() } AS edges")])
        cats = categories(terms, cfg)
        ind = pd.DataFrame([dict(r) for r in s.run(INDICATION_Q)])
        log.info("FAERS terms %d; indication matches %d rows over %d edges (routes: name %d, meddra_pt %d, "
                 "umls_cui %d)", len(terms), len(ind), ind.edge_id.nunique(), int(ind.by_name.sum()),
                 int(ind.by_meddra_pt.sum()), int(ind.by_umls_cui.sum()))

        # edge-level flags
        flags: dict[str, set] = defaultdict(set)
        detail: dict[str, set] = defaultdict(set)
        for r in ind.itertuples():
            routes = [n for n, b in [("name", r.by_name), ("meddra_pt", r.by_meddra_pt),
                                     ("umls_cui", r.by_umls_cui)] if b]
            flags[r.edge_id].add("indication")
            detail[r.edge_id].add(f"indication:{r.condition_id}:{r.tier}:{'+'.join(routes)}")
        cat_keys = list(cats)
        ce = pd.DataFrame([dict(r) for r in s.run(
            "MATCH (r:Reaction)<-[e:REPORTED_WITH]-() WHERE r.pt_key IN $k RETURN e.edge_id AS edge_id, "
            "r.pt_key AS pt_key", k=cat_keys)])
        for eid, k in zip(ce.edge_id, ce.pt_key):
            for c in cats[k]:
                flags[eid].add(c)
                detail[eid].add(f"{c}:pattern")
        rows = pd.DataFrame({"edge_id": list(flags),
                             "flags": [sorted(flags[e]) for e in flags],
                             "detail": [sorted(detail[e]) for e in flags]})

        log.info("resetting term-filter properties on every REPORTED_WITH edge")
        s.run(RESET_Q, v=v).consume()
        s.run(RESET_NODES_Q).consume()
        write(s, NODE_Q, pd.DataFrame({"pt_key": cat_keys, "cats": [cats[k] for k in cat_keys]}), log,
              "Reaction term_categories")
        write(s, EDGE_Q, rows, log, "flagged REPORTED_WITH edges", batch=10000)

        total = s.run("MATCH ()-[e:REPORTED_WITH]->() RETURN count(e) AS n, "
                      "sum(CASE WHEN e.term_flagged THEN 1 ELSE 0 END) AS f, "
                      "count(e.term_filter_version) AS v").single()
        per = {r["rule"]: {"edges": r["edges"], "computed": r["computed"], "significant": r["sig"]} for r in s.run(
            "MATCH ()-[e:REPORTED_WITH]->() WHERE e.term_flagged UNWIND e.term_flags AS rule "
            "RETURN rule, count(*) AS edges, sum(CASE WHEN e.stats_status = 'computed' THEN 1 ELSE 0 END) AS computed, "
            "sum(CASE WHEN e.ror_ci_low > 1 THEN 1 ELSE 0 END) AS sig ORDER BY edges DESC")}
        combos = {"+".join(r["f"]): r["n"] for r in s.run(
            "MATCH ()-[e:REPORTED_WITH]->() WHERE size(e.term_flags) > 1 RETURN e.term_flags AS f, count(*) AS n "
            "ORDER BY n DESC")}
        co = pd.DataFrame([dict(r) for r in s.run(CONTRA_Q)], columns=["edge_id", "drug", "condition", "detail"])
        s.run(CONTRA_RESET_Q, v=v).consume()
        cg = co.groupby("edge_id").agg(detail=("detail", lambda x: sorted(set(x)))).reset_index()
        write(s, CONTRA_EDGE_Q, cg, log, "CONTRAINDICATED_IN indication_overlap")
        contra = s.run("MATCH ()-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->() RETURN count(x) AS n, "
                       "sum(CASE WHEN x.indication_overlap THEN 1 ELSE 0 END) AS f").single()
        top_before = [dict(r) for r in s.run(TOP_Q, all=True)]
        top_after = [dict(r) for r in s.run(TOP_Q, all=False)]

    term_counts = defaultdict(int)
    for k in cat_keys:
        for c in cats[k]:
            term_counts[c] += 1
    broad = re.compile(cfg["broad_lab_result"])
    bl = terms[terms.pt.map(lambda t: bool(broad.search(t))) & ~terms.pt_key.isin(cat_keys)]
    log.info("REPORTED_WITH edges %d; flagged %d (%.1f%%); with term_filter_version %d", total["n"], total["f"],
             100 * total["f"] / total["n"], total["v"])
    for rule, c in per.items():
        log.info("  rule %-18s edges %7d (terms %s); computed %d; ROR lower bound > 1: %d", rule, c["edges"],
                 term_counts.get(rule, "drug-specific"), c["computed"], c["significant"])
    log.info("  edges flagged by more than one rule: %s", combos)
    log.info("broad lab-result pattern (NOT applied): would add %d terms, %d edges", len(bl), int(bl.edges.sum()))
    for name, top in [("before filter", top_before), ("after filter (unflagged only)", top_after)]:
        log.info("top 20 by ROR, computed pairs (a >= 3), %s:", name)
        for i, r in enumerate(top, 1):
            log.info("  %2d. %s | %s | a=%d n_reaction=%d ROR=%.1f lower=%.1f %s", i, r["drug"], r["reaction"],
                     r["a"], r["n_reaction"], r["ror"], r["ror_ci_low"], r["flags"] or "")
    log.info("DrugCentral CONTRAINDICATED_IN edges %d; indication_overlap %d (%d drugs)", contra["n"], contra["f"],
             co.drug.nunique())
    for r in co.drop_duplicates().itertuples():
        log.info("  %s | %s | %s", r.drug, r.condition, r.detail)
    report.update(contraindication={"edges": contra["n"], "indication_overlap": contra["f"],
                                    "rows": co.drop_duplicates().to_dict("records")})
    report.update(edges=total["n"], flagged=total["f"], per_rule=per, terms_per_rule=dict(term_counts),
                  multi_rule=combos, broad_lab_result_not_applied={"terms": len(bl), "edges": int(bl.edges.sum())},
                  top20_before=top_before, top20_after=top_after)
    (KG / "term_filter.json").write_text(json.dumps(report, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", KG / "term_filter.json")


if __name__ == "__main__":
    main()
