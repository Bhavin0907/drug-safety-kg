"""Phase 5 step 5.1: passage corpus for the vector and BM25 channels (Novelty 3).

One passage per FDA label sentence from Phase 2 (label_sentences.parquet), minus headings, titles and
sentences marked as duplicates of another sentence of the same label. Text is never rewritten: a passage
is the unmodified sentence with its label version, section and character offsets (Novelty 1 provenance
for text). Each passage gets a title for the MedCPT article encoder, "<ingredients> | <section>:
<subsection>", so a sentence that does not name its drug is still retrievable by drug name.

Passages are linked to graph nodes in two ways (passage_links.parquet, one row per link):
  label_drug  the label's ingredients (ingredient_rxcuis), resolved to Drug nodes; split partners
              (merged_rxcuis) resolve to the merged node
  mention     a Phase 2 mention in the sentence (suppressed and cross-reference mentions excluded), from
              its normalised ids to the node keys: rxcui:X -> Drug, pt:K -> Reaction (REACTION mentions)
              or Condition by MedDRA PT (CONDITION mentions), dc_concept:N -> Condition, dc_class /
              dc_ddiclass -> DrugClass, dc_target -> Target
A link whose id has no node in the graph is kept with node_key = null (in_graph = false), so coverage can
be counted. Mentions that Phase 2 left unmapped are counted, not linked. Nothing here changes the graph:
label-derived edges are deliberately absent at this stage (docs/build_log/phase-5.md).

Outputs (data/processed/retrieval/): passages.parquet, passage_links.parquet, corpus.json.
Log: logs/retrieval_corpus.log. Re-runnable; reads Neo4j only to look up node keys.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd

from src.ingest.common import PROCESSED, get_logger, start_logging
from src.kg.common import driver
from src.retrieval.common import LINKS, PASSAGES, RETRIEVAL, load_config

log = get_logger("retrieval_corpus")

PASSAGE_COLS = ["sent_id", "spl_id", "set_id", "version", "effective_time", "source", "source_date",
                "source_ref", "section", "section_group", "subsection_num", "subsection_title", "unit_idx",
                "char_start", "char_end", "text", "ingredient_rxcuis", "ingredient_names", "is_plr",
                "is_combination", "is_highlights", "in_table", "table_like", "n_tokens", "kind", "dup_of"]
MENTION_COLS = ["mention_id", "sent_id", "entity_type", "span_start", "span_end", "text", "norm_ids",
                "norm_name", "suppressed", "in_xref"]
NODE_QUERIES = {
    "Drug": "MATCH (n:Drug) RETURN n.rxcui AS key, coalesce(n.merged_rxcuis, []) AS alt",
    "Reaction": "MATCH (n:Reaction) RETURN n.pt_key AS key",
    "Condition": ("MATCH (n:Condition) RETURN n.condition_id AS key, toLower(n.meddra_pt) AS pt, "
                  "coalesce(n.dc_concept_ids, []) AS dc"),
    "DrugClass": "MATCH (n:DrugClass) RETURN n.class_id AS key",
    "Target": "MATCH (n:Target) RETURN n.target_id AS key",
}
_WS = re.compile(r"\s+")


def node_maps() -> dict[str, dict[str, str]]:
    """normalised id -> graph node key, per node label."""
    with driver() as d, d.session() as s:
        rows = {lab: s.run(q).data() for lab, q in NODE_QUERIES.items()}
    drug = {}
    for r in rows["Drug"]:
        drug[f"rxcui:{r['key']}"] = r["key"]
        for a in r["alt"]:
            drug.setdefault(f"rxcui:{a}", r["key"])
    cond_dc, cond_pt = {}, {}
    for r in rows["Condition"]:
        if r["key"].startswith("dc_concept:"):
            cond_dc[r["key"]] = r["key"]
        for c in r["dc"]:
            cond_dc.setdefault(f"dc_concept:{c}", r["key"])
        if r["pt"]:
            cond_pt.setdefault(f"pt:{r['pt']}", r["key"])
    classes = {r["key"]: r["key"] for r in rows["DrugClass"]}
    # Phase 2 names a DrugCentral DDI class by its numeric drug_class_id ("dc_ddiclass:7740"); Phase 3 keys
    # the node by class_name ("dc_ddiclass:Monoamine Oxidase Inhibitors"). Map the first to the second.
    ddi = pd.read_parquet(PROCESSED / "drugcentral_drug_class.parquet", columns=["drug_class_id", "class_name"])
    for cid, name in ddi.drop_duplicates("drug_class_id").itertuples(index=False):
        if f"dc_ddiclass:{name}" in classes:
            classes.setdefault(f"dc_ddiclass:{cid}", f"dc_ddiclass:{name}")
    maps = {"Drug": drug, "Reaction": {f"pt:{r['key']}": r["key"] for r in rows["Reaction"]},
            "Condition_dc": cond_dc, "Condition_pt": cond_pt,
            "DrugClass": classes,
            "Target": {r["key"]: r["key"] for r in rows["Target"]}}
    for k, v in maps.items():
        log.info("  node map %-13s %8d ids", k, len(v))
    return maps


def resolve(norm_id: str, entity_type: str, maps: dict) -> tuple[str | None, str | None]:
    """(node label, node key or None) for one normalised id of a mention of the given type."""
    prefix = norm_id.split(":", 1)[0]
    if prefix == "rxcui":
        return "Drug", maps["Drug"].get(norm_id)
    if prefix == "pt":
        if entity_type == "CONDITION":
            return "Condition", maps["Condition_pt"].get(norm_id)
        return "Reaction", maps["Reaction"].get(norm_id)
    if prefix == "dc_concept":
        return "Condition", maps["Condition_dc"].get(norm_id)
    if prefix in ("dc_class", "dc_ddiclass"):
        return "DrugClass", maps["DrugClass"].get(norm_id)
    if prefix == "dc_target":
        return "Target", maps["Target"].get(norm_id)
    return None, None


def clean_title(s) -> str:
    return _WS.sub(" ", str(s).replace("�", " ")).strip() if isinstance(s, str) else ""


def build_passages(cfg: dict) -> tuple[pd.DataFrame, dict]:
    c = cfg["corpus"]
    sent = pd.read_parquet(PROCESSED / "label_sentences.parquet", columns=PASSAGE_COLS)
    stats = {"label_units": len(sent), "labels": int(sent.set_id.nunique())}
    p = sent[sent.kind.isin(c["kinds"])]
    stats["units_of_passage_kind"] = len(p)
    if c["drop_duplicates"]:
        stats["duplicates_dropped"] = int(p.dup_of.notna().sum())
        p = p[p.dup_of.isna()]
    p = p.drop(columns=["kind", "dup_of"]).sort_values("sent_id", kind="stable").reset_index(drop=True)
    p = p.rename(columns={"sent_id": "passage_id"})
    p.insert(0, "pidx", np.arange(len(p), dtype=np.int64))     # row index shared by the dense and BM25 indexes
    names = c["section_names"]
    unknown = sorted(set(p.section) - set(names))
    if unknown:
        raise ValueError(f"sections without a display name in config: {unknown}")
    drugs = p.ingredient_names.map(lambda v: ", ".join(v))
    sub = p.subsection_title.map(clean_title)
    sec = p.section.map(names)
    p["title"] = drugs + " | " + np.where(sub != "", sec + ": " + sub, sec)
    stats["passages"] = len(p)
    stats["labels_with_passages"] = int(p.set_id.nunique())
    return p, stats


def build_links(p: pd.DataFrame, cfg: dict, maps: dict) -> tuple[pd.DataFrame, dict]:
    c = cfg["corpus"]
    stats = {}
    # label drugs
    lab = p[["passage_id", "ingredient_rxcuis"]].explode("ingredient_rxcuis").dropna()
    lab = pd.DataFrame({"passage_id": lab.passage_id, "link_kind": "label_drug", "mention_id": None,
                        "entity_type": "DRUG", "span_start": pd.NA, "span_end": pd.NA, "mention_text": None,
                        "norm_id": "rxcui:" + lab.ingredient_rxcuis.astype(str), "n_norm_ids": 1})
    # mentions
    m = pd.read_parquet(PROCESSED / "label_mentions.parquet", columns=MENTION_COLS)
    m = m[m.sent_id.isin(set(p.passage_id))]
    stats["mentions_in_passages"] = len(m)
    if c["drop_suppressed_mentions"]:
        stats["mentions_suppressed"] = int(m.suppressed.sum())
        m = m[~m.suppressed]
    if c["drop_xref_mentions"]:
        stats["mentions_in_xref"] = int(m.in_xref.sum())
        m = m[~m.in_xref]
    m = m.assign(n_norm_ids=m.norm_ids.map(len))
    stats["mentions_unmapped_by_phase2"] = int((m.n_norm_ids == 0).sum())
    m = m[m.n_norm_ids > 0].explode("norm_ids")
    men = pd.DataFrame({"passage_id": m.sent_id, "link_kind": "mention", "mention_id": m.mention_id,
                        "entity_type": m.entity_type, "span_start": m.span_start, "span_end": m.span_end,
                        "mention_text": m.text, "norm_id": m.norm_ids, "n_norm_ids": m.n_norm_ids})
    links = pd.concat([lab, men], ignore_index=True)
    res = [resolve(i, t, maps) for i, t in zip(links.norm_id, links.entity_type)]
    links["node_label"] = [r[0] for r in res]
    links["node_key"] = [r[1] for r in res]
    unresolved = links[links.node_label.isna()]
    if len(unresolved):
        raise ValueError(f"{len(unresolved)} ids with an unknown prefix, e.g. {unresolved.norm_id.iloc[0]}")
    links["in_graph"] = links.node_key.notna()
    stats["mention_links_before_collapse"] = int((links.link_kind == "mention").sum())
    # One row per (mention, node): several normalised ids of one mention often resolve to the same node
    # (e.g. a PT and a DrugCentral concept of one condition). Rows not in the graph stay one per id.
    links["group"] = np.where(links.in_graph, links.node_key, "id:" + links.norm_id)
    keys = ["passage_id", "link_kind", "mention_id", "node_label", "group"]
    first = [c for c in links.columns if c not in keys + ["norm_id"]]
    links = (links.groupby(keys, dropna=False, sort=False)
             .agg(**{c: (c, "first") for c in first}, norm_ids=("norm_id", lambda s: sorted(set(s))))
             .reset_index().drop(columns="group"))
    # ambiguous: the mention resolves to more than one distinct node of its label in the graph
    sel = links[links.in_graph & links.mention_id.notna()]
    amb = sel.groupby(["mention_id", "node_label"]).node_key.transform("nunique") > 1
    links["ambiguous"] = False
    links.loc[amb.index, "ambiguous"] = amb
    links = links.sort_values(["passage_id", "link_kind", "mention_id", "node_key"], kind="stable",
                              na_position="first").reset_index(drop=True)
    for col in ("span_start", "span_end"):
        links[col] = links[col].astype("Int64")
    return links, stats


def summarise(p: pd.DataFrame, links: pd.DataFrame, stats: dict) -> dict:
    out = dict(stats)
    out["passages_by_section_group"] = p.section_group.value_counts().to_dict()
    for f in ("is_highlights", "in_table", "table_like", "is_combination"):
        out[f"passages_{f}"] = int(p[f].sum())
    et = pd.to_datetime(p.effective_time, format="%Y%m%d")
    out["effective_time_min"], out["effective_time_max"] = str(et.min().date()), str(et.max().date())
    out["passages_effective_after_2026_12_29"] = int((et > "2026-12-29").sum())
    lab = links[links.link_kind == "label_drug"]
    out["label_drug_links"] = len(lab)
    out["label_drug_links_in_graph"] = int(lab.in_graph.sum())
    out["label_drugs_not_in_graph"] = int(lab[~lab.in_graph].norm_ids.map(tuple).nunique())
    out["passages_whose_label_drugs_all_in_graph"] = int(lab.groupby("passage_id").in_graph.all().sum())
    men = links[links.link_kind == "mention"]
    by = {}
    for lbl, g in men.groupby("node_label"):
        ing = g[g.in_graph]
        by[lbl] = {"links": len(g), "links_in_graph": len(ing), "distinct_nodes": int(ing.node_key.nunique()),
                   "passages_with_link_in_graph": int(ing.passage_id.nunique()),
                   "ambiguous_links": int(g.ambiguous.sum())}
    out["mention_links_by_label"] = by
    # unresolved ids by identifier scheme: a whole scheme failing (e.g. dc_ddiclass before the fix in step
    # 5.3) is a mismatch, not drugs outside the universe, and must show up here rather than pass silently
    miss = men[~men.in_graph]
    out["mention_links_not_in_graph_by_id_prefix"] = (
        miss.norm_ids.str[0].str.split(":").str[0] + " (" + miss.node_label + ")").value_counts().to_dict()
    linked = set(men[men.in_graph].passage_id)
    out["passages_with_any_mention_in_graph"] = len(linked)
    out["passages_without_mention_in_graph"] = len(p) - len(linked)
    return out


def main() -> None:
    start_logging(log)
    cfg = load_config()
    log.info("Step 5.1 passage corpus (config %s)", cfg["version"])
    p, stats = build_passages(cfg)
    log.info("  %d label units -> %d passages (%d duplicates dropped) from %d labels",
             stats["label_units"], stats["passages"], stats.get("duplicates_dropped", 0),
             stats["labels_with_passages"])
    maps = node_maps()
    links, lstats = build_links(p, cfg, maps)
    stats.update(lstats)
    rep = summarise(p, links, stats)
    rep["config_version"] = cfg["version"]
    RETRIEVAL.mkdir(parents=True, exist_ok=True)
    p.to_parquet(PASSAGES, index=False)
    links.to_parquet(LINKS, index=False)
    with open(RETRIEVAL / "corpus.json", "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=2, default=str)
    for k, v in rep.items():
        if isinstance(v, dict):
            log.info("  %s:", k)
            for kk, vv in v.items():
                log.info("    %-28s %s", kk, vv)
        else:
            log.info("  %-44s %s", k, v)
    log.info("wrote %s (%d rows) and %s (%d rows)", PASSAGES.name, len(p), LINKS.name, len(links))


if __name__ == "__main__":
    main()
