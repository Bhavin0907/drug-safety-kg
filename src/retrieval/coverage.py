"""Phase 5 step 5.8c: coverage measures and a cross-process determinism check (Novelties 1 and 3).

Corpus-wide (no questions involved):
  - graph Drug nodes with at least one label passage (label coverage reaching the vector channel)
  - Phase 2 mentions in passages, and the share linked to a graph node, by entity type, with the step 5.1
    links and with the re-linked ones
  - passages with at least one link to a graph node other than their own label drug
Development questions (from the step 5.6 hybrid check and the step 5.3-5.5 checks; diagnostic only):
  - channel overlap: graph-held claims with text support; text-supported claims the graph holds; claims
    the text proposes that the graph lacks
  - questions with E = 0, with no claim, with no linked entity
  - alpha by dominant intent and by h_hat; h_hat against h_g of the top claim
Determinism: every development package is rebuilt in this (fresh) process and its digest compared with the
one recorded by the last `context --check` run (step 5.7), so identity holds across processes, not only
within one.

Output: data/processed/retrieval/coverage.json.  CLI: python -m src.retrieval.coverage [--no-determinism]
"""
from __future__ import annotations

import argparse
import json
from collections import Counter

import numpy as np
import pandas as pd

from src.ingest.common import PROCESSED, get_logger, start_logging
from src.kg.common import driver, tagged
from src.retrieval.common import LINKS, PASSAGES, RETRIEVAL, load_config

log = get_logger("retrieval_coverage")
OUT = RETRIEVAL / "coverage.json"
RELINKED = RETRIEVAL / "passage_links_relinked.parquet"


def corpus(cfg: dict) -> dict:
    out = {}
    with driver() as d, d.session() as s:
        n_drugs = s.run("MATCH (d:Drug) RETURN count(d) AS n").single()["n"]
    old = pd.read_parquet(LINKS, columns=["passage_id", "link_kind", "entity_type", "node_label", "node_key",
                                         "in_graph", "mention_id"])
    new = pd.read_parquet(RELINKED, columns=["passage_id", "link_kind", "entity_type", "node_label", "node_key",
                                            "in_graph", "span_start", "span_end", "method"])
    labelled = old[(old.link_kind == "label_drug") & old.in_graph].node_key.nunique()
    out["drugs"] = {"graph_drug_nodes": n_drugs, "with_label_passages": int(labelled),
                    "share": round(labelled / n_drugs, 4)}
    P = pd.read_parquet(PASSAGES, columns=["passage_id"])
    out["passages"] = len(P)
    # Phase 2 mentions in passages (after the step 5.1 exclusions), and whether each reaches a graph node
    m = pd.read_parquet(PROCESSED / "label_mentions.parquet",
                        columns=["mention_id", "sent_id", "span_start", "span_end", "entity_type", "suppressed",
                                 "in_xref"])
    m = m[m.sent_id.isin(set(P.passage_id))]
    c = cfg["corpus"]
    if c["drop_suppressed_mentions"]:
        m = m[~m.suppressed]
    if c["drop_xref_mentions"]:
        m = m[~m.in_xref]
    om = old[(old.link_kind == "mention") & old.in_graph]
    linked_old = set(om.mention_id)
    nm = new[(new.link_kind == "mention") & new.in_graph]
    # a re-linked span may be a sub-span of the Phase 2 mention: count the mention as linked if any link
    # lies inside it
    by_sent = nm.groupby("passage_id")[["span_start", "span_end"]].apply(lambda g: list(zip(g.span_start, g.span_end))).to_dict()

    def inside(r):
        return any(r.span_start <= a and b <= r.span_end for a, b in by_sent.get(r.sent_id, ()))
    m = m.assign(linked_phase2=m.mention_id.isin(linked_old),
                 linked_relinked=[inside(r) for r in m.itertuples(index=False)])
    t = m.groupby(m.entity_type.fillna("NER_untyped")).agg(mentions=("mention_id", "size"),
                                                           phase2=("linked_phase2", "mean"),
                                                           relinked=("linked_relinked", "mean")).round(4)
    out["mentions_linked_to_graph"] = {"all": {"mentions": len(m), "phase2": round(float(m.linked_phase2.mean()), 4),
                                               "relinked": round(float(m.linked_relinked.mean()), 4)},
                                       "by_entity_type": t.to_dict(orient="index")}
    other = new[(new.link_kind == "mention") & new.in_graph]
    out["passages_with_a_graph_mention"] = {"phase2": round(om.passage_id.nunique() / len(P), 4),
                                            "relinked": round(other.passage_id.nunique() / len(P), 4)}
    out["relinked_links_by_method"] = new[new.link_kind == "mention"].method.value_counts().to_dict()
    return out


def questions() -> dict:
    with open(tagged(RETRIEVAL / "hybrid_check_relinked.json"), encoding="utf-8") as f:
        hy = json.load(f)
    with open(RETRIEVAL / "intent_check.json", encoding="utf-8") as f:
        ic = json.load(f)
    res = hy["results"]
    st = Counter(c["status"] for q in res for c in q["claims"])
    g, t = st["graph_and_text"] + st["graph_only"], st["graph_and_text"] + st["text_only"]
    out = {"questions": len(res),
           "claims_by_status": dict(st),
           "graph_claims_with_text_support": round(st["graph_and_text"] / g, 4),
           "text_supported_claims_held_by_graph": round(st["graph_and_text"] / t, 4),
           "text_supported_claims_missing_from_graph": round(st["text_only"] / t, 4),
           "questions_with_E_zero": sum(q["E"] == 0 for q in res),
           "questions_without_claims": sum(q["n_claims"] == 0 for q in res)}
    intent = {r["id"]: r for r in ic.get("results", [])}
    by_int, by_h = {}, {}
    for q in res:
        r = intent.get(q["id"], {})
        probs = r.get("probs") or {}
        dom = max(probs, key=probs.get) if probs else "none"
        by_int.setdefault(dom, []).append(q["alpha"])
        by_h.setdefault(str(q["h_hat"]), []).append(q["alpha"])
    out["alpha_by_dominant_intent"] = {k: {"n": len(v), "mean": round(float(np.mean(v)), 3),
                                           "min": min(v), "max": max(v)} for k, v in sorted(by_int.items())}
    out["alpha_by_h_hat"] = {k: {"n": len(v), "mean": round(float(np.mean(v)), 3), "min": min(v), "max": max(v)}
                             for k, v in sorted(by_h.items())}
    gc = tagged(RETRIEVAL / "graph_check.json")
    if gc.exists():
        with open(gc, encoding="utf-8") as f:
            g = json.load(f)
        out["h_hat_vs_h_g_top"] = g.get("h_hat_vs_h_g_top") or g.get("summary", {}).get("h_hat_vs_h_g_top")
    return out


def determinism() -> dict:
    from src.retrieval.context import ContextBuilder, _digest
    import yaml
    from src.retrieval.link import DEV_QUERIES
    with open(tagged(RETRIEVAL / "context_check.json"), encoding="utf-8") as f:
        prev = {r["id"]: r["digest"] for r in json.load(f)["results"]}
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    b = ContextBuilder()
    same, diff = 0, []
    try:
        for q in dev["queries"]:
            d = _digest(b.build(q["text"]))[:16]
            if prev.get(q["id"]) == d:
                same += 1
            else:
                diff.append(q["id"])
    finally:
        b.close()
    return {"questions": len(dev["queries"]), "identical_to_previous_process": same, "differing": diff}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-determinism", action="store_true")
    a = ap.parse_args()
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
    cfg = load_config()
    out = {"config_version": cfg["version"], "corpus": corpus(cfg), "development_questions": questions()}
    log.info("corpus coverage: %s", json.dumps(out["corpus"], default=str))
    log.info("development questions: %s", json.dumps(out["development_questions"], default=str))
    if not a.no_determinism:
        out["determinism"] = determinism()
        log.info("determinism across processes: %s", out["determinism"])
    with open(tagged(OUT), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)


if __name__ == "__main__":
    main()
