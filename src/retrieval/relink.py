"""Phase 5 step 5.6c: re-link passage mentions with the step 5.3 linker (Novelty 3, vector channel support).

Step 5.1 linked passages through the Phase 2 normalisation of the Phase 2 mentions. The step 5.3 question
linker normalises more strongly: after the same dictionary stage (the Phase 2 matcher and false-positive
rules) it adds the other reaction/condition reading of a span ("bleeding" -> haemorrhage), deterministic
variants ("INR" -> international normalised ratio), direction terms, and SapBERT links for what remains
("QT prolongation" -> Electrocardiogram QT prolonged). Step 5.6 traced 88 of 96 graph_only claims to drugs
that do have label passages, i.e. to the passage links rather than to missing label text.

This script re-links every Phase 2 mention span (dictionary or NER detected, including the NER spans Phase 2
left unmapped) by running the step 5.3 cascade on the span's text. Mention DETECTION stays Phase 2's,
scored on DDIExtraction 2013; only normalisation changes. Running the cascade over whole passages was
tried on a 1,000-passage sample and rejected: its leftover-phrase SapBERT stage, tuned on short questions,
links generic label vocabulary ("treatment" -> therapeutic procedure, "age" -> elderly, "dose" -> extra
dose administered), which would count as false corroboration (phase-5.md).

Rules kept from Phase 2 / step 5.1:
  - suppressed and cross-reference mentions are dropped (config corpus.drop_*);
  - a reading a Phase 2 false-positive rule removed from a span in context is never restored by re-linking
    the span in isolation (e.g. "pregnancy" as a reaction); such links are counted and dropped;
  - brand-name case relaxation is off (label text is edited, so case carries information).
Each distinct span text is linked once. Leftover phrases are encoded with SapBERT in batches and held in
memory only. Label-drug links are copied unchanged from step 5.1. The result has the columns of
passage_links.parquet plus method, score and matched key.

Output: data/processed/retrieval/passage_links_relinked.parquet, relink.json. The vector channel uses it
when config vector.links = relinked (phase2 restores the step 5.1 links).
CLI:  python -m src.retrieval.relink [--sample N]   (log: logs/retrieval_relink.log)
      python -m src.retrieval.relink --compare      (after hybrid --check --links phase2 and --links relinked;
                                                     writes relink_compare.json)
      python -m src.retrieval.relink --diagnose     (why remaining graph_only claims lack text support;
                                                     writes relink_diagnosis.json)
"""
from __future__ import annotations

import argparse
import copy
import json
import time

import pandas as pd

from src.ingest.common import PROCESSED, get_logger, start_logging
from src.retrieval.common import LINKS, PASSAGES, RETRIEVAL, load_config
from src.retrieval.corpus import MENTION_COLS
from src.retrieval.link import Linker

log = get_logger("retrieval_relink")
RELINKED = RETRIEVAL / "passage_links_relinked.parquet"
REPORT = RETRIEVAL / "relink.json"


def run(cfg: dict, sample: int | None = None) -> dict:
    t0 = time.time()
    c = copy.deepcopy(cfg)
    c["linking"]["brand_case_relaxed"]["enabled"] = False
    cc = cfg["corpus"]
    P = pd.read_parquet(PASSAGES, columns=["passage_id"])
    if sample:
        P = P.sample(sample, random_state=cfg["dense"]["seed"])
    pids = set(P.passage_id)
    m = pd.read_parquet(PROCESSED / "label_mentions.parquet", columns=MENTION_COLS)
    m = m[m.sent_id.isin(pids)]
    span = ["sent_id", "span_start", "span_end"]
    removed = (m[m.suppressed].groupby(span).entity_type.apply(set).to_dict())
    stats = {"phase2_mentions": len(m), "phase2_unmapped": int((m.norm_ids.map(len) == 0).sum())}
    if cc["drop_suppressed_mentions"]:
        m = m[~m.suppressed]
    if cc["drop_xref_mentions"]:
        m = m[~m.in_xref]
    spans = m.drop_duplicates(span)[span + ["text"]]
    texts = sorted(set(spans.text))
    log.info("%d mention spans in %d passages, %d distinct span texts", len(spans), spans.sent_id.nunique(),
             len(texts))
    linker = Linker(c)
    linker._embedding()

    linker.record = set()                       # pass 1: phrases the embedding stage needs
    for i, t in enumerate(texts):
        linker.link(t)
        if (i + 1) % 10000 == 0 or i + 1 == len(texts):
            log.info("pass 1: %d / %d span texts; %d distinct phrases", i + 1, len(texts), len(linker.record))
    phrases = sorted(linker.record)
    linker.record = None
    model = linker._embedding()[0]
    vecs = {}
    for i in range(0, len(phrases), 4096):
        part = phrases[i:i + 4096]
        vecs.update(zip(part, model.encode(part, batch_size=256, normalize_embeddings=True, convert_to_numpy=True)))
        log.info("  SapBERT: %d / %d phrases encoded", min(i + 4096, len(phrases)), len(phrases))
    linker.phrase_vectors = vecs
    linked = {}
    for i, t in enumerate(texts):               # pass 2
        linked[t] = [l for l in linker.link(t).links]
        if (i + 1) % 10000 == 0 or i + 1 == len(texts):
            log.info("pass 2: %d / %d span texts linked", i + 1, len(texts))
    linker.phrase_vectors = None

    rows, kept_removed = [], 0
    for r in spans.itertuples(index=False):
        rm = removed.get((r.sent_id, r.span_start, r.span_end), set())
        for l in linked[r.text]:
            if l.entity_type in rm:
                kept_removed += 1
                continue
            s0, e0 = r.span_start + l.start, r.span_start + l.end
            rows.append({"passage_id": r.sent_id, "link_kind": "mention",
                         "mention_id": f"{r.sent_id}:{s0}-{e0}:{l.entity_type}", "node_label": l.node_label,
                         "entity_type": l.entity_type, "span_start": s0, "span_end": e0, "mention_text": l.text,
                         "n_norm_ids": len(l.norm_ids), "node_key": l.node_key, "in_graph": l.in_graph,
                         "norm_ids": l.norm_ids, "ambiguous": l.ambiguous, "method": l.method, "score": l.score,
                         "matched_key": l.matched_key, "variant_rule": l.variant_rule})
    M = pd.DataFrame(rows).drop_duplicates(["passage_id", "span_start", "span_end", "entity_type", "node_label",
                                            "node_key", "matched_key"])
    old = pd.read_parquet(LINKS)
    old = old[old.passage_id.isin(pids)]
    lab = old[old.link_kind == "label_drug"]
    out = pd.concat([lab.assign(method="label_drug", score=1.0, matched_key=None, variant_rule=None), M],
                    ignore_index=True)
    for col in ("span_start", "span_end"):
        out[col] = out[col].astype("Int64")
    out = out.sort_values(["passage_id", "link_kind", "mention_id", "node_key"], kind="stable",
                          na_position="first").reset_index(drop=True)

    # comparison with the step 5.1 (Phase 2) mention links, at (passage, node) level
    om = old[(old.link_kind == "mention") & old.in_graph]
    nm = M[M.in_graph]
    a = set(zip(om.passage_id, om.node_label, om.node_key))
    b = set(zip(nm.passage_id, nm.node_label, nm.node_key))
    rank = {"dictionary": 0, "variant": 1, "embedding": 2}
    best = (nm.assign(r=nm.method.map(rank).fillna(3)).sort_values("r", kind="stable")
            .drop_duplicates(["passage_id", "node_label", "node_key"]))
    gained = best[[k not in a for k in zip(best.passage_id, best.node_label, best.node_key)]]
    rep = {"config_version": cfg["version"], "sample": sample, "passages": len(pids), **stats,
           "mention_spans": len(spans), "distinct_span_texts": len(texts), "distinct_phrases_embedded": len(phrases),
           "readings_removed_by_phase2_rules_not_restored": kept_removed,
           "mention_links": int(len(M)), "mention_links_in_graph": int(len(nm)),
           "mention_links_by_method": M.method.value_counts().to_dict(),
           "mention_links_in_graph_by_label": nm.node_label.value_counts().to_dict(),
           "passage_node_pairs": {"phase2": len(a), "relinked": len(b), "both": len(a & b),
                                  "only_phase2": len(a - b), "only_relinked": len(b - a)},
           "gained_pairs_by_method": gained.method.value_counts().to_dict(),
           "gained_pairs_by_label": gained.node_label.value_counts().to_dict(),
           "seconds": round(time.time() - t0, 1)}
    ex = gained[gained.method == "embedding"]
    rep["gained_embedding_examples"] = [(r.mention_text, r.matched_key, r.score, r.node_label) for r in
                                        ex.sample(min(40, len(ex)), random_state=13).itertuples()]
    if not sample:
        out.to_parquet(RELINKED, index=False)
        with open(REPORT, "w", encoding="utf-8") as f:
            json.dump(rep, f, indent=2, default=str)
    log.info("relink report: %s", json.dumps({k: v for k, v in rep.items() if k != "gained_embedding_examples"},
                                              default=str))
    return rep


def _overlap_figures(res: list[dict]) -> dict:
    n = {"graph_and_text": 0, "graph_only": 0, "text_only": 0}
    for q in res:
        for c in q["claims"]:
            n[c["status"]] += 1
    g, t = n["graph_and_text"] + n["graph_only"], n["graph_and_text"] + n["text_only"]
    return {**n, "graph_held": g, "text_supported": t,
            "share_of_graph_claims_with_text_support": round(n["graph_and_text"] / g, 4) if g else None,
            "share_of_text_claims_held_by_graph": round(n["graph_and_text"] / t, 4) if t else None}


def compare() -> dict:
    """Before (phase2 links) / after (relinked) over the development questions: what happens to each
    graph_only claim, which link methods its new support rests on, and the channel overlap figures."""
    with open(RETRIEVAL / "hybrid_check_phase2.json", encoding="utf-8") as f:
        before = json.load(f)
    with open(RETRIEVAL / "hybrid_check_relinked.json", encoding="utf-8") as f:
        after = json.load(f)
    P = pd.read_parquet(PASSAGES, columns=["pidx", "passage_id"])
    pid = dict(zip(P.pidx, P.passage_id))
    L = pd.read_parquet(RELINKED, columns=["passage_id", "node_label", "node_key", "method", "in_graph"])
    L = L[L.in_graph]
    methods = L.groupby(["passage_id", "node_label", "node_key"]).method.apply(set).to_dict()
    exact = {"label_drug", "dictionary", "variant"}

    def key(q, c):
        return (q["id"], c["family"], tuple(c["subject"]), tuple(c["object"]))

    aft = {key(q, c): c for q in after["results"] for c in q["claims"]}
    trans, conv = {}, []
    for q in before["results"]:
        for c in q["claims"]:
            if c["status"] == "text_only":
                continue
            a = aft.get(key(q, c))
            t = f'{c["status"]} -> {a["status"] if a else "absent"}'
            trans[t] = trans.get(t, 0) + 1
            if c["status"] == "graph_only" and a and a["status"] == "graph_and_text":
                def ok(lab, keys, p):
                    return any(methods.get((pid[p], lab, k), set()) & exact for k in keys)
                strict = any(ok(c["subject_label"], c["subject"], p) and ok(c["object_label"], c["object"], p)
                             for p in a["support"])
                conv.append({"id": q["id"], "family": c["family"], "subject": c["subject"], "object": c["object"],
                             "match": c["match"], "s_vector": a["s_vector"],
                             "support_without_embedding_links": strict})
    out = {"before": _overlap_figures(before["results"]), "after": _overlap_figures(after["results"]),
           "graph_claim_transitions": trans, "graph_only_to_graph_and_text": len(conv),
           "converted_with_dictionary_or_variant_links": sum(x["support_without_embedding_links"] for x in conv),
           "converted_needing_a_sapbert_link": sum(not x["support_without_embedding_links"] for x in conv),
           "converted": conv}
    rem = [c for q in after["results"] for c in q["claims"] if c["status"] == "graph_only"]
    out["after_graph_only_subject_has_passages"] = sum(
        q["status_counts"].get("graph_only_subject_has_passages", 0) for q in after["results"])
    out["after_graph_only"] = len(rem)
    with open(RETRIEVAL / "relink_compare.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)
    log.info("relink comparison: %s", json.dumps({k: v for k, v in out.items() if k != "converted"}, default=str))
    return out


def diagnose(cfg: dict) -> dict:
    """Why are the remaining graph_only claims of the development questions without text support?
    For each, the subject's passages (label passages and passages mentioning it) are linked as WHOLE TEXT by
    the step 5.3 cascade, as a diagnostic only (these links are not used as support: whole-text linking was
    rejected for its precision). Categories:
      no_label_passages        the subject has no passage at all (label coverage, Phase 1)
      detection_miss_exact     whole-text linking reaches the object by dictionary or variant
      detection_miss_sapbert   whole-text linking reaches the object only through a SapBERT link
      not_stated               not reached at all: the label text does not state it in a linkable form,
                               i.e. the fact comes from another source (genuine channel disagreement)"""
    c = copy.deepcopy(cfg)
    c["linking"]["brand_case_relaxed"]["enabled"] = False
    with open(RETRIEVAL / "hybrid_check_relinked.json", encoding="utf-8") as f:
        after = json.load(f)
    claims = [(q["id"], x) for q in after["results"] for x in q["claims"] if x["status"] == "graph_only"]
    P = pd.read_parquet(PASSAGES, columns=["passage_id", "text"])
    text = dict(zip(P.passage_id, P.text))
    L = pd.read_parquet(RELINKED, columns=["passage_id", "node_label", "node_key", "in_graph"])
    L = L[L.in_graph]
    by_node = L.groupby(["node_label", "node_key"]).passage_id.apply(set).to_dict()
    need = {}
    for _, x in claims:
        need[(x["subject_label"], tuple(x["subject"]))] = set().union(
            *[by_node.get((x["subject_label"], k), set()) for k in x["subject"]])
    pids = sorted(set().union(*need.values())) if need else []
    log.info("diagnosis: %d graph_only claims, %d subjects, %d passages to link as whole text",
             len(claims), len(need), len(pids))
    linker = Linker(c)
    linker._embedding()
    linker.record = set()
    for p in pids:
        linker.link(text[p])
    phrases = sorted(linker.record)
    linker.record = None
    model = linker._embedding()[0]
    linker.phrase_vectors = dict(zip(phrases, model.encode(phrases, batch_size=256, normalize_embeddings=True,
                                                           convert_to_numpy=True))) if phrases else {}
    found = {}
    for i, p in enumerate(pids):
        for l in linker.link(text[p]).links:
            if l.in_graph:
                found.setdefault((p, l.node_label, l.node_key), set()).add((l.method, l.text, l.score))
        if (i + 1) % 2000 == 0 or i + 1 == len(pids):
            log.info("  whole-text linking: %d / %d passages", i + 1, len(pids))
    linker.phrase_vectors = None
    rows = []
    for qid, x in claims:
        ps = need[(x["subject_label"], tuple(x["subject"]))]
        hits = [(p, m) for p in ps for k in x["object"] for m in found.get((p, x["object_label"], k), ())]
        if not ps:
            cat = "no_label_passages"
        elif any(m[0] in ("dictionary", "variant") for _, m in hits):
            cat = "detection_miss_exact"
        elif hits:
            cat = "detection_miss_sapbert"
        else:
            cat = "not_stated"
        ex = sorted(hits, key=lambda h: -h[1][2])[:1]
        rows.append({"id": qid, "family": x["family"], "match": x["match"], "subject": x["subject"],
                     "object": x["object"], "category": cat,
                     "example": [ex[0][1][1], ex[0][1][0], ex[0][1][2], text[ex[0][0]][:200]] if ex else None})
    cats = pd.Series([r["category"] for r in rows]).value_counts().to_dict()
    out = {"graph_only": len(rows), "categories": cats,
           "by_family": pd.DataFrame(rows).groupby(["family", "category"]).size().unstack(fill_value=0)
           .to_dict(orient="index") if rows else {}, "claims": rows}
    with open(RETRIEVAL / "relink_diagnosis.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)
    log.info("diagnosis of remaining graph_only claims: %s", json.dumps({k: v for k, v in out.items()
                                                                         if k != "claims"}, default=str))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=int)
    ap.add_argument("--compare", action="store_true", help="before/after over the development questions")
    ap.add_argument("--diagnose", action="store_true", help="classify the remaining graph_only claims")
    a = ap.parse_args()
    start_logging(log)
    ap_diag = a.diagnose
    if a.compare:
        compare()
        return
    if ap_diag:
        diagnose(load_config())
        return
    rep = run(load_config(), a.sample)
    if a.sample:
        for e in rep["gained_embedding_examples"]:
            print(e)


if __name__ == "__main__":
    main()
