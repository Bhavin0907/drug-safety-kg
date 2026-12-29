"""Phase 5 step 5.8a: passage retrieval on DDIExtraction 2013 (Novelty 3, vector channel; external check).

The only externally labelled effectiveness measure Phase 5 can give. It compares the retrievers of the
vector channel on a public corpus with gold drug-drug interaction annotations:
  MedCPT    query / article encoders of the method (config dense), CLS pooling, inner product
  BGE-base  BAAI/bge-base-en-v1.5 (config dense.comparison_*), CLS pooling, L2-normalised, cosine, with the
            model card's query instruction; a general-domain comparison encoder
  BM25      bm25s with the configuration of step 5.2 (Lucene variant, k1, b, stopwords)

Task. Corpus: all 8,940 DDIExtraction 2013 sentences (train, test and test_ner splits; no model is trained
here, so the whole corpus can be searched). Queries: every unordered pair of entity names (lower-cased)
annotated as interacting in the test split, as "Does A interact with B?". A sentence is relevant to a query
when it carries a positive DDI annotation between entities with those two names, anywhere in the corpus.
Sentences that mention both drugs but are annotated as not interacting are NOT relevant: the task asks for
interaction evidence, not co-mention. MedCPT articles are encoded as single sequences (DDI sentences have
no title). Ties in a ranking are broken by sentence order, never in the query's favour.

Two reference rows, outside the comparison: MedCPT with (empty title, text) pair input, to check that the
single-sequence protocol does not handicap it, and a name-match ranking (both drug names present as strings),
to show how lexical the task is.

Metrics per retriever: MRR (first relevant), Recall@k and Hit@k (k = 1, 5, 10, 20), nDCG@10 (binary), and
co-mention discrimination: over queries with at least one co-mention negative, the share of
(relevant, co-mention negative) sentence pairs in which the relevant sentence scores higher (ties count
half). Paired bootstrap 95% intervals over queries (seeded) for each metric and for the MedCPT - other
differences. Breakdowns by DDI type and by collection (DrugBank / MedLine).

Outputs: data/processed/retrieval/ddi_eval.json; embeddings cached in data/processed/retrieval/ddi_eval/.
CLI:  python -m src.retrieval.ddi_eval   (log: logs/retrieval_ddi_eval.log)
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd

from src.ingest.common import PROCESSED, get_logger, start_logging
from src.retrieval.common import RETRIEVAL, load_config
from src.retrieval.dense_index import load_encoder

log = get_logger("retrieval_ddi_eval")
OUT = RETRIEVAL / "ddi_eval.json"
CACHE = RETRIEVAL / "ddi_eval"
KS = (1, 5, 10, 20)
BGE_INSTRUCTION = "Represent this sentence for searching relevant passages: "
TEMPLATE = "Does {a} interact with {b}?"


def norm(s: str) -> str:
    return " ".join(str(s).lower().split())


def build_task():
    S = pd.read_parquet(PROCESSED / "ddi2013_sentences.parquet").reset_index(drop=True)
    S["i"] = np.arange(len(S))
    E = pd.read_parquet(PROCESSED / "ddi2013_entities.parquet", columns=["sentence_id", "entity_id", "text"])
    name = dict(zip(E.entity_id, E.text.map(norm)))
    Pr = pd.read_parquet(PROCESSED / "ddi2013_pairs.parquet")
    Pr["a"], Pr["b"] = Pr.e1.map(name), Pr.e2.map(name)
    Pr = Pr[Pr.a.notna() & Pr.b.notna() & (Pr.a != Pr.b)]
    Pr["key"] = [tuple(sorted(x)) for x in zip(Pr.a, Pr.b)]
    sidx = dict(zip(S.sentence_id, S.i))
    pos = Pr[Pr.ddi]
    rel = pos.groupby("key").sentence_id.apply(lambda s: sorted({sidx[x] for x in s})).to_dict()
    comention = Pr.groupby("key").sentence_id.apply(lambda s: {sidx[x] for x in s}).to_dict()
    qp = pos[pos.split == "test"]
    qtype = qp.groupby("key").type.agg(lambda s: s.mode().iat[0]).to_dict()
    qcoll = qp.groupby("key").collection.agg(lambda s: s.mode().iat[0]).to_dict()
    keys = sorted(qtype)
    Q = pd.DataFrame({"key": keys, "query": [TEMPLATE.format(a=a, b=b) for a, b in keys],
                      "type": [qtype[k] for k in keys], "collection": [qcoll[k] for k in keys]})
    Q["relevant"] = [rel[k] for k in keys]
    Q["neg_comention"] = [sorted(comention[k] - set(rel[k])) for k in keys]
    return S, Q


# ---- retrievers: return a (n_queries x n_sentences) score matrix ----
def _encode(tok, model, a, b=None, maxlen=512, bs=64, cls_norm=False):
    import torch
    out = []
    with torch.no_grad():
        for i in range(0, len(a), bs):
            enc = tok(a[i:i + bs], *( [b[i:i + bs]] if b is not None else []), truncation=True, padding=True,
                      max_length=maxlen, return_tensors="pt")
            v = model(**enc).last_hidden_state[:, 0, :]
            if cls_norm:
                v = torch.nn.functional.normalize(v, dim=-1)
            out.append(v.numpy().astype(np.float32))
    return np.vstack(out)


def _cached(name: str, fn):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{name}.npy"
    if f.exists():
        return np.load(f)
    t0 = time.time()
    v = fn()
    np.save(f, v)
    log.info("  %s encoded: %s in %.0f s", name, v.shape, time.time() - t0)
    return v


def medcpt(S, Q, cfg):
    d = cfg["dense"]
    at, am = load_encoder(d["article_encoder"], d["article_revision"], d["seed"])
    A = _cached(f"medcpt_articles_{d['article_revision'][:8]}_{len(S)}",
                lambda: _encode(at, am, S.text.tolist(), maxlen=d["article_max_length"], bs=d["batch_size"]))
    qt, qm = load_encoder(d["query_encoder"], d["query_revision"], d["seed"])
    q = _encode(qt, qm, Q["query"].tolist(), maxlen=d["query_max_length"], bs=d["batch_size"])
    return q @ A.T


def bge(S, Q, cfg):
    d = cfg["dense"]
    tok, model = load_encoder(d["comparison_encoder"], d["comparison_revision"], d["seed"])
    A = _cached(f"bge_articles_{d['comparison_revision'][:8]}_{len(S)}",
                lambda: _encode(tok, model, S.text.tolist(), maxlen=512, bs=d["batch_size"], cls_norm=True))
    q = _encode(tok, model, [BGE_INSTRUCTION + x for x in Q["query"]], maxlen=512, bs=d["batch_size"],
                cls_norm=True)
    return q @ A.T


def medcpt_pair(S, Q, cfg):
    """Diagnostic variant: articles as the (title, text) pair the encoder was trained on, with an empty
    title, to check that the single-sequence protocol does not handicap MedCPT."""
    d = cfg["dense"]
    at, am = load_encoder(d["article_encoder"], d["article_revision"], d["seed"])
    A = _cached(f"medcpt_pair_articles_{d['article_revision'][:8]}_{len(S)}",
                lambda: _encode(at, am, [""] * len(S), S.text.tolist(), maxlen=d["article_max_length"],
                                bs=d["batch_size"]))
    qt, qm = load_encoder(d["query_encoder"], d["query_revision"], d["seed"])
    q = _encode(qt, qm, Q["query"].tolist(), maxlen=d["query_max_length"], bs=d["batch_size"])
    return q @ A.T


def name_match(S, Q, cfg):
    """Reference, not a retriever of the method: 1 if the sentence contains both drug names as strings
    (case-insensitive), else 0; ties broken by sentence order. Shows how lexical the task is."""
    low = [norm(t) for t in S.text]
    return np.array([[float(a in t and b in t) for t in low] for a, b in Q.key], dtype=np.float32)


def bm25(S, Q, cfg):
    import bm25s
    b = cfg["bm25"]
    r = bm25s.BM25(method=b["method"], k1=b["k1"], b=b["b"])
    r.index(bm25s.tokenize(S.text.tolist(), lower=True, stopwords=b["stopwords"], show_progress=False),
            show_progress=False)
    toks = bm25s.tokenize(Q["query"].tolist(), lower=True, stopwords=b["stopwords"], return_ids=False,
                          show_progress=False)
    return np.vstack([r.get_scores(t) for t in toks]).astype(np.float32)


# ---- metrics ----
def per_query(M: np.ndarray, Q: pd.DataFrame) -> pd.DataFrame:
    rows = []
    n = M.shape[1]
    for qi, (rel, neg) in enumerate(zip(Q.relevant, Q.neg_comention)):
        s = M[qi]
        order = np.lexsort((np.arange(n), -s))          # score desc, ties by sentence order
        rank = np.empty(n, dtype=np.int64)
        rank[order] = np.arange(1, n + 1)
        rr = np.sort(rank[rel])
        r = {"mrr": 1.0 / rr[0]}
        for k in KS:
            hit = int((rr <= k).sum())
            r[f"recall@{k}"] = hit / len(rel)
            r[f"hit@{k}"] = float(hit > 0)
        gains = 1.0 / np.log2(rr[rr <= 10] + 1)
        ideal = 1.0 / np.log2(np.arange(1, min(len(rel), 10) + 1) + 1)
        r["ndcg@10"] = gains.sum() / ideal.sum()
        if neg:
            a, b = s[rel][:, None], s[neg][None, :]
            r["comention_discrimination"] = float(((a > b).sum() + 0.5 * (a == b).sum()) / (a.size * b.size))
        else:
            r["comention_discrimination"] = np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def boot(x: np.ndarray, n: int, seed: int) -> list[float]:
    x = x[~np.isnan(x)]
    rng = np.random.default_rng(seed)
    m = rng.choice(x, size=(n, len(x)), replace=True).mean(axis=1)
    return [round(float(np.quantile(m, 0.025)), 4), round(float(np.quantile(m, 0.975)), 4)]


def paired(a: np.ndarray, b: np.ndarray, n: int, seed: int) -> dict:
    ok = ~(np.isnan(a) | np.isnan(b))
    d = a[ok] - b[ok]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(d), size=(n, len(d)))
    m = d[idx].mean(axis=1)
    return {"diff": round(float(d.mean()), 4), "ci95": [round(float(np.quantile(m, 0.025)), 4),
                                                         round(float(np.quantile(m, 0.975)), 4)]}


def run(cfg: dict, n_boot: int = 2000) -> dict:
    t0 = time.time()
    seed = cfg["dense"]["seed"]
    S, Q = build_task()
    log.info("DDIExtraction 2013: %d sentences; %d test-split interacting name pairs as queries; relevant "
             "sentences per query median %d (max %d); queries with a co-mention negative %d",
             len(S), len(Q), int(Q.relevant.map(len).median()), int(Q.relevant.map(len).max()),
             int((Q.neg_comention.map(len) > 0).sum()))
    res, pq = {}, {}
    for name, fn in [("BM25", bm25), ("MedCPT", medcpt), ("BGE-base", bge), ("MedCPT (pair input)", medcpt_pair),
                     ("Name match (reference)", name_match)]:
        t = time.time()
        M = fn(S, Q, cfg)
        pq[name] = per_query(M, Q)
        log.info("%s scored in %.0f s", name, time.time() - t)
    metrics = list(pq["BM25"].columns)
    for name, df in pq.items():
        res[name] = {m: {"mean": round(float(np.nanmean(df[m])), 4), "ci95": boot(df[m].to_numpy(), n_boot, seed)}
                     for m in metrics}
        res[name]["by_type"] = {t: {m: round(float(np.nanmean(df.loc[(Q.type == t).to_numpy(), m])), 4)
                                    for m in ("mrr", "recall@10", "comention_discrimination")} | {
                                    "n": int((Q.type == t).sum())} for t in sorted(Q.type.unique())}
        res[name]["by_collection"] = {c: {m: round(float(np.nanmean(df.loc[(Q.collection == c).to_numpy(), m])), 4)
                                          for m in ("mrr", "recall@10", "comention_discrimination")} | {
                                          "n": int((Q.collection == c).sum())} for c in sorted(Q.collection.unique())}
        log.info("%-22s MRR %.3f  R@1 %.3f  R@5 %.3f  R@10 %.3f  R@20 %.3f  nDCG@10 %.3f  co-mention disc. %.3f",
                 name, *(res[name][m]["mean"] for m in ("mrr", "recall@1", "recall@5", "recall@10", "recall@20",
                                                         "ndcg@10", "comention_discrimination")))
    diffs = {f"MedCPT - {o}": {m: paired(pq["MedCPT"][m].to_numpy(), pq[o][m].to_numpy(), n_boot, seed)
                                for m in ("mrr", "recall@10", "ndcg@10", "comention_discrimination")}
             for o in ("BGE-base", "BM25", "MedCPT (pair input)")}
    for k, v in diffs.items():
        log.info("%s: %s", k, {m: (x["diff"], x["ci95"]) for m, x in v.items()})
    out = {"config_version": cfg["version"], "template": TEMPLATE, "bge_instruction": BGE_INSTRUCTION,
           "sentences": len(S), "queries": len(Q),
           "relevant_per_query": {"median": float(Q.relevant.map(len).median()), "max": int(Q.relevant.map(len).max())},
           "queries_with_comention_negative": int((Q.neg_comention.map(len) > 0).sum()),
           "queries_by_type": Q.type.value_counts().to_dict(),
           "queries_by_collection": Q.collection.value_counts().to_dict(),
           "n_bootstrap": n_boot, "seed": seed, "results": res, "paired_differences": diffs,
           "models": {"MedCPT": [cfg["dense"]["query_encoder"], cfg["dense"]["query_revision"],
                                 cfg["dense"]["article_encoder"], cfg["dense"]["article_revision"]],
                      "BGE-base": [cfg["dense"]["comparison_encoder"], cfg["dense"]["comparison_revision"]],
                      "BM25": cfg["bm25"]},
           "seconds": round(time.time() - t0, 1)}
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)
    return out


def main() -> None:
    argparse.ArgumentParser().parse_args()
    start_logging(log)
    run(load_config())


if __name__ == "__main__":
    main()
