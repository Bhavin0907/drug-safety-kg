"""Phase 5 step 5.2: BM25 index over the passage corpus (lexical baseline and backup for Novelty 3).

BM25 scores a passage by the query words it contains, weighting rare words more and damping long
passages. It is a baseline in Phase 6 and, inside the method, a lexical backup for exact drug and
reaction names that dense embeddings can blur.

Each passage is indexed as "title text" (the same title as for the dense index, so the label's drug name
is searchable). Tokenisation: lower case, words of two or more characters, the bm25s English stopword
list, no stemming (config/retrieval.yaml). Scoring: bm25s, Lucene variant, k1 = 1.2, b = 0.75. Document
ids are pidx, as in the dense index.

Output: data/processed/retrieval/bm25/ (bm25s index files) and bm25.json (parameters, vocabulary size,
corpus checksum). Smoke queries print their top passages to the log for inspection, not evaluation.
Log: logs/retrieval_bm25_index.log.
"""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from src.ingest.common import get_logger, start_logging
from src.retrieval.common import PASSAGES, RETRIEVAL, load_config
from src.retrieval.dense_index import SMOKE, corpus_checksum

log = get_logger("retrieval_bm25_index")
INDEX = RETRIEVAL / "bm25"
META = RETRIEVAL / "bm25.json"


def tokenize(texts: list[str], cfg: dict):
    import bm25s
    b = cfg["bm25"]
    if b["stemmer"] is not None:
        raise ValueError("stemming is not configured in this phase (would need PyStemmer)")
    return bm25s.tokenize(texts, lower=True, stopwords=b["stopwords"], show_progress=False)


def load_index():
    import bm25s
    return bm25s.BM25.load(str(INDEX))


def search(retriever, queries: list[str], cfg: dict, k: int = 10) -> tuple[np.ndarray, np.ndarray]:
    """(pidx, scores), each len(queries) x k, best first."""
    docs, scores = retriever.retrieve(tokenize(queries, cfg), k=k, show_progress=False, n_threads=1)
    return docs, scores


def main() -> None:
    import bm25s
    start_logging(log)
    cfg = load_config()
    b = cfg["bm25"]
    log.info("Step 5.2 BM25 index (config %s): method %s, k1 %.2f, b %.2f, stopwords %s, stemmer %s",
             cfg["version"], b["method"], b["k1"], b["b"], b["stopwords"], b["stemmer"])
    p = pd.read_parquet(PASSAGES, columns=["pidx", "passage_id", "title", "text"])
    assert (p.pidx.to_numpy() == np.arange(len(p))).all(), "passages must be in pidx order"
    t0 = time.time()
    tokens = tokenize((p.title + " " + p.text).tolist(), cfg)
    n_tok = np.array([len(x) for x in tokens.ids])
    log.info("  %d passages tokenised: vocabulary %d, tokens per passage median %d, %d passages empty",
             len(p), len(tokens.vocab), int(np.median(n_tok)), int((n_tok == 0).sum()))
    retriever = bm25s.BM25(method=b["method"], k1=b["k1"], b=b["b"])
    retriever.index(tokens, show_progress=False)
    INDEX.mkdir(parents=True, exist_ok=True)
    retriever.save(str(INDEX), show_progress=False)
    meta = {"library": f"bm25s {bm25s.__version__}", "method": b["method"], "k1": b["k1"], "b": b["b"],
            "stopwords": b["stopwords"], "stemmer": b["stemmer"], "input": "title + ' ' + text",
            "n_passages": len(p), "vocabulary": len(tokens.vocab), "tokens_median": int(np.median(n_tok)),
            "passages_empty": int((n_tok == 0).sum()), "corpus_sha256": corpus_checksum(p),
            "build_seconds": round(time.time() - t0, 1), "config_version": cfg["version"]}
    with open(META, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)
    log.info("wrote %s/ and %s in %.1f s", INDEX.name, META.name, meta["build_seconds"])

    retriever = load_index()            # smoke queries run on the saved index, as later steps will
    docs, scores = search(retriever, SMOKE, cfg, k=3)
    for qi, q in enumerate(SMOKE):
        log.info("smoke query: %s", q)
        for r, (i, sc) in enumerate(zip(docs[qi], scores[qi]), 1):
            log.info("  %d. %.2f  [%s] %s", r, sc, p.title.iat[i], p.text.iat[i][:160])


if __name__ == "__main__":
    main()
