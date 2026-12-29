"""Phase 5 step 5.2: dense passage index with MedCPT (Novelty 3, vector channel).

Every passage of step 5.1 is embedded by the MedCPT article encoder as the pair (title, text), with the
[CLS] vector of the last layer as its embedding, as in the model card. Queries are embedded by the
paired MedCPT query encoder, and similarity is the inner product (MedCPT vectors are not normalised).

The encoder runs on CPU over passages sorted by token length (shortest first, ties by pidx), in batches,
so padding is small; the order is deterministic. Embeddings are written in shards of `SHARD` passages
(data/processed/retrieval/dense_shards/), and a shard that already exists for the same model revision and
corpus is reused, so an interrupted run resumes where it stopped. When all shards exist they are assembled
in pidx order into dense_medcpt.npy (float32, n_passages x 768), with dense_medcpt.json (model, revision,
corpus checksum, counts of truncated passages, timing).

Search is exact: the query vector times the passage matrix (107k x 768 fits in memory), no approximate
index. A few smoke queries at the end print their top passages to the log for inspection; they are not
an evaluation (step 5.8 evaluates retrieval on DDIExtraction 2013).
Log: logs/retrieval_dense_index.log.
"""
from __future__ import annotations

import hashlib
import json
import os
import time

import numpy as np
import pandas as pd

from src.ingest.common import RAW, get_logger, start_logging
from src.retrieval.common import PASSAGES, RETRIEVAL, load_config

log = get_logger("retrieval_dense_index")
SHARD = 4096
SHARDS = RETRIEVAL / "dense_shards"
EMB = RETRIEVAL / "dense_medcpt.npy"
META = RETRIEVAL / "dense_medcpt.json"
SMOKE = ["Does fluconazole increase warfarin levels?",
         "Is metformin contraindicated in renal impairment?",
         "What adverse reactions does isotretinoin cause?",
         "How does omeprazole work?"]


def _env() -> None:
    os.environ.setdefault("HF_HOME", str(RAW / "models"))
    os.environ.setdefault("HF_HUB_DISABLE_TELEMETRY", "1")
    os.environ.setdefault("HF_HUB_DISABLE_SYMLINKS_WARNING", "1")


def load_encoder(name: str, revision: str, seed: int):
    """(tokenizer, model) at a pinned revision; downloaded once, then read from data/raw/models/."""
    _env()
    import torch
    from huggingface_hub import snapshot_download
    from transformers import AutoModel, AutoTokenizer
    torch.manual_seed(seed)
    try:
        path = snapshot_download(name, revision=revision, local_files_only=True)
    except Exception:
        path = snapshot_download(name, revision=revision)
    tok = AutoTokenizer.from_pretrained(path)
    model = AutoModel.from_pretrained(path).eval()
    return tok, model


def encode_queries(queries: list[str], cfg: dict | None = None, encoder=None) -> np.ndarray:
    """MedCPT query embeddings (float32, len(queries) x 768)."""
    import torch
    d = (cfg or load_config())["dense"]
    tok, model = encoder or load_encoder(d["query_encoder"], d["query_revision"], d["seed"])
    with torch.no_grad():
        enc = tok(queries, truncation=True, padding=True, max_length=d["query_max_length"], return_tensors="pt")
        return model(**enc).last_hidden_state[:, 0, :].numpy().astype(np.float32)


def corpus_checksum(p: pd.DataFrame) -> str:
    h = hashlib.sha256()
    for pid, t, x in zip(p.passage_id, p.title, p.text):
        h.update(f"{pid}\x1f{t}\x1f{x}\x1e".encode("utf-8"))
    return h.hexdigest()


def build(cfg: dict) -> dict:
    import torch
    d = cfg["dense"]
    p = pd.read_parquet(PASSAGES, columns=["pidx", "passage_id", "title", "text"])
    assert (p.pidx.to_numpy() == np.arange(len(p))).all(), "passages must be in pidx order"
    checksum = corpus_checksum(p)
    tok, model = load_encoder(d["article_encoder"], d["article_revision"], d["seed"])
    log.info("MedCPT article encoder %s @ %s loaded; %d passages; corpus sha256 %s",
             d["article_encoder"], d["article_revision"][:12], len(p), checksum[:12])

    # token lengths of (title, text) pairs, without truncation, to count truncated passages and sort
    lens = np.array([len(x) for x in tok(p.title.tolist(), p.text.tolist(), truncation=False)["input_ids"]])
    maxlen = d["article_max_length"]
    n_trunc = int((lens > maxlen).sum())
    log.info("  token length median %d, 99th pct %d, max %d; %d passages over %d tokens are truncated",
             int(np.median(lens)), int(np.percentile(lens, 99)), int(lens.max()), n_trunc, maxlen)
    order = np.lexsort((p.pidx.to_numpy(), lens))        # by length, ties by pidx

    SHARDS.mkdir(parents=True, exist_ok=True)
    tag = f"{d['article_revision'][:12]}_{checksum[:12]}"
    for old in SHARDS.glob("shard_*.npz"):
        if tag not in old.name:
            old.unlink()                                  # shards of another model revision or corpus
    n_shards = (len(p) + SHARD - 1) // SHARD
    titles, texts = p.title.to_numpy(), p.text.to_numpy()
    t0, done = time.time(), 0
    torch.set_grad_enabled(False)
    for s in range(n_shards):
        f = SHARDS / f"shard_{s:03d}_{tag}.npz"
        idx = order[s * SHARD:(s + 1) * SHARD]
        if f.exists():
            done += len(idx)
            continue
        out = np.empty((len(idx), model.config.hidden_size), dtype=np.float32)
        for b in range(0, len(idx), d["batch_size"]):
            j = idx[b:b + d["batch_size"]]
            enc = tok(titles[j].tolist(), texts[j].tolist(), truncation=True, padding=True,
                      max_length=maxlen, return_tensors="pt")
            out[b:b + len(j)] = model(**enc).last_hidden_state[:, 0, :].numpy()
        np.savez(f, pidx=idx, emb=out)
        done += len(idx)
        el = time.time() - t0
        log.info("  shard %d / %d written: %d / %d passages, %.0f s elapsed", s + 1, n_shards, done, len(p), el)

    emb = np.empty((len(p), model.config.hidden_size), dtype=np.float32)
    seen = np.zeros(len(p), dtype=bool)
    for s in range(n_shards):
        z = np.load(SHARDS / f"shard_{s:03d}_{tag}.npz")
        emb[z["pidx"]] = z["emb"]
        seen[z["pidx"]] = True
    assert seen.all(), "missing passages in shards"
    assert np.isfinite(emb).all(), "non-finite embeddings"
    np.save(EMB, emb)
    norms = np.linalg.norm(emb, axis=1)
    meta = {"model": d["article_encoder"], "revision": d["article_revision"], "pooling": "cls",
            "similarity": "inner_product", "max_length": maxlen, "input": "(title, text) pair",
            "n_passages": len(p), "dim": int(emb.shape[1]), "corpus_sha256": checksum,
            "passages_truncated": n_trunc, "token_length_median": int(np.median(lens)),
            "token_length_max": int(lens.max()), "norm_min": float(norms.min()), "norm_max": float(norms.max()),
            "encode_seconds_this_run": round(time.time() - t0, 1), "config_version": cfg["version"]}
    with open(META, "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)
    log.info("wrote %s %s and %s", EMB.name, emb.shape, META.name)
    return meta


def smoke(cfg: dict, k: int = 3) -> None:
    p = pd.read_parquet(PASSAGES, columns=["title", "text"])
    emb = np.load(EMB)
    q = encode_queries(SMOKE, cfg)
    sims = q @ emb.T
    for qi, text in enumerate(SMOKE):
        log.info("smoke query: %s", text)
        for r, i in enumerate(np.argsort(-sims[qi], kind="stable")[:k], 1):
            log.info("  %d. %.2f  [%s] %s", r, sims[qi, i], p.title.iat[i], p.text.iat[i][:160])


def main() -> None:
    start_logging(log)
    cfg = load_config()
    log.info("Step 5.2 dense index (config %s)", cfg["version"])
    build(cfg)
    smoke(cfg)


if __name__ == "__main__":
    main()
