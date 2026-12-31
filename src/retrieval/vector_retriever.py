"""Phase 5 step 5.6a: vector channel, S_vector and text-only claims (Novelty 3).

The vector channel scores claims from FDA label text, which the graph deliberately does not hold
(phase-5.md). It works on the claims of the graph channel and on claims the text alone proposes.

Supporting passages. A passage supports a claim (subject, object) when it is linked to the subject (it is
from the subject drug's label, or mentions the subject) and mentions the object, by the links of step 5.1.
Similarity alone never makes a passage support a claim: the vector channel inherits the graph's identifier
discipline, so the omeprazole / esomeprazole confusion of step 5.2 cannot become a claim.

S_vector. sim(q, p) is the MedCPT inner product (query encoder vs article encoder). For a claim,
S_vector = F(max sim over its supporting passages), where F is the CDF of a fixed, query-independent
background distribution (config vector.background): the pooled top-100 similarities of templated
pseudo-questions built from seeded random Phase 4 claims. F puts S_vector on an absolute [0, 1] scale like
S_graph, with the same meaning in every question. A claim without a supporting passage has S_vector = 0.

Text-only claims. The question's entity pool is the set of passages linked to its drug-side entities (or,
when it names none, to its object entities). The pool_top_n most similar passages of the pool propose
claims: subject = the question's drug-side entity (or the passage's label drug), object = every node the
passage mentions of the family's object label (vector.object_label), restricted to the question's object
nodes when it names some. A proposed claim that the graph does not hold is text_only (S_graph = 0); this is
where label evidence absent from the graph enters.

Calibration: python -m src.retrieval.vector_retriever --calibrate  (writes vector_background.json:
quantiles, seed, counts, model revision; the pseudo-questions themselves are not stored).
Log: logs/retrieval_vector.log.
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import asdict, dataclass, field

import numpy as np
import pandas as pd

from src.ingest.common import get_logger, start_logging
from src.kg.common import KG
from src.retrieval.common import LINKS, PASSAGES, RETRIEVAL, load_config
from src.retrieval.dense_index import EMB, META, encode_queries, load_encoder

log = get_logger("retrieval_vector")
BACKGROUND = RETRIEVAL / "vector_background.json"
PASSAGE_COLS = ["pidx", "passage_id", "set_id", "spl_id", "version", "effective_time", "source", "section",
                "subsection_title", "char_start", "char_end", "title", "text", "is_highlights", "in_table",
                "is_combination"]


@dataclass
class Support:
    pidx: int
    passage_id: str
    sim: float
    s_vector: float


@dataclass
class TextClaim:
    family: str
    subject_label: str
    subject_keys: list[str]
    object_label: str
    object_key: str
    s_vector: float
    support: list[Support] = field(default_factory=list)


@dataclass
class VectorResult:
    pool: str                     # subject | object | none
    pool_size: int
    claim_support: dict           # (family, subject keys, object keys) -> (s_vector, [Support])
    text_claims: list[TextClaim]
    context: list[Support]        # best passages of the pool, claim or not
    status: list[str]
    seconds: float


class VectorRetriever:
    def __init__(self, cfg: dict | None = None):
        self.cfg = cfg or load_config()
        self.vc = self.cfg["vector"]
        self.emb = np.load(EMB)
        with open(META, encoding="utf-8") as f:
            self.meta = json.load(f)
        self.passages = pd.read_parquet(PASSAGES, columns=PASSAGE_COLS)
        self.links_kind = self.vc["links"]
        path = {"phase2": LINKS, "relinked": RETRIEVAL / "passage_links_relinked.parquet"}[self.links_kind]
        L = pd.read_parquet(path, columns=["passage_id", "link_kind", "node_label", "node_key", "in_graph"])
        L = L[L.in_graph]
        L["pidx"] = L.passage_id.map(dict(zip(self.passages.passage_id, self.passages.pidx)))
        self.by_node = {k: np.unique(g.pidx.to_numpy()) for k, g in L.groupby(["node_label", "node_key"])}
        lab = L[L.link_kind == "label_drug"]
        self.label_drugs = lab.groupby("pidx").node_key.apply(lambda s: sorted(set(s))).to_dict()
        men = L[L.link_kind == "mention"]
        self.mentions = {p: set(zip(g.node_label, g.node_key)) for p, g in men.groupby("pidx")}
        d = self.cfg["dense"]
        self.encoder = load_encoder(d["query_encoder"], d["query_revision"], d["seed"])
        self.cdf = None
        if BACKGROUND.exists():
            with open(BACKGROUND, encoding="utf-8") as f:
                bg = json.load(f)
            if bg["corpus_sha256"] != self.meta["corpus_sha256"]:
                raise RuntimeError("vector background was calibrated on another corpus; re-run --calibrate")
            self.cdf = np.array(bg["quantile_values"])
        log.info("vector retriever ready: %d passages, %d linked nodes (%s links), background %s", len(self.passages),
                 len(self.by_node), self.links_kind, "loaded" if self.cdf is not None else "MISSING")

    # ---- scale ----
    def s_vector(self, sim):
        """Background CDF of a similarity (piecewise linear between stored quantiles; 0 and 1 outside)."""
        q = np.linspace(0, 1, len(self.cdf))
        return np.interp(sim, self.cdf, q, left=0.0, right=1.0)

    def _pool(self, label: str, keys) -> np.ndarray:
        arrs = [self.by_node.get((label, k)) for k in keys]
        arrs = [a for a in arrs if a is not None]
        return np.unique(np.concatenate(arrs)) if arrs else np.array([], dtype=np.int64)

    def _support(self, sims, subj_label, subj_keys, obj_label, obj_keys) -> tuple[float, list[Support]]:
        both = np.intersect1d(self._pool(subj_label, subj_keys), self._pool(obj_label, obj_keys))
        if not len(both):
            return 0.0, []
        top = both[np.argsort(-sims[both], kind="stable")[: self.vc["passages_per_claim"]]]
        sv = self.s_vector(sims[top])
        return float(sv[0]), [Support(int(i), self.passages.passage_id.iat[i], round(float(sims[i]), 3),
                                      round(float(v), 4)) for i, v in zip(top, sv)]

    # ---- main entry ----
    def retrieve(self, query: str, graph, refs_side, refs_obj, families) -> VectorResult:
        """graph: GraphResult; refs_side / refs_obj: the question's drug-side and object EntityRefs."""
        if self.cdf is None:
            raise RuntimeError("no vector background; run python -m src.retrieval.vector_retriever --calibrate")
        t0 = time.time()
        sims = self.emb @ encode_queries([query], self.cfg, self.encoder)[0]
        status = []
        support = {}
        for c in graph.claims:
            key = (c.family, tuple(c.subject.keys), tuple(c.object.keys))
            support[key] = self._support(sims, c.subject.label, c.subject.keys, c.object.label, c.object.keys)
        if refs_side:
            pool = np.unique(np.concatenate([self._pool(r.label, r.keys) for r in refs_side]))
            kind = "subject"
        elif refs_obj:
            pool = np.unique(np.concatenate([self._pool(r.label, r.keys) for r in refs_obj]))
            kind = "object"
        else:
            pool, kind = np.arange(len(self.passages)), "none"
            status.append("no_linked_entity:whole_corpus")
        if kind != "none" and not len(pool):
            status.append("no_label_passages_for_entities")
        order = pool[np.argsort(-sims[pool], kind="stable")] if len(pool) else pool
        sv_ctx = self.s_vector(sims[order[: self.vc["context_passages"]]]) if len(order) else []
        context = [Support(int(i), self.passages.passage_id.iat[i], round(float(sims[i]), 3), round(float(v), 4))
                   for i, v in zip(order[: self.vc["context_passages"]], sv_ctx)]

        # text-only proposals from the best passages of the pool
        # A pair is covered once, at node-key level and (for interactions) in either direction, so a text
        # proposal that restates a graph claim, or an earlier proposal, in other keys or order is not added again.
        covered = set()

        def cover(f, sks, oks):
            for a in sks:
                for b in oks:
                    covered.add((f, a, b))
                    if f == "interaction":
                        covered.add((f, b, a))

        for c in graph.claims:
            cover(c.family, c.subject.keys, c.object.keys)
        text_claims: dict[tuple, TextClaim] = {}
        if kind != "none":
            named = {(r.label, k) for r in refs_obj for k in r.keys}
            # two or more named drug-side entities: the question is about those entities (step 5.4), so
            # interaction proposals stay within the named set rather than reaching third drugs
            side_named = {(r.label, k) for r in refs_side for k in r.keys} if len(refs_side) >= 2 else set()
            for i in order[: self.vc["pool_top_n"]]:
                ment = self.mentions.get(int(i), set())
                for f in families:
                    labels = set(self.vc["object_label"][f])
                    objs = {m for m in ment if m[0] in labels}
                    if named:
                        objs &= named
                    if f == "interaction" and side_named:
                        objs &= side_named
                    subjects = ([(r.label, tuple(r.keys)) for r in refs_side] if kind == "subject" else
                                [("Drug", (d,)) for d in self.label_drugs.get(int(i), [])])
                    for sl, sk in subjects:
                        for ol, ok in objs:
                            if ok in sk or any((f, a, ok) in covered for a in sk):
                                continue
                            s, sup = self._support(sims, sl, list(sk), ol, [ok])
                            text_claims[(f, sk, (ok,))] = TextClaim(f, sl, list(sk), ol, ok, s, sup)
                            cover(f, sk, [ok])
        tc = sorted(text_claims.values(), key=lambda t: (-t.s_vector, t.family, t.object_key))
        kept = []
        for f in families:
            kept += [t for t in tc if t.family == f][: self.vc["text_only_top_k"]]
        return VectorResult(kind, int(len(pool)), support, kept, context, status, round(time.time() - t0, 2))


def calibrate(cfg: dict) -> dict:
    """Background CDF of S_vector from templated pseudo-questions over seeded random Phase 4 claims."""
    bc = cfg["vector"]["background"]
    with open(META, encoding="utf-8") as f:
        meta = json.load(f)
    # the background is the S_vector scale: built from the pre-label claim table and held fixed across graph
    # configurations, so that Phase 6 compares the configurations on one scale
    c = pd.read_parquet(KG / "claim_scores_pre_label.parquet", columns=["family", "a_name", "b_name", "score"])
    c = c[c.score > 0]
    qs = []
    for fam, tpl in bc["templates"].items():
        if fam == "mechanism":
            s = c[c.family == "adverse_reaction"].drop_duplicates("a_name").sample(bc["per_family"], random_state=bc["seed"])
            qs += [tpl.format(a=r.a_name) for r in s.itertuples()]
        else:
            s = c[c.family == fam].sample(bc["per_family"], random_state=bc["seed"])
            qs += [tpl.format(a=r.a_name, b=str(r.b_name).lower()) for r in s.itertuples()]
    emb = np.load(EMB)
    d = cfg["dense"]
    enc = load_encoder(d["query_encoder"], d["query_revision"], d["seed"])
    pooled = []
    for i in range(0, len(qs), 64):
        Q = encode_queries(qs[i:i + 64], cfg, enc)
        S = Q @ emb.T
        pooled.append(np.sort(np.partition(S, -bc["top_n"], axis=1)[:, -bc["top_n"]:], axis=1).ravel())
        log.info("  background: %d / %d pseudo-questions", min(i + 64, len(qs)), len(qs))
    x = np.concatenate(pooled)
    qv = np.quantile(x, np.linspace(0, 1, bc["quantiles"]))
    out = {"method": "pooled top-n MedCPT similarities of templated pseudo-questions", "n_questions": len(qs),
           "top_n": bc["top_n"], "n_values": int(len(x)), "seed": bc["seed"], "templates": bc["templates"],
           "query_encoder": d["query_encoder"], "query_revision": d["query_revision"],
           "corpus_sha256": meta["corpus_sha256"], "quantile_values": [round(float(v), 4) for v in qv],
           "summary": {k: round(float(np.quantile(x, k)), 2) for k in (0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99)},
           "config_version": cfg["version"]}
    with open(BACKGROUND, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    log.info("background written: %d values from %d pseudo-questions; quantiles %s", len(x), len(qs), out["summary"])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--calibrate", action="store_true")
    a = ap.parse_args()
    start_logging(log)
    if a.calibrate:
        calibrate(load_config())


if __name__ == "__main__":
    main()
