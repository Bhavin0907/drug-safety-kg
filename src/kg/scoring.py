"""Phase 4, step 4.8: claim scoring by uncertainty propagation (Novelty 2).

  path confidence  C(p) = product of c(e) over the edges of p           (c(e) from confidence.py)
  per source s     A_s  = min(1 - prod over s's groups g of (1 - C(rep_g)), cap_s)
  claim score      S    = 1 - product over sources s of (1 - A_s)       (noisy-OR)
  cap_s = confidence of s's strongest assertion edge for the claim (config/scoring.yaml per_source_cap;
  without the cap, S is the noisy-OR over all groups).

Noisy-OR treats its inputs as independent evidence, so it combines de-duplicated evidence groups
(paths.dedup, config/paths.yaml evidence_identity), never raw paths: a path whose evidence traces to the
same source records as another counts once, through its group's representative (fewest edges).

Claim families:
  interaction        (Drug, Drug): paths of the enabled interaction shapes (config/paths.yaml).
  adverse_reaction   (Drug, Reaction): direct CAUSES (SIDER) and REPORTED_WITH (FAERS) edges; every
                     edge is its own evidence group (default identifier edge_id).
  contraindication   (Drug, Condition): direct CONTRAINDICATED_IN edges (DrugCentral only, so one group).

score_paths() scores one claim from its paths and returns every group with its path confidence and
members, so the score can be explained (input to Phase 5 retrieval). ClaimTable holds all claims of a
family as index arrays, so that any vector of edge confidences can be scored at once (used by
sensitivity.py); score_paths() and ClaimTable must agree, which main() checks.

Ablation modes of ClaimTable.score (for sensitivity.py): dedup=False combines every path; combine="max"
takes the best single path instead of noisy-OR; cap=False drops the per-source cap.

main(): checks, graph-wide scores of both families at the current confidence config, top claims.
Outputs data/processed/kg/claim_scores.parquet and data/processed/kg/scoring.json; log logs/kg_scoring.log.
Run after confidence.py.
"""
from __future__ import annotations

import json
import math
import time
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg import paths as P
from src.kg.common import KG, claim_edge, configuration, driver, excluded_sources, tagged

log = get_logger("kg_scoring")
SCORING = REPO_ROOT / "config" / "scoring.yaml"
DIRECT = {  # family: (relationship types, end label, end key, end name)
    "adverse_reaction": (["CAUSES", "REPORTED_WITH"], "Reaction", "pt_key", "pt_name"),
    "contraindication": (["CONTRAINDICATED_IN"], "Condition", "condition_id", "name"),
}


def load_scoring() -> dict:
    return yaml.safe_load(SCORING.read_text(encoding="utf-8"))


def assertion_edge(path: P.Path, scfg: dict) -> P.EdgeStep:
    a = [e for e in path.edges if e.type in scfg["assertion_types"]]
    if len(a) != 1:
        raise ValueError(f"path without exactly one assertion edge: {path.signature}")
    return a[0]


CONFIDENCE = REPO_ROOT / "config" / "confidence.yaml"


def inference_factor_config() -> float:
    """The inference penalty of config/confidence.yaml (1.0 if absent)."""
    c = yaml.safe_load(CONFIDENCE.read_text(encoding="utf-8"))
    return float(c.get("inference_penalty", {}).get("factor", 1.0))


def path_factor(path: P.Path, inference_factor: float) -> float:
    return inference_factor if P.is_class_inference(path) else 1.0


def path_confidence(path: P.Path, inference_factor: float = 1.0) -> float:
    """Product of c(e) along the path, times the inference penalty for a class-inference path."""
    return math.prod(e.components["confidence"] for e in path.edges) * path_factor(path, inference_factor)


def noisy_or(values) -> float:
    return 1.0 - math.prod(1.0 - v for v in values)


@dataclass
class GroupScore:
    path_confidence: float
    source: str                         # source of the assertion edge
    assertion_confidence: float         # c(e) of the assertion edge (the per-source cap candidate)
    representative: str                 # path signature
    edge_ids: list[str]
    evidence_key: list[str]
    members: int
    inference_factor: float = 1.0       # penalty applied to this path (1.0: not a class inference)


@dataclass
class ClaimScore:
    score: float
    best_path: float
    groups: list[GroupScore]            # sorted by path confidence, highest first
    paths: int
    per_source: dict                    # source -> {noisy_or, cap, contribution}

    def to_dict(self) -> dict:
        return {"score": self.score, "best_path": self.best_path, "paths": self.paths,
                "per_source": self.per_source, "groups": [g.__dict__ for g in self.groups]}


def score_paths(paths: list[P.Path], cfg: dict, scfg: dict, inference_factor: float | None = None) -> ClaimScore:
    """Noisy-OR over the de-duplicated evidence groups of one claim's paths, with the per-source cap.
    inference_factor: the inference penalty (default: config/confidence.yaml)."""
    f = inference_factor_config() if inference_factor is None else inference_factor
    groups = []
    for g in P.dedup(paths, cfg):
        r = g.representative
        a = assertion_edge(r, scfg)
        groups.append(GroupScore(path_confidence(r, f), a.core["source"], a.components["confidence"], r.signature,
                                 [e.core["edge_id"] for e in r.edges], g.key, len(g.members), path_factor(r, f)))
    groups.sort(key=lambda g: (-g.path_confidence, g.edge_ids))
    per = {}
    for src in sorted({g.source for g in groups}):
        gs = [g for g in groups if g.source == src]
        no = noisy_or(g.path_confidence for g in gs)
        cap = max(g.assertion_confidence for g in gs)
        per[src] = {"noisy_or": no, "cap": cap, "contribution": min(no, cap) if scfg["per_source_cap"] else no}
    pcs = [g.path_confidence for g in groups]
    return ClaimScore(noisy_or(v["contribution"] for v in per.values()), max(pcs, default=0.0), groups, len(paths),
                      per)


def score_interaction(session, a: P.NodeRef, b: P.NodeRef, cfg: dict, scfg: dict) -> ClaimScore:
    ps = P.interaction_paths(session, a, b, cfg)
    if not ps.complete:
        raise RuntimeError(f"incomplete path enumeration for {a} - {b}: {ps.queries}")
    return score_paths(ps.paths, cfg, scfg)


# ---------------------------------------------------------------- graph-wide claim tables ------------------------

class _Pack:
    """Evidence items (groups or paths) of all claims, sorted by (claim, source), as index arrays.

    claim, src    claim index and source code of every item
    edge, start   edge indices of every item's path, concatenated; start offset of each item
    assertion     edge index of every item's assertion edge
    claim_start   first item of each claim; cs_start: first item of each (claim, source) block;
    cs_claim_start: first block of each claim
    """

    def __init__(self, items: list[tuple], n_claims: int):
        items = sorted(items, key=lambda x: (x[0], x[1]))
        # 5th element: the path is a class inference (inference penalty applies); absent means no
        self.inference = np.array([bool(x[4]) if len(x) > 4 else False for x in items], dtype=bool)
        self.claim = np.array([x[0] for x in items], dtype=np.int64)
        self.src = np.array([x[1] for x in items], dtype=np.int64)
        lens = np.array([len(x[2]) for x in items], dtype=np.int64)
        self.start = np.concatenate([[0], np.cumsum(lens)[:-1]])
        self.edge = np.array([i for x in items for i in x[2]], dtype=np.int64)
        self.assertion = np.array([x[3] for x in items], dtype=np.int64)
        self.claim_start = np.searchsorted(self.claim, np.arange(n_claims))
        new = np.ones(len(items), dtype=bool)
        new[1:] = (self.claim[1:] != self.claim[:-1]) | (self.src[1:] != self.src[:-1])
        self.cs_start = np.flatnonzero(new)
        self.cs_claim_start = np.searchsorted(self.claim[self.cs_start], np.arange(n_claims))
        if len(np.unique(self.claim)) != n_claims:
            raise ValueError("a claim without evidence")

    def score(self, conf: np.ndarray, combine: str, cap: bool, inference_factor: float = 1.0) -> np.ndarray:
        pc = np.multiply.reduceat(conf[self.edge], self.start)      # path confidence = product along the chain
        pc = np.where(self.inference, pc * inference_factor, pc)     # inference penalty on class-inference paths
        if combine == "max":
            return np.maximum.reduceat(pc, self.claim_start)
        if combine != "noisy_or":
            raise ValueError(combine)
        if not cap:
            return 1.0 - np.multiply.reduceat(1.0 - pc, self.claim_start)
        per_src = 1.0 - np.multiply.reduceat(1.0 - pc, self.cs_start)
        per_src = np.minimum(per_src, np.maximum.reduceat(conf[self.assertion], self.cs_start))
        return 1.0 - np.multiply.reduceat(1.0 - per_src, self.cs_claim_start)

    def counts(self) -> np.ndarray:
        return np.diff(np.append(self.claim_start, len(self.claim)))


class ClaimTable:
    """All claims of one family as index arrays over an edge universe.

    claims  DataFrame, one row per claim (family, a_key, a_name, b_key, b_name, ...)
    g, p    _Pack of the de-duplicated evidence groups (representative paths) and of every path
    Items are (claim index, source code, edge indices of the path, edge index of the assertion edge).
    """

    def __init__(self, claims: pd.DataFrame, groups: list, allpaths: list, cap: bool = True,
                 inference_factor: float | None = None):
        self.claims = claims.reset_index(drop=True)
        self.g, self.p = _Pack(groups, len(self.claims)), _Pack(allpaths, len(self.claims))
        self.cap = cap
        self.inference_factor = inference_factor_config() if inference_factor is None else inference_factor

    def score(self, conf: np.ndarray, dedup: bool = True, combine: str = "noisy_or", cap: bool | None = None,
              inference_factor: float | None = None) -> np.ndarray:
        """Claim scores for edge confidences `conf` (indexed like the edge universe); inference_factor overrides
        the configured inference penalty (sensitivity analysis)."""
        f = self.inference_factor if inference_factor is None else inference_factor
        return (self.g if dedup else self.p).score(conf, combine, self.cap if cap is None else cap, f)

    def n_groups(self) -> np.ndarray:
        return self.g.counts()

    def n_paths(self) -> np.ndarray:
        return self.p.counts()

    def n_sources(self) -> np.ndarray:
        return np.diff(np.append(self.g.cs_claim_start, len(self.g.cs_start)))


# claim-edge guard (src/kg/common.py): negated label edges, and edges of sources outside the active graph
# configuration, are neither in the edge universe nor claims
def edges_q(t: str) -> str:
    return (f"MATCH ()-[e:{t}]->() WHERE {claim_edge('e')} "
            "RETURN e.edge_id AS edge_id, type(e) AS type, e.source AS source, e.confidence AS confidence")


def direct_q(types: str, label: str, key: str, name: str) -> str:
    return (f"MATCH (d:Drug)-[e:{types}]->(r:{label}) WHERE {claim_edge('e')} "
            f"RETURN d.rxcui AS a_key, d.name AS a_name, toString(r.{key}) AS b_key, r.{name} AS b_name, "
            "e.edge_id AS edge_id, e.source AS source")



def edge_universe(session, types: list[str]) -> pd.DataFrame:
    df = pd.concat([pd.DataFrame(session.run(edges_q(t)).data()) for t in types], ignore_index=True)
    if df.edge_id.duplicated().any():
        raise ValueError("duplicate edge_id across types")
    return df


def interaction_table(session, cfg: dict, scfg: dict, eidx: dict[str, int], srcs: dict[str, int]
                      ) -> tuple[ClaimTable, dict]:
    pairs = defaultdict(list)
    for shape in P.interaction_shapes(cfg):
        for pat in shape.patterns:
            for k, v in P.enumerate_all(session, pat).items():
                for p in v:
                    p.shape, p.kind = shape.name, shape.kind
                pairs[k].extend(v)
    claims, groups, allp, kinds = [], [], [], []
    for i, (k, ps) in enumerate(sorted(pairs.items())):
        claims.append({"family": "interaction", "a_key": k[0], "a_name": ps[0].nodes[0].name, "b_key": k[1],
                       "b_name": ps[0].nodes[-1].name})
        def item(p):
            a = assertion_edge(p, scfg)
            return (i, srcs[a.core["source"]], [eidx[e.core["edge_id"]] for e in p.edges], eidx[a.core["edge_id"]],
                    P.is_class_inference(p))
        groups.extend(item(g.representative) for g in P.dedup(ps, cfg))
        allp.extend(item(p) for p in ps)
        kinds.append(",".join(sorted({p.shape for p in ps})))
    c = pd.DataFrame(claims)
    c["shapes"] = kinds
    return ClaimTable(c, groups, allp, scfg["per_source_cap"]), pairs


def direct_table(session, family: str, cfg: dict, scfg: dict, eidx: dict[str, int], srcs: dict[str, int]
                 ) -> ClaimTable:
    """Claims supported by single edges between the two nodes. Evidence groups follow
    config/paths.yaml evidence_identity: by default every edge is its own group; "@endpoints" puts one
    source's edges between the same two nodes into one group (representative: lowest edge_id, the
    paths.dedup order for 1-edge paths)."""
    types, label, key, name = DIRECT[family]
    ev = cfg["evidence_identity"]
    q = direct_q("|".join(types), label, key, name)
    df = pd.DataFrame(session.run(q).data()).sort_values(["a_key", "b_key", "edge_id"])
    df["ident"] = df.edge_id
    for t in types:
        for src, fields in ev["identifiers"].get(t, {}).items():
            if fields == ["@endpoints"]:
                m = df.edge_id.str.startswith(f"{src}:{t}:")
                df.loc[m, "ident"] = f"{src}:{t}:@endpoints:" + df.a_key[m] + ":" + df.b_key[m]
            elif fields != ["edge_id"]:
                raise SystemExit(f"direct_table supports only edge_id and @endpoints identifiers ({t}, {src})")
    if ev["default"] != ["edge_id"]:
        raise SystemExit("direct_table assumes the default identifier edge_id")
    df["claim"] = df.groupby(["a_key", "b_key"], sort=False).ngroup()
    claims = df.drop_duplicates("claim")[["claim", "a_key", "a_name", "b_key", "b_name"]].sort_values("claim")
    claims.insert(0, "family", family)
    if not set(types) <= set(scfg["assertion_types"]):
        raise SystemExit(f"{family}: {types} must be assertion types in config/scoring.yaml")
    reps = df.drop_duplicates(["claim", "ident"])           # sorted by edge_id within each claim

    def items(d):
        ix = [eidx[e] for e in d.edge_id]
        return [(c, srcs[s], [i], i) for c, s, i in zip(d.claim.tolist(), d.source.tolist(), ix)]
    t = ClaimTable(claims.drop(columns="claim"), items(reps), items(df), scfg["per_source_cap"])
    t.claims["sources"] = df.groupby("claim").source.agg(lambda s: ",".join(sorted(set(s)))).sort_index().to_numpy()
    return t


def build(session, cfg: dict, scfg: dict) -> tuple[pd.DataFrame, dict[str, ClaimTable], dict]:
    """Edge universe and the claim tables of all families."""
    edges = edge_universe(session, ["INTERACTS_WITH", "IN_CLASS"] + [t for ts, *_ in DIRECT.values() for t in ts])
    eidx = dict(zip(edges.edge_id, range(len(edges))))
    srcs = {s: i for i, s in enumerate(sorted(edges.source.unique()))}
    t0 = time.time()
    inter, pairs = interaction_table(session, cfg, scfg, eidx, srcs)
    log.info("interaction claims: %d pairs, %d paths, %d evidence groups (%.1fs)", len(inter.claims),
             len(inter.p.claim), len(inter.g.claim), time.time() - t0)
    tables = {"interaction": inter}
    for fam in DIRECT:
        t0 = time.time()
        tables[fam] = direct_table(session, fam, cfg, scfg, eidx, srcs)
        log.info("%s claims: %d node pairs, %d edges (%.1fs)", fam, len(tables[fam].claims),
                 len(tables[fam].g.claim), time.time() - t0)
    return edges, tables, pairs


def scored(t: ClaimTable, conf: np.ndarray) -> pd.DataFrame:
    df = t.claims.copy()
    df["score"] = t.score(conf)
    df["best_path"] = t.score(conf, combine="max")
    df["score_no_dedup"] = t.score(conf, dedup=False)
    df["score_no_cap"] = t.score(conf, cap=False)
    df["groups"], df["paths"], df["sources_n"] = t.n_groups(), t.n_paths(), t.n_sources()
    return df


def topset(x: np.ndarray, k: int) -> np.ndarray:
    """Indices of the top-k scores, with every claim tied with the k-th score included."""
    thr = np.partition(x, len(x) - k)[len(x) - k]
    return np.flatnonzero(x >= thr - 1e-12)


def top(df: pd.DataFrame, n: int = 20) -> list[dict]:
    t = df.sort_values(["score", "a_key", "b_key"], ascending=[False, True, True]).head(n)
    return [{"claim": f"{r.a_name} | {r.b_name}", "score": round(r.score, 4), "best_path": round(r.best_path, 4),
             "groups": int(r.groups)} | ({"shapes": r.shapes} if "shapes" in df else {"sources": r.sources})
            for r in t.itertuples()]


def main() -> None:
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
    cfg, scfg = P.load_config(), load_scoring()
    log.info("scoring config %s: per-source cap %s; assertion types %s", scfg["version"], scfg["per_source_cap"],
             scfg["assertion_types"])
    with driver() as d, d.session() as s:
        edges, tables, pairs = build(s, cfg, scfg)
        conf = edges.confidence.to_numpy(float)
        if np.isnan(conf).any():
            raise SystemExit("edges without confidence: run confidence.py")
        out, rep = [], {"paths_config": cfg["version"], "scoring_config": scfg, "confidence_params": None,
                        "families": {}}
        rep["graph_configuration"] = {"name": configuration(), "excluded_sources": excluded_sources()}
        rep["confidence_params"] = {r["s"]: r["v"] for r in s.run(
            f"MATCH ()-[e]->() WHERE {claim_edge('e')} AND e.confidence_params IS NOT NULL "
            "RETURN e.source AS s, collect(DISTINCT e.confidence_params) AS v ORDER BY s")}

        # check 1: graph-wide scores equal the single-claim scorer on named pairs (and a seeded sample)
        inter = scored(tables["interaction"], conf)
        rng = np.random.default_rng(20261228)
        names = [("warfarin", "fluconazole"), ("warfarin", "rifapentine"), ("warfarin", "amiodarone")]
        refs = [(P.resolve(s, "Drug", a), P.resolve(s, "Drug", b)) for a, b in names]
        sample = inter.iloc[rng.choice(len(inter), 25, replace=False)]
        refs += [(P.NodeRef("Drug", r.a_key), P.NodeRef("Drug", r.b_key)) for r in sample.itertuples()]
        idx = inter.set_index(["a_key", "b_key"])
        examples = []
        for a, b in refs:
            cs = score_interaction(s, a, b, cfg, scfg)
            k = tuple(sorted([a.key, b.key]))
            row = idx.loc[k]
            assert abs(cs.score - row.score) < 1e-12 and abs(cs.best_path - row.best_path) < 1e-12, (a, b)
            assert len(cs.groups) == row.groups and cs.paths == row.paths, (a, b)
            assert cs.best_path - 1e-15 <= cs.score <= 1.0
            if len(examples) < len(names):
                examples.append({"pair": [row.a_name, row.b_name]} | cs.to_dict())
                log.info("%s - %s: score %.4f from %d groups (%d paths): %s; per source %s", row.a_name, row.b_name,
                         cs.score, len(cs.groups), cs.paths, [(round(g.path_confidence, 4), g.representative, g.members)
                                                              for g in cs.groups], cs.per_source)
        log.info("check: single-claim scorer equals graph-wide table on %d pairs", len(refs))
        rep["examples"] = examples

        # check 1b: the same for the direct families (seeded sample, plus every claim with collapsed edges)
        for fam, (types, label, _, _) in DIRECT.items():
            t = tables[fam]
            df = scored(t, conf)
            pick = set(rng.choice(len(df), 25, replace=False).tolist()) | set(np.flatnonzero(t.n_paths() > t.n_groups()))
            for i in sorted(pick):
                r = df.iloc[i]
                ps = P.enumerate_paths(s, P.NodeRef("Drug", r.a_key), P.NodeRef(label, r.b_key), max_edges=1,
                                       rel_types=types)
                cs = score_paths(ps.paths, cfg, scfg)
                assert ps.complete and abs(cs.score - r.score) < 1e-12 and len(cs.groups) == r.groups, (fam, r.a_name,
                                                                                                         r.b_name)
            log.info("check: single-claim scorer equals graph-wide table on %d %s claims", len(pick), fam)

    # check 2: noisy-OR bounds; a single group scores its path confidence; no-dedup never scores lower
    for name, df in [("interaction", inter)] + [(f, scored(tables[f], conf)) for f in DIRECT]:
        assert ((df.score >= df.best_path - 1e-12) & (df.score <= 1)).all()
        if not (df.score < 1).all():   # decision 2026-12-31: no claim may be certain
            raise SystemExit(f"{name}: {int((df.score >= 1).sum())} claims score 1.0 (no claim may be certain)")
        one = df.groups == 1
        assert np.allclose(df.score[one], df.best_path[one], atol=1e-12)
        assert (df.score_no_dedup >= df.score - 1e-12).all()
        assert (df.score_no_cap >= df.score - 1e-12).all()
        pos = df[df.score > 0]
        multi = pos[pos.groups > 1]
        inflated = (df.score_no_dedup > df.score + 1e-12)
        capped = (df.score_no_cap > df.score + 1e-12)
        fam = {"claims": len(df), "claims_score_gt_0": len(pos), "multi_group_claims": len(multi),
               "noisy_or_above_best_path": int((pos.score > pos.best_path + 1e-12).sum()),
               "score_quantiles": {q: round(float(pos.score.quantile(q)), 4) for q in [.1, .5, .9, .99]},
               "max_score": round(float(df.score.max()), 4),
               "max_score_exact": float(df.score.max()),
               "claims_tied_at_max_score": int((df.score == df.score.max()).sum()),
               "claims_inflated_without_dedup": int(inflated.sum()),
               "max_inflation_without_dedup": round(float((df.score_no_dedup - df.score).max()), 4),
               "claims_lowered_by_source_cap": int(capped.sum()),
               "max_lowering_by_source_cap": round(float((df.score_no_cap - df.score).max()), 4),
               "top20": top(df)}
        if "sources" in df:
            fam["claims_by_sources"] = pos.sources.value_counts().to_dict()
        else:
            fam["claims_by_shapes"] = pos.shapes.value_counts().to_dict()
        rep["families"][name] = fam
        log.info("%s: %d claims, %d with score > 0, %d with more than one evidence group (noisy-OR above the best "
                 "path for %d); score p10 %.3f, median %.3f, p90 %.3f, max %.3f; without de-duplication %d claims "
                 "would score higher (max +%.4f)", name, len(df), len(pos), len(multi), fam["noisy_or_above_best_path"],
                 *[pos.score.quantile(q) for q in [.1, .5, .9]], df.score.max(), inflated.sum(),
                 fam["max_inflation_without_dedup"])
        log.info("%s: largest score %r, held by %d claims", name, fam["max_score_exact"],
                 fam["claims_tied_at_max_score"])
        if capped.any():
            k = {}
            for n in (20, 100, 1000):
                a, b = topset(df.score.to_numpy(), n), topset(df.score_no_cap.to_numpy(), n)
                k[n] = {"jaccard_with_vs_without_cap": round(len(np.intersect1d(a, b)) / len(np.union1d(a, b)), 4),
                        "set_size_with_cap": len(a), "set_size_without_cap": len(b)}
            kind = "shapes" if "shapes" in df else "sources"     # interaction claims have shapes, direct ones sources
            a100 = df.iloc[topset(df.score.to_numpy(), 100)]
            b100 = df.iloc[topset(df.score_no_cap.to_numpy(), 100)]
            fam["source_cap_top_k"] = k
            fam["top100_composition"] = {
                "with_cap": {"claims": len(a100), "groups": a100.groups.value_counts().sort_index().to_dict(),
                             kind: a100[kind].value_counts().to_dict(),
                             "min_score": round(float(a100.score.min()), 4)},
                "without_cap": {"claims": len(b100), "groups": b100.groups.value_counts().sort_index().to_dict(),
                                kind: b100[kind].value_counts().to_dict(),
                                "min_score": round(float(b100.score_no_cap.min()), 4)}}
            log.info("%s: per-source cap lowers %d claims (max -%.4f); top-k with vs without the cap: %s", name,
                     capped.sum(), fam["max_lowering_by_source_cap"], k)
            log.info("    top 100 with cap: %s", fam["top100_composition"]["with_cap"])
            log.info("    top 100 without cap: %s", fam["top100_composition"]["without_cap"])
        for t in fam["top20"]:
            log.info("    %.4f  best path %.4f  groups %d  %s  %s", t["score"], t["best_path"], t["groups"], t["claim"],
                     t.get("shapes", t.get("sources")))
        out.append(df)
    pd.concat(out, ignore_index=True).to_parquet(tagged(KG / "claim_scores.parquet"), index=False)
    tagged(KG / "scoring.json").write_text(json.dumps(rep, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s and %s", tagged(KG / "claim_scores.parquet"), tagged(KG / "scoring.json"))


if __name__ == "__main__":
    main()
