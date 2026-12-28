"""Phase 4, step 4.8: claim scoring by uncertainty propagation (Novelty 2).

  path confidence  C(p) = product of c(e) over the edges of p           (c(e) from confidence.py)
  claim score      S    = 1 - product over evidence groups g of (1 - C(rep_g))   (noisy-OR)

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
takes the best single path instead of noisy-OR.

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

from src.ingest.common import get_logger, start_logging
from src.kg import paths as P
from src.kg.common import KG, driver

log = get_logger("kg_scoring")
DIRECT = {  # family: (relationship types, end label, end key, end name)
    "adverse_reaction": (["CAUSES", "REPORTED_WITH"], "Reaction", "pt_key", "pt_name"),
    "contraindication": (["CONTRAINDICATED_IN"], "Condition", "condition_id", "name"),
}


def path_confidence(path: P.Path) -> float:
    return math.prod(e.components["confidence"] for e in path.edges)


def noisy_or(values) -> float:
    return 1.0 - math.prod(1.0 - v for v in values)


@dataclass
class GroupScore:
    path_confidence: float
    representative: str                 # path signature
    edge_ids: list[str]
    evidence_key: list[str]
    members: int


@dataclass
class ClaimScore:
    score: float
    best_path: float
    groups: list[GroupScore]            # sorted by path confidence, highest first
    paths: int

    def to_dict(self) -> dict:
        return {"score": self.score, "best_path": self.best_path, "paths": self.paths,
                "groups": [g.__dict__ for g in self.groups]}


def score_paths(paths: list[P.Path], cfg: dict) -> ClaimScore:
    """Noisy-OR over the de-duplicated evidence groups of one claim's paths."""
    groups = []
    for g in P.dedup(paths, cfg):
        r = g.representative
        groups.append(GroupScore(path_confidence(r), r.signature, [e.core["edge_id"] for e in r.edges], g.key,
                                 len(g.members)))
    groups.sort(key=lambda g: (-g.path_confidence, g.edge_ids))
    pcs = [g.path_confidence for g in groups]
    return ClaimScore(noisy_or(pcs), max(pcs, default=0.0), groups, len(paths))


def score_interaction(session, a: P.NodeRef, b: P.NodeRef, cfg: dict) -> ClaimScore:
    ps = P.interaction_paths(session, a, b, cfg)
    if not ps.complete:
        raise RuntimeError(f"incomplete path enumeration for {a} - {b}: {ps.queries}")
    return score_paths(ps.paths, cfg)


# ---------------------------------------------------------------- graph-wide claim tables ------------------------

class ClaimTable:
    """All claims of one family as index arrays over an edge universe.

    claims       DataFrame, one row per claim (family, a_key, a_name, b_key, b_name)
    group_claim  claim index of every evidence group (sorted)
    gpos_edge    edge index of every edge position of every group's representative, grouped by group
    gpos_start   start offset of each group in gpos_edge
    path_claim, ppos_edge, ppos_start: the same over every path (no de-duplication)
    """

    def __init__(self, claims: pd.DataFrame, groups: list[tuple[int, list[int]]], allpaths: list[tuple[int, list[int]]]):
        self.claims = claims.reset_index(drop=True)
        self.group_claim, self.gpos_edge, self.gpos_start = self._pack(groups)
        self.path_claim, self.ppos_edge, self.ppos_start = self._pack(allpaths)
        self.claim_start_g = np.searchsorted(self.group_claim, np.arange(len(self.claims)))
        self.claim_start_p = np.searchsorted(self.path_claim, np.arange(len(self.claims)))
        if len(np.unique(self.group_claim)) != len(self.claims):
            raise ValueError("a claim without evidence groups")

    @staticmethod
    def _pack(items):
        items = sorted(items, key=lambda x: x[0])
        claim = np.array([c for c, _ in items], dtype=np.int64)
        lens = np.array([len(e) for _, e in items], dtype=np.int64)
        start = np.concatenate([[0], np.cumsum(lens)[:-1]])
        edge = np.array([i for _, e in items for i in e], dtype=np.int64)
        return claim, edge, start

    def score(self, conf: np.ndarray, dedup: bool = True, combine: str = "noisy_or") -> np.ndarray:
        """Claim scores for edge confidences `conf` (indexed like the edge universe)."""
        if dedup:
            claim, edge, start, cstart = self.group_claim, self.gpos_edge, self.gpos_start, self.claim_start_g
        else:
            claim, edge, start, cstart = self.path_claim, self.ppos_edge, self.ppos_start, self.claim_start_p
        pc = np.multiply.reduceat(conf[edge], start)          # path confidence = product along the chain
        if combine == "noisy_or":
            return 1.0 - np.multiply.reduceat(1.0 - pc, cstart)
        if combine == "max":
            return np.maximum.reduceat(pc, cstart)
        raise ValueError(combine)

    def n_groups(self) -> np.ndarray:
        return np.diff(np.append(self.claim_start_g, len(self.group_claim)))

    def n_paths(self) -> np.ndarray:
        return np.diff(np.append(self.claim_start_p, len(self.path_claim)))


EDGES_Q = """
MATCH ()-[e:{t}]->()
RETURN e.edge_id AS edge_id, type(e) AS type, e.source AS source, e.confidence AS confidence
"""
DIRECT_Q = """
MATCH (d:Drug)-[e:{types}]->(r:{label})
RETURN d.rxcui AS a_key, d.name AS a_name, toString(r.{key}) AS b_key, r.{name} AS b_name, e.edge_id AS edge_id,
       e.source AS source
"""


def edge_universe(session, types: list[str]) -> pd.DataFrame:
    df = pd.concat([pd.DataFrame(session.run(EDGES_Q.format(t=t)).data()) for t in types], ignore_index=True)
    if df.edge_id.duplicated().any():
        raise ValueError("duplicate edge_id across types")
    return df


def interaction_table(session, cfg: dict, eidx: dict[str, int]) -> tuple[ClaimTable, dict]:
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
        for g in P.dedup(ps, cfg):
            groups.append((i, [eidx[e.core["edge_id"]] for e in g.representative.edges]))
        for p in ps:
            allp.append((i, [eidx[e.core["edge_id"]] for e in p.edges]))
        kinds.append(",".join(sorted({p.shape for p in ps})))
    c = pd.DataFrame(claims)
    c["shapes"] = kinds
    return ClaimTable(c, groups, allp), pairs


def direct_table(session, family: str, cfg: dict, eidx: dict[str, int]) -> ClaimTable:
    """Claims supported by single edges between the two nodes. Evidence groups follow
    config/paths.yaml evidence_identity: by default every edge is its own group; "@endpoints" puts one
    source's edges between the same two nodes into one group (representative: lowest edge_id, the
    paths.dedup order for 1-edge paths)."""
    types, label, key, name = DIRECT[family]
    ev = cfg["evidence_identity"]
    q = DIRECT_Q.format(types="|".join(types), label=label, key=key, name=name)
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
    reps = df.drop_duplicates(["claim", "ident"])           # sorted by edge_id within each claim
    groups = list(zip(reps.claim.tolist(), [[eidx[e]] for e in reps.edge_id]))
    allp = list(zip(df.claim.tolist(), [[eidx[e]] for e in df.edge_id]))
    t = ClaimTable(claims.drop(columns="claim"), groups, allp)
    t.claims["sources"] = df.groupby("claim").source.agg(lambda s: ",".join(sorted(set(s)))).sort_index().to_numpy()
    return t


def build(session, cfg: dict) -> tuple[pd.DataFrame, dict[str, ClaimTable], dict]:
    """Edge universe and the claim tables of both families."""
    edges = edge_universe(session, ["INTERACTS_WITH", "IN_CLASS"] + [t for ts, *_ in DIRECT.values() for t in ts])
    eidx = dict(zip(edges.edge_id, range(len(edges))))
    t0 = time.time()
    inter, pairs = interaction_table(session, cfg, eidx)
    log.info("interaction claims: %d pairs, %d paths, %d evidence groups (%.1fs)", len(inter.claims),
             len(inter.path_claim), len(inter.group_claim), time.time() - t0)
    tables = {"interaction": inter}
    for fam in DIRECT:
        t0 = time.time()
        tables[fam] = direct_table(session, fam, cfg, eidx)
        log.info("%s claims: %d node pairs, %d edges (%.1fs)", fam, len(tables[fam].claims),
                 len(tables[fam].group_claim), time.time() - t0)
    return edges, tables, pairs


def scored(t: ClaimTable, conf: np.ndarray) -> pd.DataFrame:
    df = t.claims.copy()
    df["score"] = t.score(conf)
    df["best_path"] = t.score(conf, combine="max")
    df["score_no_dedup"] = t.score(conf, dedup=False)
    df["groups"], df["paths"] = t.n_groups(), t.n_paths()
    return df


def top(df: pd.DataFrame, n: int = 20) -> list[dict]:
    t = df.sort_values(["score", "a_key", "b_key"], ascending=[False, True, True]).head(n)
    return [{"claim": f"{r.a_name} | {r.b_name}", "score": round(r.score, 4), "best_path": round(r.best_path, 4),
             "groups": int(r.groups)} | ({"shapes": r.shapes} if "shapes" in df else {"sources": r.sources})
            for r in t.itertuples()]


def main() -> None:
    start_logging(log)
    cfg = P.load_config()
    with driver() as d, d.session() as s:
        edges, tables, pairs = build(s, cfg)
        conf = edges.confidence.to_numpy(float)
        if np.isnan(conf).any():
            raise SystemExit("edges without confidence: run confidence.py")
        out, rep = [], {"paths_config": cfg["version"], "confidence_params": None, "families": {}}
        rep["confidence_params"] = s.run("MATCH ()-[e:INTERACTS_WITH]->() RETURN e.confidence_params AS v LIMIT 1"
                                         ).single()["v"]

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
            cs = score_interaction(s, a, b, cfg)
            k = tuple(sorted([a.key, b.key]))
            row = idx.loc[k]
            assert abs(cs.score - row.score) < 1e-12 and abs(cs.best_path - row.best_path) < 1e-12, (a, b)
            assert len(cs.groups) == row.groups and cs.paths == row.paths, (a, b)
            assert cs.best_path - 1e-15 <= cs.score <= 1.0
            if len(examples) < len(names):
                examples.append({"pair": [row.a_name, row.b_name]} | cs.to_dict())
                log.info("%s - %s: score %.4f from %d groups (%d paths): %s", row.a_name, row.b_name, cs.score,
                         len(cs.groups), cs.paths, [(round(g.path_confidence, 4), g.representative, g.members)
                                                    for g in cs.groups])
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
                cs = score_paths(ps.paths, cfg)
                assert ps.complete and abs(cs.score - r.score) < 1e-12 and len(cs.groups) == r.groups, (fam, r.a_name,
                                                                                                         r.b_name)
            log.info("check: single-claim scorer equals graph-wide table on %d %s claims", len(pick), fam)

    # check 2: noisy-OR bounds; a single group scores its path confidence; no-dedup never scores lower
    for name, df in [("interaction", inter)] + [(f, scored(tables[f], conf)) for f in DIRECT]:
        assert ((df.score >= df.best_path - 1e-12) & (df.score <= 1)).all()
        one = df.groups == 1
        assert np.allclose(df.score[one], df.best_path[one], atol=1e-12)
        assert (df.score_no_dedup >= df.score - 1e-12).all()
        pos = df[df.score > 0]
        multi = pos[pos.groups > 1]
        inflated = (df.score_no_dedup > df.score + 1e-12)
        fam = {"claims": len(df), "claims_score_gt_0": len(pos), "multi_group_claims": len(multi),
               "noisy_or_above_best_path": int((pos.score > pos.best_path + 1e-12).sum()),
               "score_quantiles": {q: round(float(pos.score.quantile(q)), 4) for q in [.1, .5, .9, .99]},
               "max_score": round(float(df.score.max()), 4),
               "claims_inflated_without_dedup": int(inflated.sum()),
               "max_inflation_without_dedup": round(float((df.score_no_dedup - df.score).max()), 4),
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
        for t in fam["top20"]:
            log.info("    %.4f  best path %.4f  groups %d  %s  %s", t["score"], t["best_path"], t["groups"], t["claim"],
                     t.get("shapes", t.get("sources")))
        out.append(df)
    pd.concat(out, ignore_index=True).to_parquet(KG / "claim_scores.parquet", index=False)
    (KG / "scoring.json").write_text(json.dumps(rep, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s and %s", KG / "claim_scores.parquet", KG / "scoring.json")


if __name__ == "__main__":
    main()
