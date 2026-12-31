"""Phase 5 step 5.6b: query-adaptive weight alpha(q) and fusion of the two channels (Novelty 3).

  alpha(q) = a_min + (a_max - a_min) * sigmoid(z),
  z        = b0 + sum_i p(i|q) b_intent[i] + b_h (h_hat - 1) + b_E E
  S(d|q)   = alpha(q) S_graph(d) + (1 - alpha(q)) S_vector(d)

p(i|q) and h_hat come from the question alone (step 5.4). E is the graph evidence strength (step 5.5:
intent-weighted best exact-claim score; near-match claims excluded). h_g is never an input (phase-5.md).
A question with no estimable hop count (no entity) uses h_hat = 1. The fixed-weight baseline replaces
alpha(q) by alpha.fixed_baseline for every question.

Hard constraints (config alpha.constraints): b_h > 0, b_E > 0, and the ordering of the intent priors.
check_constraints() refuses a configuration that breaks any of them (ValueError); the Phase 5 sensitivity
analysis uses the same function to reject parameter settings. Constraint strings are evaluated by a small
expression walker over names and numbers only (no eval).

Candidates are the graph channel's claims (exact and near-match) and the vector channel's text-only claims.
A text-proposed pair that the graph holds is looked up (GraphRetriever.claim_for) and labelled
graph_and_text with its real S_graph. Status per claim: graph_and_text, graph_only, text_only. Claims are
ranked by p(family|q) * S(d|q).

CLI:  python -m src.retrieval.hybrid "Does fluconazole increase warfarin levels?"
      python -m src.retrieval.hybrid --check   (dev questions; invariants; logs/retrieval_hybrid.log,
                                                data/processed/retrieval/hybrid_check_<links>.json)
"""
from __future__ import annotations

import argparse
import ast
import copy
import json
import math
import operator
import time
from dataclasses import asdict, dataclass, field

import yaml

from src.ingest.common import get_logger, start_logging
from src.kg.common import configuration, tagged
from src.retrieval.common import RETRIEVAL, load_config
from src.retrieval.graph_retriever import EntityRef, GraphRetriever
from src.retrieval.intent import estimate
from src.retrieval.link import DEV_QUERIES, Linker
from src.retrieval.vector_retriever import VectorRetriever

log = get_logger("retrieval_hybrid")
_OPS = {ast.Gt: operator.gt, ast.GtE: operator.ge, ast.Lt: operator.lt, ast.LtE: operator.le}


# ---------------------------------------------------------------- alpha -------------------------------------------

def flat_params(a: dict) -> dict[str, float]:
    out = {k: float(v) for k, v in a.items() if isinstance(v, (int, float)) and not isinstance(v, bool)}
    out.update({f"b_intent.{k}": float(v) for k, v in a["b_intent"].items()})
    return out


def _value(node, env):
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_value(node.operand, env)
    if isinstance(node, ast.Name):
        return env[node.id]
    if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name):
        return env[f"{node.value.id}.{node.attr}"]
    raise ValueError(f"unsupported expression in constraint: {ast.dump(node)}")


def holds(expr: str, env: dict[str, float]) -> bool:
    """Evaluate a chained comparison such as '0 <= a_min < a_max <= 1' over names and numbers."""
    tree = ast.parse(expr, mode="eval").body
    if not isinstance(tree, ast.Compare):
        raise ValueError(f"constraint is not a comparison: {expr}")
    left = _value(tree.left, env)
    for op, right in zip(tree.ops, tree.comparators):
        r = _value(right, env)
        if type(op) not in _OPS or not _OPS[type(op)](left, r):
            return False
        left = r
    return True


def violations(a: dict) -> list[str]:
    env = flat_params(a)
    return [c for c in a["constraints"] if not holds(c, env)]


def check_constraints(a: dict) -> None:
    bad = violations(a)
    if bad:
        raise ValueError(f"alpha configuration breaks hard constraints: {bad}")


def alpha(probs: dict[str, float], h_hat: int | None, E: float, a: dict) -> tuple[float, dict]:
    h = 1 if h_hat is None else h_hat
    terms = {"b0": a["b0"], "intent": sum(p * a["b_intent"][i] for i, p in probs.items()),
             "hops": a["b_h"] * (h - 1), "evidence": a["b_E"] * E}
    z = sum(terms.values())
    val = a["a_min"] + (a["a_max"] - a["a_min"]) / (1 + math.exp(-z))
    return val, {"z": z, **terms, "h_hat_used": h, "E": E}


# ---------------------------------------------------------------- fusion ------------------------------------------

@dataclass
class FusedClaim:
    family: str
    subject: dict
    object: dict
    status: str                   # graph_and_text | graph_only | text_only
    match: str                    # exact | near_match | text
    similarity: float | None      # near_match only
    intent_p: float
    s_graph: float
    s_vector: float
    s_fused: float
    rank_score: float             # p(family|q) * S(d|q)
    h_g: int | None
    support: list[dict] = field(default_factory=list)
    graph: dict | None = None     # the graph claim (groups, paths, provenance), if any


@dataclass
class HybridResult:
    query: str
    alpha: float
    alpha_terms: dict
    fixed_baseline: bool
    intent: dict
    h_hat: int | None
    E: float
    claims: list[FusedClaim]
    context: list[dict]
    status: list[str]
    links: list[dict]
    seconds: float
    config_version: str
    analysis: dict = field(default_factory=dict)   # E_max, E_by_family, h_g_top, linking leftovers, pool

    def to_dict(self) -> dict:
        return asdict(self)


class Hybrid:
    def __init__(self, cfg: dict | None = None):
        self.cfg = cfg or load_config()
        check_constraints(self.cfg["alpha"])
        self.linker = Linker(self.cfg)
        self.graph = GraphRetriever(self.cfg, self.linker)
        self.vector = VectorRetriever(self.cfg)

    def close(self):
        self.graph.close()

    def run(self, query: str, fixed: bool = False, a: dict | None = None) -> HybridResult:
        t0 = time.time()
        a = a or self.cfg["alpha"]
        check_constraints(a)
        lq = self.linker.link(query)
        est = estimate(query, lq, self.cfg)
        gr = self.graph.retrieve(lq, est)
        vr = self.vector.retrieve(query, gr, gr.side_refs, gr.obj_refs, gr.families)
        al, terms = (a["fixed_baseline"], {"fixed_baseline": a["fixed_baseline"]}) if fixed else \
            alpha({f: p for f, p in est.probs.items()}, est.hops, gr.E, a)
        pf = {f: est.probs[f] for f in gr.families}
        names = self.graph._names([EntityRef(None, t.subject_label, t.subject_keys, []) for t in vr.text_claims] +
                                  [EntityRef(None, t.object_label, [t.object_key], []) for t in vr.text_claims])
        out = []
        for c in gr.claims:
            sv, sup = vr.claim_support[(c.family, tuple(c.subject.keys), tuple(c.object.keys))]
            out.append(self._fused(c.family, asdict(c.subject), asdict(c.object), c.match, c.similarity, pf, al,
                                   c.score, sv, sup, c.h_g, c))
        for t in vr.text_claims:
            subj = EntityRef(None, t.subject_label, t.subject_keys,
                             [names.get((t.subject_label, k), k) for k in t.subject_keys])
            obj = EntityRef(None, t.object_label, [t.object_key], [names.get((t.object_label, t.object_key), t.object_key)])
            g = self.graph.claim_for(t.family, subj, obj)
            if g is not None and g.score > 0:
                out.append(self._fused(t.family, asdict(g.subject), asdict(g.object), "exact", None, pf, al, g.score,
                                       t.s_vector, t.support, g.h_g, g))
            else:
                out.append(self._fused(t.family, asdict(subj), asdict(obj), "text", None, pf, al, 0.0, t.s_vector,
                                       t.support, None, None))
        out.sort(key=lambda c: (-c.rank_score, -c.s_fused, c.family, str(c.subject["keys"]), str(c.object["keys"])))
        ctx = [{**asdict(s), **self._passage(s.pidx)} for s in vr.context]
        return HybridResult(query, al, terms, fixed, est.probs, est.hops, gr.E, out, ctx,
                            gr.status + vr.status + [f"drugs_without_label:{d}" for d in lq.drugs_without_label],
                            [asdict(l) for l in lq.links], round(time.time() - t0, 2), self.cfg["version"],
                            {"E_max": gr.E_max, "E_by_family": gr.E_by_family, "h_g_top": gr.h_g_top,
                             "families": gr.families, "case_relaxed": lq.case_relaxed, "suppressed": lq.suppressed,
                             "unlinked_phrases": lq.unlinked_phrases,
                             "dropped_nonhuman_targets": lq.dropped_nonhuman_targets,
                             "drugs_not_in_graph": lq.drugs_not_in_graph,
                             "drugs_without_label": lq.drugs_without_label,
                             "vector_pool": vr.pool, "vector_pool_size": vr.pool_size, "links": self.vector.links_kind})

    def _passage(self, pidx: int) -> dict:
        p = self.vector.passages.iloc[pidx]
        return {k: (p[k].item() if hasattr(p[k], "item") else p[k]) for k in
                ["set_id", "spl_id", "version", "effective_time", "section", "subsection_title", "char_start",
                 "char_end", "title", "text", "is_highlights", "in_table", "is_combination"]}

    def _fused(self, family, subj, obj, match, sim, pf, al, sg, sv, sup, h_g, gclaim) -> FusedClaim:
        sf = al * sg + (1 - al) * sv
        status = "text_only" if gclaim is None or sg == 0 else ("graph_and_text" if sv > 0 else "graph_only")
        if sg == 0:
            match = "text"          # a graph pair with no evidence: the claim rests on the text alone
        return FusedClaim(family, subj, obj, status, match, sim, pf[family], sg, sv, sf, pf[family] * sf, h_g,
                          [{**asdict(s), **self._passage(s.pidx)} for s in sup],
                          asdict(gclaim) if gclaim is not None else None)


# ---------------------------------------------------------------- checks ------------------------------------------

def check(h: Hybrid, cfg: dict) -> dict:
    a = cfg["alpha"]
    # hard constraints are refused, not warned about
    refused = []
    for name, change in [("b_h", -0.1), ("b_E", -0.5), ("b_intent.mechanism", 0.9)]:
        bad = copy.deepcopy(a)
        if "." in name:
            bad["b_intent"][name.split(".")[1]] = change
        else:
            bad[name] = change
        try:
            check_constraints(bad)
            refused.append((name, False))
        except ValueError:
            refused.append((name, True))
    # monotonicity of alpha in E and h_hat at the configured values
    p = {"interaction": 0.0, "adverse_reaction": 1.0, "contraindication": 0.0, "mechanism": 0.0}
    mono_E = all(alpha(p, 1, e1, a)[0] < alpha(p, 1, e2, a)[0] for e1, e2 in [(0, .3), (.3, .6), (.6, .9)])
    mono_h = all(alpha(p, h1, .5, a)[0] < alpha(p, h2, .5, a)[0] for h1, h2 in [(1, 2), (2, 3)])
    worked = {"interaction, h=1, E=0.79": round(alpha({**p, "adverse_reaction": 0, "interaction": 1}, 1, .79, a)[0], 3),
              "adverse_reaction, h=1, E=0": round(alpha(p, 1, 0.0, a)[0], 3)}
    log.info("hard constraints refused when broken: %s; alpha increasing in E: %s, in h_hat: %s; worked values %s",
             refused, mono_E, mono_h, worked)
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    res = []
    for q in dev["queries"]:
        r = h.run(q["text"])
        assert a["a_min"] <= r.alpha <= a["a_max"]
        st = {}
        for c in r.claims:
            st[c.status] = st.get(c.status, 0) + 1
            if c.status == "graph_only" and len(h.vector._pool(c.subject["label"], c.subject["keys"])):
                st["graph_only_subject_has_passages"] = st.get("graph_only_subject_has_passages", 0) + 1
        res.append({"id": q["id"], "text": q["text"], "alpha": round(r.alpha, 3), "E": round(r.E, 3), "h_hat": r.h_hat,
                    "n_claims": len(r.claims), "status_counts": st, "status": r.status, "seconds": r.seconds,
                    "claims": [{"family": c.family, "subject": c.subject["keys"], "object": c.object["keys"],
                                "subject_label": c.subject["label"], "object_label": c.object["label"],
                                "status": c.status, "match": c.match, "s_graph": round(c.s_graph, 4),
                                "s_vector": round(c.s_vector, 4), "support": [x["pidx"] for x in c.support]}
                               for c in r.claims],
                    "top": [(c.family, c.status, c.match, c.subject["names"][:1] or c.subject["keys"][:1],
                             c.object["names"][:1] or c.object["keys"][:1], round(c.s_graph, 3), round(c.s_vector, 3),
                             round(c.s_fused, 3)) for c in r.claims[:5]]})
        log.info("%-4s %-58s alpha=%.3f E=%.3f h=%s claims=%d %s %.1fs", q["id"], q["text"][:58], r.alpha, r.E,
                 r.h_hat, len(r.claims), st, r.seconds)
        for c in r.claims[:3]:
            log.info("        %-16s %-14s %-10s %s -> %s  Sg=%.3f Sv=%.3f S=%.3f", c.family, c.status, c.match,
                     (c.subject["names"] or c.subject["keys"])[:1], (c.object["names"] or c.object["keys"])[:1],
                     c.s_graph, c.s_vector, c.s_fused)
        if r.status:
            log.info("        status %s", r.status)
    tot = {}
    for x in res:
        for k, v in x["status_counts"].items():
            tot[k] = tot.get(k, 0) + v
    summary = {"config_version": cfg["version"], "links": cfg["vector"]["links"], "constraints_refused": refused, "alpha_increasing_in_E": mono_E,
               "alpha_increasing_in_h_hat": mono_h, "worked_values": worked, "queries": len(res),
               "claims_by_status": tot, "alpha_range": [min(x["alpha"] for x in res), max(x["alpha"] for x in res)],
               "results": res}
    with open(tagged(RETRIEVAL / f"hybrid_check_{cfg['vector']['links']}.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    log.info("claims by status over the development questions: %s; alpha range %s", tot, summary["alpha_range"])
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("query", nargs="?")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--fixed", action="store_true", help="fixed-weight baseline instead of alpha(q)")
    ap.add_argument("--links", choices=["phase2", "relinked"], help="override config vector.links")
    a = ap.parse_args()
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
    cfg = load_config()
    if a.links:
        cfg["vector"]["links"] = a.links
    h = Hybrid(cfg)
    try:
        if a.check:
            check(h, cfg)
        if a.query:
            print(json.dumps(h.run(a.query, fixed=a.fixed).to_dict(), indent=2, default=str))
    finally:
        h.close()


if __name__ == "__main__":
    main()
