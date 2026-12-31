"""Phase 5 step 5.8b: sensitivity of the fused ranking to the provisional parameters (Novelty 3).

The alpha parameters (a_min, a_max, b0, b_intent, b_h, b_E) and the near-match threshold are set by
reasoning, not fitted (phase-5.md). As in Phase 4, they are varied over plausible ranges (config
sensitivity.ranges), one at a time and jointly, and the effect on the fused ranking of the development
questions is measured against the configured setting. Without ground truth this measures stability, not
quality; Phase 6 repeats it with retrieval metrics.

Hard constraints. Every setting goes through hybrid.check_constraints, the same function that guards the
configuration. A setting that breaks a constraint (b_h > 0, b_E > 0, the intent prior ordering,
0 <= a_min < a_max <= 1) is REJECTED, counted by the constraint it breaks, and never scored.

Mechanics. Candidates (claims and their S_graph, S_vector, family, p(family|q)) depend only on the
near-match threshold; alpha depends on the other parameters. Candidates are retrieved once per threshold on
a 0.05 grid over the range (the threshold of a joint setting is drawn from that grid) and cached; each
setting is then fused offline: alpha(q) -> S = alpha S_graph + (1 - alpha) S_vector -> rank by p(f|q) S.
Near-match claims are excluded from E, so E does not depend on the threshold.

Per question, a setting's ranking is compared with the configured one by top-1 agreement, top-5 and
top-10 overlap (|A & B| / k, over the first k of each), and Spearman correlation over the claims both
rank. Reported: the mean over questions, per setting; then the median and 5th percentile over settings.
The fixed 0.5 weight is reported in the same terms, as a reference point.

Output: data/processed/retrieval/sensitivity.json.  CLI: python -m src.retrieval.sensitivity
"""
from __future__ import annotations

import argparse
import copy
import json
import time

import numpy as np
import yaml
from scipy.stats import spearmanr

from src.ingest.common import get_logger, start_logging
from src.kg.common import configuration, tagged
from src.retrieval.common import RETRIEVAL, load_config
from src.retrieval.hybrid import Hybrid, alpha, flat_params, holds
from src.retrieval.link import DEV_QUERIES

log = get_logger("retrieval_sensitivity")
OUT = RETRIEVAL / "sensitivity.json"
CACHE = RETRIEVAL / "sensitivity_candidates.json"
GRID_STEP = 0.05
N_OAT = 9


def candidates(cfg: dict, thresholds: list[float]) -> dict:
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    h = Hybrid(cfg)
    out = {}
    try:
        for t in thresholds:
            h.cfg["graph"]["near_match"]["threshold"] = t
            qs = []
            for q in dev["queries"]:
                r = h.run(q["text"])
                qs.append({"id": q["id"], "probs": r.intent, "h_hat": r.h_hat, "E": r.E,
                           "claims": [{"id": f"{c.family}|{','.join(c.subject['keys'])}|{','.join(c.object['keys'])}",
                                       "p": c.intent_p, "sg": c.s_graph, "sv": c.s_vector} for c in r.claims]})
            out[f"{t:.2f}"] = qs
            log.info("candidates at near-match threshold %.2f: %d claims over %d questions", t,
                     sum(len(q["claims"]) for q in qs), len(qs))
    finally:
        h.close()
    return out


def ranking(q: dict, a: dict | None, fixed: float | None = None) -> list[str]:
    al = fixed if fixed is not None else alpha(q["probs"], q["h_hat"], q["E"], a)[0]
    sc = [(c["p"] * (al * c["sg"] + (1 - al) * c["sv"]), c["id"]) for c in q["claims"]]
    return [i for _, i in sorted(sc, key=lambda x: (-x[0], x[1]))]


def compare(base: list[str], other: list[str]) -> dict:
    r = {"top1": float(bool(base) and bool(other) and base[0] == other[0]) if (base or other) else 1.0}
    for k in (5, 10):
        kk = min(k, max(len(base), len(other)))
        r[f"top{k}"] = len(set(base[:k]) & set(other[:k])) / kk if kk else 1.0
    common = [x for x in base if x in set(other)]
    if len(common) >= 3:
        pos = {x: i for i, x in enumerate(other)}
        rho = spearmanr(range(len(common)), [pos[x] for x in common]).statistic
        r["spearman"] = 1.0 if np.isnan(rho) else float(rho)
    else:
        r["spearman"] = np.nan
    return r


def score_setting(cands: dict, base_rank: dict, a: dict, t: str, fixed: float | None = None) -> dict:
    per = [compare(base_rank[q["id"]], ranking(q, a, fixed)) for q in cands[t]]
    alphas = [fixed if fixed is not None else alpha(q["probs"], q["h_hat"], q["E"], a)[0] for q in cands[t]]
    return {m: float(np.nanmean([p[m] for p in per])) for m in ("top1", "top5", "top10", "spearman")} | {
        "min_top5": float(min(p["top5"] for p in per)), "alpha_mean": float(np.mean(alphas))}


def set_param(a: dict, name: str, v: float) -> None:
    if name.startswith("b_intent."):
        a["b_intent"][name.split(".", 1)[1]] = v
    else:
        a[name] = v


def summarise(rows: list[dict]) -> dict:
    out = {}
    for m in ("top1", "top5", "top10", "spearman", "min_top5"):
        x = np.array([r[m] for r in rows])
        out[m] = {"median": round(float(np.median(x)), 4), "p05": round(float(np.quantile(x, 0.05)), 4),
                  "min": round(float(x.min()), 4)}
    return out


def run(cfg: dict) -> dict:
    t0 = time.time()
    sc = cfg["sensitivity"]
    lo, hi = sc["ranges"]["near_match_threshold"]
    grid = [round(x, 2) for x in np.arange(lo, hi + 1e-9, GRID_STEP)]
    base_t = cfg["graph"]["near_match"]["threshold"]
    if base_t not in grid:
        grid = sorted(set(grid) | {base_t})
    if tagged(CACHE).exists():
        with open(tagged(CACHE), encoding="utf-8") as f:
            cached = json.load(f)
        ok = cached.get("config_version") == cfg["version"] and cached.get("grid") == grid and \
            cached.get("links") == cfg["vector"]["links"]
    else:
        ok = False
    if ok:
        cands = cached["candidates"]
    else:
        cands = candidates(copy.deepcopy(cfg), grid)
        with open(tagged(CACHE), "w", encoding="utf-8") as f:
            json.dump({"config_version": cfg["version"], "grid": grid, "links": cfg["vector"]["links"],
                       "candidates": cands}, f)
    a0 = cfg["alpha"]
    tb = f"{base_t:.2f}"
    base_rank = {q["id"]: ranking(q, a0) for q in cands[tb]}

    # one at a time
    oat, rejected_oat = {}, {}
    for name, (l, u) in sc["ranges"].items():
        rows = []
        for v in np.linspace(l, u, N_OAT):
            v = round(float(v), 4)
            if name == "near_match_threshold":
                t = f"{min(grid, key=lambda g: abs(g - v)):.2f}"
                rows.append({"value": float(t), **score_setting(cands, base_rank, a0, t)})
                continue
            a = copy.deepcopy(a0)
            set_param(a, name, v)
            bad = [c for c in a["constraints"] if not holds(c, flat_params(a))]
            if bad:
                rejected_oat.setdefault(name, []).append({"value": v, "violates": bad})
                continue
            rows.append({"value": v, **score_setting(cands, base_rank, a, tb)})
        oat[name] = rows
        worst = min(rows, key=lambda r: r["top5"]) if rows else None
        log.info("one at a time %-28s %d scored, %d rejected; worst top-5 overlap %.3f at %s", name, len(rows),
                 len(rejected_oat.get(name, [])), worst["top5"] if worst else float("nan"),
                 worst["value"] if worst else None)

    # joint
    rng = np.random.default_rng(sc["seed"])
    joint, rejected = [], {}
    for _ in range(sc["n_joint"]):
        a = copy.deepcopy(a0)
        draw = {}
        for name, (l, u) in sc["ranges"].items():
            if name == "near_match_threshold":
                draw[name] = float(rng.choice(grid))
            else:
                draw[name] = round(float(rng.uniform(l, u)), 4)
                set_param(a, name, draw[name])
        bad = [c for c in a["constraints"] if not holds(c, flat_params(a))]
        if bad:
            for c in bad:
                rejected[c] = rejected.get(c, 0) + 1
            continue
        joint.append({"draw": draw, **score_setting(cands, base_rank, a, f"{draw['near_match_threshold']:.2f}")})
    n_rej = sc["n_joint"] - len(joint)
    js = summarise(joint) if joint else {}
    log.info("joint: %d drawn, %d admissible, %d rejected (by constraint %s)", sc["n_joint"], len(joint), n_rej,
             rejected)
    log.info("joint, over admissible settings (median / 5th percentile / min of the per-setting mean): %s", js)
    fixed = score_setting(cands, base_rank, a0, tb, fixed=a0["fixed_baseline"])
    log.info("fixed weight %.1f against the configured alpha(q): %s", a0["fixed_baseline"], fixed)
    # parameter whose value best explains the joint top-5 overlap (rank correlation over settings)
    infl = {}
    for name in sc["ranges"]:
        x = [r["draw"][name] for r in joint]
        y = [r["top5"] for r in joint]
        rho = spearmanr(x, y).statistic if len(set(x)) > 1 else np.nan
        infl[name] = None if np.isnan(rho) else round(float(rho), 3)
    log.info("joint: Spearman between each parameter and the top-5 overlap: %s", infl)
    out = {"config_version": cfg["version"], "links": cfg["vector"]["links"], "threshold_grid": grid,
           "questions": len(cands[tb]), "n_joint": sc["n_joint"], "admissible": len(joint), "rejected": n_rej,
           "rejected_by_constraint": rejected, "joint_summary": js, "fixed_weight_vs_adaptive": fixed,
           "parameter_vs_top5_spearman": infl, "one_at_a_time": oat, "one_at_a_time_rejected": rejected_oat,
           "joint": joint, "seconds": round(time.time() - t0, 1)}
    with open(tagged(OUT), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)
    return out


def main() -> None:
    argparse.ArgumentParser().parse_args()
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
    run(load_config())


if __name__ == "__main__":
    main()
