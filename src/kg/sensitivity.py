"""Phase 4, step 4.9: sensitivity of claim rankings to the provisional confidence parameters (Novelty 2).

The source weights, flag penalties and absence factors in config/confidence.yaml are provisional and are
not calibrated (decision 2026-12-28). This script varies them over the ranges in config/sensitivity.yaml
and measures how the claim rankings of scoring.py and the ablation conclusions change:

  one-at-a-time  each parameter over evenly spaced points of its range, the others at baseline
  joint          all parameters drawn together, uniformly over the ranges (seeded), with every curated
                 source weight above the FAERS weight

For every setting, c(e) is recomputed in memory from the stored components (evidence_strength, recency,
flags, absence_rule) with the same rules as confidence.py (flag_factor, absence_factor), and every claim is
re-scored with scoring.ClaimTable. Compared with the baseline ranking:
  Spearman correlation over claims with a positive score, and Jaccard overlap of the top-k sets (ties
  with the k-th score included); the baseline rank range of the top-20 claims across the joint samples.
Ablations (no de-duplication, best path only, no flag penalties, no absence evidence, ROR instead of
IC025 evidence for FAERS) are re-run at every setting; their effect on the ranking (1 - Jaccard@100,
Spearman) is summarised across settings, with how often the ordering of the ablations by effect is the
baseline ordering.

These ablations are measured on rankings, without ground truth; the Phase 6 ablations on the gold QA set
can reuse this harness with retrieval metrics in place of rank agreement.

Checks: at the baseline, the recomputed c(e) equals the stored confidence for every edge, and the scores
equal scoring.py's. Outputs data/processed/kg/sensitivity.json and sensitivity_settings.parquet;
log logs/kg_sensitivity.log. Run after confidence.py and scoring.py.
"""
from __future__ import annotations

import copy
import json
import time

import numpy as np
import pandas as pd
import yaml
from scipy.stats import rankdata

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg import confidence as C
from src.kg import paths as P
from src.kg import scoring as S
from src.kg.common import KG, driver

log = get_logger("kg_sensitivity")
CONFIG = REPO_ROOT / "config" / "sensitivity.yaml"
TYPES = ["INTERACTS_WITH", "IN_CLASS", "CAUSES", "REPORTED_WITH", "CONTRAINDICATED_IN"]
EXTRA = {"REPORTED_WITH": ["ror_ci_low", "stats_status", "ic025"]}


# ---------------------------------------------------------------- edge confidence in memory ---------------------

def load_edges(session, ccfg: dict, eidx: dict[str, int]) -> pd.DataFrame:
    """Stored components and flags of every edge in the claim tables, in edge-universe order."""
    flags = sorted({f for fs in ccfg.get("flag_penalties", {}).values() for f in fs})
    parts = []
    for t in TYPES:
        own = list(ccfg.get("flag_penalties", {}).get(t, {}))
        cols = ["e.edge_id AS edge_id", "type(e) AS type", "e.source AS source", "e.evidence_strength AS es",
                "e.recency AS recency", "e.absence_rule AS absence_rule", "e.confidence AS confidence"]
        cols += [f"e.{f} AS {f}" for f in own] + [f"e.{x} AS {x}" for x in EXTRA.get(t, [])]
        df = pd.DataFrame(session.run(f"MATCH ()-[e:{t}]->() RETURN {', '.join(cols)}").data())
        for f in flags:
            if f not in df:
                df[f] = False
        parts.append(df)
    e = pd.concat(parts, ignore_index=True)
    e["pos"] = e.edge_id.map(eidx)
    if e.pos.isna().any() or len(e) != len(eidx):
        raise SystemExit("edge universe and edge table differ")
    return e.sort_values("pos").reset_index(drop=True)


class EdgeModel:
    """c(e) for any parameter setting, from the stored components, with confidence.py's rules."""

    def __init__(self, edges: pd.DataFrame, base_cfg: dict):
        self.e, self.base = edges, base_cfg
        self.types = {t: np.flatnonzero(edges.type.to_numpy() == t) for t in edges.type.unique()}
        self.sources = {s: np.flatnonzero(edges.source.to_numpy() == s) for s in edges.source.unique()}
        self.es = edges.es.to_numpy(float)
        self.recency = edges.recency.to_numpy(float)
        self.absence_rule = edges.absence_rule.to_numpy()
        pens = base_cfg.get("flag_penalties", {})
        self.flags = {t: edges.iloc[self.types[t]][list(pens[t])].reset_index(drop=True) for t in pens if t in self.types}
        f = self.types["REPORTED_WITH"]
        faers = edges.iloc[f]
        ror_cfg = copy.deepcopy(base_cfg["evidence_strength"])
        ror_cfg["FAERS"]["function"] = "one_minus_inverse_ror_lower"
        self.es_ror = self.es.copy()
        self.es_ror[f] = C.evidence("REPORTED_WITH", "FAERS", faers, ror_cfg)[0].to_numpy(float)

    def conf(self, cfg: dict, flags: bool = True, absence: bool = True, ror: bool = False) -> np.ndarray:
        w = np.empty(len(self.e))
        for s, idx in self.sources.items():
            w[idx] = float(cfg["w_source"][s])
        ff = np.ones(len(self.e))
        if flags:
            for t, sub in self.flags.items():
                ff[self.types[t]] = C.flag_factor(sub, t, cfg, rules=False)[0]
        af = C.absence_factor(self.absence_rule, cfg) if absence else 1.0
        return w * (self.es_ror if ror else self.es) * self.recency * ff * af


def set_param(cfg: dict, dotted: str, value: float) -> None:
    *head, last = dotted.split(".")
    d = cfg
    for k in head:
        d = d[k]
    if last not in d:
        raise SystemExit(f"{dotted}: not in config/confidence.yaml")
    d[last] = float(value)


def get_param(cfg: dict, dotted: str) -> float:
    d = cfg
    for k in dotted.split("."):
        d = d[k]
    return float(d)


# ---------------------------------------------------------------- ranking comparison -----------------------------

def topset(x: np.ndarray, k: int) -> np.ndarray:
    thr = np.partition(x, len(x) - k)[len(x) - k]
    return np.flatnonzero(x >= thr - 1e-12)


def jaccard(a: np.ndarray, b: np.ndarray) -> float:
    return len(np.intersect1d(a, b, assume_unique=True)) / len(np.union1d(a, b))


def spearman(x: np.ndarray, y: np.ndarray, mask: np.ndarray) -> float:
    rx, ry = rankdata(x[mask]), rankdata(y[mask])
    if rx.std() == 0 or ry.std() == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def compare(x: np.ndarray, y: np.ndarray, ks: list[int]) -> dict:
    mask = (x > 0) | (y > 0)
    out = {"spearman": spearman(x, y, mask)}
    for k in ks:
        out[f"jaccard@{k}"] = jaccard(topset(x, k), topset(y, k))
    return out


def ranks(x: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Competition rank (1 + number of claims with a strictly higher score) of the claims in idx."""
    srt = np.sort(x)
    return 1 + len(x) - np.searchsorted(srt, x[idx] + 1e-12, side="left")


# ---------------------------------------------------------------- main -------------------------------------------

def settings(scfg: dict, ccfg: dict) -> list[dict]:
    rng = np.random.default_rng(scfg["seed"])
    params = scfg["parameters"]
    out = [{"kind": "baseline", "param": None, "values": {}}]
    for p, (lo, hi) in params.items():
        for v in np.linspace(lo, hi, scfg["one_at_a_time_points"]):
            out.append({"kind": "one_at_a_time", "param": p, "values": {p: round(float(v), 6)}})
    n, tries = 0, 0
    while n < scfg["joint_samples"]:
        tries += 1
        vals = {p: float(rng.uniform(lo, hi)) for p, (lo, hi) in params.items()}
        if scfg.get("constraint_curated_above_faers"):
            w = {k.split(".")[1]: v for k, v in vals.items() if k.startswith("w_source.")}
            full = {s: w.get(s, ccfg["w_source"][s]) for s in ("DrugCentral", "SIDER", "FAERS")}
            if not min(full["DrugCentral"], full["SIDER"]) > full["FAERS"]:
                continue
        out.append({"kind": "joint", "param": None, "values": vals})
        n += 1
    log.info("settings: 1 baseline, %d one-at-a-time, %d joint (%d draws, %d rejected by the ranking constraint)",
             len(params) * scfg["one_at_a_time_points"], n, tries, tries - n)
    return out


def main() -> None:
    start_logging(log)
    scfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    ccfg = yaml.safe_load(C.CONFIG.read_text(encoding="utf-8"))
    pcfg = P.load_config()
    log.info("config %s; confidence %s; paths %s", scfg["version"], ccfg["version"], pcfg["version"])
    for p in scfg["parameters"]:
        log.info("  %-58s baseline %.3f range %s", p, get_param(ccfg, p), scfg["parameters"][p])
    with driver() as d, d.session() as s:
        edges, tables, _ = S.build(s, pcfg, S.load_scoring())
        eidx = dict(zip(edges.edge_id, range(len(edges))))
        model = EdgeModel(load_edges(s, ccfg, eidx), ccfg)

    # checks: recomputed baseline c(e) = stored confidence; scores = scoring.py's
    c0 = model.conf(ccfg)
    diff = np.abs(c0 - edges.confidence.to_numpy(float)).max()
    log.info("check: recomputed baseline c(e) vs stored confidence, max |diff| = %.2e", diff)
    if diff > 1e-9:
        raise SystemExit("recomputed c(e) differs from the stored confidence: re-run confidence.py")
    stored = pd.read_parquet(KG / "claim_scores.parquet")
    base = {f: t.score(c0) for f, t in tables.items()}
    for f, t in tables.items():
        m = t.claims[["a_key", "b_key"]].assign(x=base[f]).merge(stored[stored.family == f], on=["a_key", "b_key"])
        assert len(m) == len(t.claims) and np.abs(m.x - m.score).max() < 1e-12, f
    log.info("check: baseline scores equal claim_scores.parquet for %s", list(tables))

    ks, abl = scfg["top_k"], scfg["ablations"]
    top_idx = {f: np.argsort(-base[f], kind="stable")[:20] for f in tables}

    def ablated(f: str, a: str, cfg: dict, c: np.ndarray) -> np.ndarray:
        t = tables[f]
        if a == "no_dedup":
            return t.score(c, dedup=False)
        if a == "best_path_only":
            return t.score(c, combine="max")
        if a == "no_flags":
            return t.score(model.conf(cfg, flags=False))
        if a == "no_absence":
            return t.score(model.conf(cfg, absence=False))
        if a == "ror_evidence":
            return t.score(model.conf(cfg, ror=True))
        raise SystemExit(f"unknown ablation {a}")

    rows, top_ranks = [], {f: [] for f in tables}
    t0 = time.time()
    all_settings = settings(scfg, ccfg)
    for i, st in enumerate(all_settings):
        cfg = copy.deepcopy(ccfg)
        for p, v in st["values"].items():
            set_param(cfg, p, v)
        c = model.conf(cfg)
        row = {"setting": i, "kind": st["kind"], "param": st["param"]} | {f"value:{p}": v for p, v in st["values"].items()}
        for f, t in tables.items():
            sc = t.score(c)
            for m, v in compare(base[f], sc, ks).items():
                row[f"{f}:{m}"] = v
            if st["kind"] in ("baseline", "joint"):
                top_ranks[f].append(ranks(sc, top_idx[f]))
            for a in abl.get(f, []):
                y = ablated(f, a, cfg, c)
                cmp = compare(sc, y, [100])
                row[f"{f}:{a}:effect@100"] = 1 - cmp["jaccard@100"]
                row[f"{f}:{a}:spearman"] = cmp["spearman"]
        rows.append(row)
        if (i + 1) % 25 == 0 or i + 1 == len(all_settings):
            log.info("  %d / %d settings (%.0fs)", i + 1, len(all_settings), time.time() - t0)
    R = pd.DataFrame(rows)
    R.to_parquet(KG / "sensitivity_settings.parquet", index=False)

    # ---------------- summaries
    rep = {"config": scfg, "confidence_params": ccfg["version"], "paths_config": pcfg["version"],
           "claims": {f: int((base[f] > 0).sum()) for f in tables}, "one_at_a_time": {}, "joint": {},
           "top20_rank_range": {}, "ablations": {}}
    metrics = ["spearman"] + [f"jaccard@{k}" for k in ks]
    oat = R[R.kind == "one_at_a_time"]
    for p in scfg["parameters"]:
        g = oat[oat.param == p]
        rep["one_at_a_time"][p] = {f: {m: round(float(g[f"{f}:{m}"].min()), 4) for m in metrics} for f in tables}
    joint = R[R.kind == "joint"]
    for f in tables:
        rep["joint"][f] = {m: {"min": round(float(joint[f"{f}:{m}"].min()), 4),
                               "p05": round(float(joint[f"{f}:{m}"].quantile(.05)), 4),
                               "median": round(float(joint[f"{f}:{m}"].median()), 4)} for m in metrics}
        rk = np.vstack(top_ranks[f])            # row 0 = baseline
        t = tables[f].claims.iloc[top_idx[f]]
        rep["top20_rank_range"][f] = [
            {"claim": f"{r.a_name} | {r.b_name}", "baseline_score": round(float(base[f][j]), 4),
             "baseline_rank": int(rk[0, n]), "min_rank": int(rk[1:, n].min()), "max_rank": int(rk[1:, n].max()),
             "median_rank": float(np.median(rk[1:, n]))}
            for n, (j, r) in enumerate(zip(top_idx[f], t.itertuples()))]
        if f in abl:
            b0 = R.iloc[0]
            eff = {a: {"baseline_effect@100": round(float(b0[f"{f}:{a}:effect@100"]), 4),
                       "baseline_spearman": round(float(b0[f"{f}:{a}:spearman"]), 4),
                       "effect@100_range": [round(float(R[f"{f}:{a}:effect@100"].min()), 4),
                                            round(float(R[f"{f}:{a}:effect@100"].max()), 4)],
                       "spearman_range": [round(float(R[f"{f}:{a}:spearman"].min()), 4),
                                          round(float(R[f"{f}:{a}:spearman"].max()), 4)]} for a in abl[f]}
            order0 = sorted(abl[f], key=lambda a: -b0[f"{f}:{a}:effect@100"])
            same = R.apply(lambda r: sorted(abl[f], key=lambda a: -r[f"{f}:{a}:effect@100"]) == order0, axis=1)
            rep["ablations"][f] = {"effects": eff, "baseline_order_by_effect": order0,
                                   "settings_with_baseline_order": f"{int(same.sum())} / {len(R)}"}

    # ---------------- log
    for f in tables:
        log.info("%s (%d claims with score > 0)", f, rep["claims"][f])
        for p in scfg["parameters"]:
            v = rep["one_at_a_time"][p][f]
            log.info("    OAT %-56s min spearman %.4f  min jaccard %s", p, v["spearman"],
                     "  ".join(f"@{k} {v[f'jaccard@{k}']:.3f}" for k in ks))
        j = rep["joint"][f]
        log.info("    joint: spearman min %.4f p05 %.4f median %.4f; %s", j["spearman"]["min"], j["spearman"]["p05"],
                 j["spearman"]["median"], "; ".join(f"jaccard@{k} min {j[f'jaccard@{k}']['min']:.3f} p05 "
                                                     f"{j[f'jaccard@{k}']['p05']:.3f} median "
                                                     f"{j[f'jaccard@{k}']['median']:.3f}" for k in ks))
        for r in rep["top20_rank_range"][f]:
            log.info("      rank %3d (joint %4d-%4d)  %.4f  %s", r["baseline_rank"], r["min_rank"], r["max_rank"],
                     r["baseline_score"], r["claim"])
        if f in rep["ablations"]:
            a = rep["ablations"][f]
            for k, v in a["effects"].items():
                log.info("    ablation %-15s effect@100 %.3f (range %.3f-%.3f)  spearman %.4f (range %.4f-%.4f)", k,
                         v["baseline_effect@100"], *v["effect@100_range"], v["baseline_spearman"], *v["spearman_range"])
            log.info("    ablation order by effect at baseline %s; same order in %s settings",
                     a["baseline_order_by_effect"], a["settings_with_baseline_order"])
    (KG / "sensitivity.json").write_text(json.dumps(rep, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s and %s", KG / "sensitivity.json", KG / "sensitivity_settings.parquet")


if __name__ == "__main__":
    main()
