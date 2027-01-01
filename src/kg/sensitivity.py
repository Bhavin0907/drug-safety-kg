"""Phase 4, step 4.9: sensitivity of claim rankings to the provisional confidence parameters (Novelty 2).

The source weights, flag penalties, absence factors and exact-zero threshold, evidence-strength rule
values, and recency half-life and floor in config/confidence.yaml are provisional and are not calibrated
(decisions 2026-12-28). This script varies them over the ranges in config/sensitivity.yaml
and measures how the claim rankings of scoring.py and the ablation conclusions change:

  one-at-a-time  each parameter over evenly spaced points of its range, the others at baseline
  joint          all parameters drawn together, uniformly over the ranges (seeded), with every curated
                 effective source weight (w_source x recency) above the FAERS one (ranking_constraint)
                 and the values of each rule table in their baseline order (keep_order_within)

For every setting, c(e) is recomputed in memory (EdgeModel: evidence strength from the stored rule,
recency from the source date, flags, absence rule from the FAERS inputs) with the same rules as
confidence.py, and every claim is re-scored with scoring.ClaimTable. Compared with the baseline ranking:
  Spearman correlation over claims with a positive score, and Jaccard overlap of the top-k sets (ties
  with the k-th score included); the baseline rank range of the top-20 claims across the joint samples.
Ablations (no de-duplication, best path only, no per-source cap, no flag penalties, no absence evidence,
ROR instead of IC025 evidence for FAERS) are re-run at every setting; their effect on the ranking (1 - Jaccard@100,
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
from datetime import date

import numpy as np
import pandas as pd
import yaml
from scipy.stats import rankdata

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg import confidence as C
from src.kg import paths as P
from src.kg import scoring as S
from src.kg.common import KG, claim_edge, configuration, driver, tagged

log = get_logger("kg_sensitivity")
CONFIG = REPO_ROOT / "config" / "sensitivity.yaml"
TYPES = ["INTERACTS_WITH", "IN_CLASS", "CAUSES", "REPORTED_WITH", "CONTRAINDICATED_IN"]
EXTRA = {"REPORTED_WITH": ["ror_ci_low", "stats_status", "ic025"]}


# ---------------------------------------------------------------- edge confidence in memory ---------------------

def load_edges(session, ccfg: dict, eidx: dict[str, int]) -> pd.DataFrame:
    """Stored components, rules, flags and absence inputs of every edge in the claim tables, in
    edge-universe order."""
    flags = sorted({f for fs in ccfg.get("flag_penalties", {}).values() for f in fs})
    ab_types = set(ccfg["absence_evidence"]["applies_to"])
    parts = []
    for t in TYPES:
        own = list(ccfg.get("flag_penalties", {}).get(t, {}))
        cols = ["e.edge_id AS edge_id", "type(e) AS type", "e.source AS source", "e.evidence_strength AS es",
                "e.evidence_rule AS evidence_rule", "toString(e.source_date) AS source_date",
                "e.recency AS recency", "e.absence_rule AS absence_rule", "e.confidence AS confidence"]
        cols += [f"e.{f} AS {f}" for f in own] + [f"e.{x} AS {x}" for x in EXTRA.get(t, [])]
        opt = ""
        if t in ab_types:
            opt = "OPTIONAL MATCH (x)-[f:REPORTED_WITH]->(y) "
            cols += ["x.rxcui AS rxcui", "y.pt_key AS pt_key", "f.a AS faers_a", "f.ic AS faers_ic"]
        # same edge universe as scoring.EDGES_Q: claim edges only (src/kg/common.py claim_edge)
        df = pd.DataFrame(session.run(f"MATCH (x)-[e:{t}]->(y) WHERE {claim_edge('e')} {opt}RETURN {', '.join(cols)}").data())
        if t in ab_types:
            df = df.merge(C.zero_pairs(), on=["rxcui", "pt_key"], how="left")
        for f in flags:
            if f not in df:
                df[f] = False
        parts.append(df)
    e = pd.concat(parts, ignore_index=True)
    e["pos"] = e.edge_id.map(eidx)
    if e.pos.isna().any() or len(e) != len(eidx) or e.edge_id.duplicated().any():
        raise SystemExit("edge universe and edge table differ")
    return e.sort_values("pos").reset_index(drop=True)


class EdgeModel:
    """c(e) for any parameter setting, with confidence.py's rules:
      evidence strength  from the edge's stored evidence_rule and the setting's rule tables (FAERS: the
                         stored IC025 value, or the ROR rule for the ror ablation)
      recency            max(floor, 0.5 ** (age / half_life)), age from source_date to the reference date
      flag factor        confidence.flag_factor
      absence factor     confidence.absence_rule (recomputed, so min_reports, max_ic and min_expected can
                         vary) and confidence.absence_factor
    """

    TABLES = {("INTERACTS_WITH", "DrugCentral"): "DrugCentral_INTERACTS_WITH", ("CAUSES", "SIDER"): "SIDER_CAUSES",
              **{(t, "FDA label"): "FDA_label" for t in TYPES}}
    PREFIXES = ("ddi_risk:", "certainty:")      # evidence_rule = prefix + rule-table key

    def __init__(self, edges: pd.DataFrame, base_cfg: dict):
        self.e, self.base = edges, base_cfg
        n = len(edges)
        self.types = {t: np.flatnonzero(edges.type.to_numpy() == t) for t in edges.type.unique()}
        self.sources = {s: np.flatnonzero(edges.source.to_numpy() == s) for s in edges.source.unique()}
        self.es_stored = edges.es.to_numpy(float)
        rule = edges.evidence_rule.to_numpy()
        tsrc = list(zip(edges.type, edges.source))
        self.rule_idx = []                      # (table, key, edge indices)
        covered = np.zeros(n, dtype=bool)
        for (t, src), table in self.TABLES.items():
            m = np.array([x == (t, src) for x in tsrc])
            keys = np.where(m, [r.split(":", 1)[1] if r.startswith(self.PREFIXES) else r for r in rule], None)
            for k in pd.unique(keys[m]):
                idx = np.flatnonzero(m & (keys == k))
                self.rule_idx.append((table, k, idx))
                covered[idx] = True
        dflt = np.flatnonzero(rule == "default")
        self.rule_idx.append((None, "default", dflt))
        covered[dflt] = True
        self.fixed = np.flatnonzero(~covered)     # FAERS: evidence strength from IC025, not a rule table
        if set(edges.type.iloc[self.fixed]) - {"REPORTED_WITH"}:
            raise SystemExit("edges without a rule-table evidence strength other than FAERS")
        self.age = np.empty(n)
        for s_, idx in self.sources.items():           # confidence.py's rule (current-version sources: age 0)
            self.age[idx] = C.age_years(s_, edges.source_date.iloc[idx], base_cfg).to_numpy(float)
        pens = base_cfg.get("flag_penalties", {})
        self.flags = {t: edges.iloc[self.types[t]][list(pens[t])].reset_index(drop=True) for t in pens if t in self.types}
        self.ab = [(t, edges.iloc[self.types[t]][["faers_a", "faers_ic", "zero_expected"]].reset_index(drop=True))
                   for t in base_cfg["absence_evidence"]["applies_to"] if t in self.types]
        f = self.types["REPORTED_WITH"]
        ror_cfg = copy.deepcopy(base_cfg["evidence_strength"])
        ror_cfg["FAERS"]["function"] = "one_minus_inverse_ror_lower"
        self.es_ror_faers = C.evidence("REPORTED_WITH", "FAERS", edges.iloc[f], ror_cfg)[0].to_numpy(float)

    def conf(self, cfg: dict, flags: bool = True, absence: bool = True, ror: bool = False) -> np.ndarray:
        n = len(self.e)
        w = np.empty(n)
        for s, idx in self.sources.items():
            w[idx] = float(cfg["w_source"][s])
        es = np.empty(n)
        es[self.fixed] = self.es_stored[self.fixed]
        if ror:
            es[self.types["REPORTED_WITH"]] = self.es_ror_faers
        for table, k, idx in self.rule_idx:
            es[idx] = float(cfg["evidence_strength"][table][k] if table else cfg["evidence_strength"]["default"])
        rc = cfg["recency"]
        recency = np.maximum(float(rc["floor"]), 0.5 ** (self.age / float(rc["half_life_years"])))
        ff = np.ones(n)
        if flags:
            for t, sub in self.flags.items():
                ff[self.types[t]] = C.flag_factor(sub, t, cfg, rules=False)[0]
        af = np.ones(n)
        if absence:
            for t, sub in self.ab:
                af[self.types[t]] = C.absence_factor(C.absence_rule(sub, cfg), cfg)
        return w * es * recency * ff * af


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

def admissible(scfg: dict, ccfg: dict, vals: dict, ages: dict[str, float]) -> bool:
    """Whether a setting keeps the evidence ranking (config ranking_constraint: effective, raw or none)."""
    mode = scfg["ranking_constraint"]
    if mode == "none":
        return True
    cfg = copy.deepcopy(ccfg)
    for p, v in vals.items():
        set_param(cfg, p, v)
    if mode == "raw":
        cfg["recency"]["floor"], cfg["recency"]["half_life_years"] = 1.0, 1.0   # recency 1 for every source
    elif mode != "effective":
        raise SystemExit(f"unknown ranking_constraint {mode!r}")
    return not C.ranking_violations(cfg, ages)


def settings(scfg: dict, ccfg: dict, ages: dict[str, float]) -> list[dict]:
    rng = np.random.default_rng(scfg["seed"])
    params = scfg["parameters"]
    certain = {p: r for p, r in params.items() if p.startswith("w_source.") and not max(r) < 1}
    if certain:   # decision 2026-12-31: no source weight of 1, so no edge or claim can be certain by design
        raise SystemExit(f"w_source ranges must stay below 1: {certain}")
    out = [{"kind": "baseline", "param": None, "values": {}}]
    for p, (lo, hi) in params.items():
        for v in np.linspace(lo, hi, scfg["one_at_a_time_points"]):
            out.append({"kind": "one_at_a_time", "param": p, "values": {p: round(float(v), 6)}})
    for st in out:
        st["admissible"] = admissible(scfg, ccfg, st["values"], ages)
    n, tries = 0, 0
    while n < scfg["joint_samples"]:
        tries += 1
        vals = {p: float(rng.uniform(lo, hi)) for p, (lo, hi) in params.items()}
        for prefix in scfg.get("keep_order_within", []):
            # values of one rule table keep their baseline order: sampled values are sorted and handed out
            # in the order of the baseline values (highest first; ties in config order)
            ps = [p for p in params if p.startswith(prefix + ".")]
            ps_sorted = sorted(ps, key=lambda p: -get_param(ccfg, p))
            for p, v in zip(ps_sorted, sorted((vals[p] for p in ps), reverse=True)):
                vals[p] = v
        if not admissible(scfg, ccfg, vals, ages):
            continue
        out.append({"kind": "joint", "param": None, "values": vals, "admissible": True})
        n += 1
    oat = [st for st in out if st["kind"] == "one_at_a_time"]
    log.info("settings: 1 baseline (admissible: %s), %d one-at-a-time (%d admissible), %d joint (%d draws, %d rejected "
             "by the %s ranking constraint)", out[0]["admissible"], len(oat), sum(st["admissible"] for st in oat), n,
             tries, tries - n, scfg["ranking_constraint"])
    return out


def main() -> None:
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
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
    stored = pd.read_parquet(tagged(KG / "claim_scores.parquet"))
    base = {f: t.score(c0) for f, t in tables.items()}
    for f, t in tables.items():
        m = t.claims[["a_key", "b_key"]].assign(x=base[f]).merge(stored[stored.family == f], on=["a_key", "b_key"])
        assert len(m) == len(t.claims) and np.abs(m.x - m.score).max() < 1e-12, f
    log.info("check: baseline scores equal claim_scores.parquet for %s", list(tables))

    ks, abl = scfg["top_k"], scfg["ablations"]
    top_idx = {f: np.argsort(-base[f], kind="stable")[:20] for f in tables}

    def ablated(f: str, a: str, cfg: dict, c: np.ndarray) -> np.ndarray:
        t = tables[f]
        fi = cfg["inference_penalty"]["factor"]
        if a == "no_dedup":
            return t.score(c, dedup=False, inference_factor=fi)
        if a == "best_path_only":
            return t.score(c, combine="max", inference_factor=fi)
        if a == "no_flags":
            return t.score(model.conf(cfg, flags=False), inference_factor=fi)
        if a == "no_absence":
            return t.score(model.conf(cfg, absence=False), inference_factor=fi)
        if a == "ror_evidence":
            return t.score(model.conf(cfg, ror=True), inference_factor=fi)
        if a == "no_source_cap":
            return t.score(c, cap=False, inference_factor=fi)
        raise SystemExit(f"unknown ablation {a}")

    rows, top_ranks = [], {f: [] for f in tables}
    t0 = time.time()
    ages = {}
    for src, idx in model.sources.items():
        a = np.unique(model.age[idx])
        if len(a) != 1:
            raise SystemExit(f"{src}: edges with different source dates")
        ages[src] = float(a[0])
    log.info("effective source weights at baseline: %s; ranking violations: %s",
             {s: round(v, 4) for s, v in C.effective_weights(ccfg, ages).items()}, C.ranking_violations(ccfg, ages))
    all_settings = settings(scfg, ccfg, ages)
    for i, st in enumerate(all_settings):
        cfg = copy.deepcopy(ccfg)
        for p, v in st["values"].items():
            set_param(cfg, p, v)
        c = model.conf(cfg)
        row = ({"setting": i, "kind": st["kind"], "param": st["param"], "admissible": st["admissible"]}
               | {f"value:{p}": v for p, v in st["values"].items()})
        row["max_edge_confidence"] = float(c.max())
        for f, t in tables.items():
            sc = t.score(c, inference_factor=cfg["inference_penalty"]["factor"])
            row[f"{f}:max_score"] = float(sc.max())
            row[f"{f}:tied_at_max_score"] = int((sc == sc.max()).sum())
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
    R.to_parquet(tagged(KG / "sensitivity_settings.parquet"), index=False)

    # ---------------- summaries
    rep = {"config": scfg, "confidence_params": ccfg["version"], "paths_config": pcfg["version"],
           "claims": {f: int((base[f] > 0).sum()) for f in tables}, "one_at_a_time": {}, "joint": {},
           "top20_rank_range": {}, "ablations": {}}
    metrics = ["spearman"] + [f"jaccard@{k}" for k in ks]
    oat = R[(R.kind == "one_at_a_time") & R.admissible]
    rep["baseline_admissible"] = bool(R.admissible.iloc[0])
    # decision 2026-12-31: no edge confidence and no claim score may be 1.0, at baseline or any admissible setting
    RA_ = R[R.admissible]
    rep["certainty"] = {"max_edge_confidence": float(RA_.max_edge_confidence.max()),
                        "settings_with_an_edge_at_1": int((RA_.max_edge_confidence >= 1).sum()),
                        **{f"{f}:max_score": float(RA_[f"{f}:max_score"].max()) for f in tables},
                        **{f"{f}:settings_with_a_claim_at_1": int((RA_[f"{f}:max_score"] >= 1).sum()) for f in tables},
                        **{f"{f}:tied_at_max_score_baseline": int(R[f"{f}:tied_at_max_score"].iloc[0]) for f in tables}}
    log.info("certainty over %d admissible settings: %s", len(RA_), rep["certainty"])
    rep["one_at_a_time_admissible"] = {p: f"{int(g.admissible.sum())} / {len(g)}"
                                       for p, g in R[R.kind == "one_at_a_time"].groupby("param", sort=False)}
    for p in scfg["parameters"]:
        g = oat[oat.param == p]
        rep["one_at_a_time"][p] = ({f: {m: round(float(g[f"{f}:{m}"].min()), 4) for m in metrics} for f in tables}
                                   if len(g) else None)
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
            b0, RA = R.iloc[0], R[R.admissible]           # ranges and order over admissible settings only
            eff = {a: {"baseline_effect@100": round(float(b0[f"{f}:{a}:effect@100"]), 4),
                       "baseline_spearman": round(float(b0[f"{f}:{a}:spearman"]), 4),
                       "effect@100_range": [round(float(RA[f"{f}:{a}:effect@100"].min()), 4),
                                            round(float(RA[f"{f}:{a}:effect@100"].max()), 4)],
                       "spearman_range": [round(float(RA[f"{f}:{a}:spearman"].min()), 4),
                                          round(float(RA[f"{f}:{a}:spearman"].max()), 4)]} for a in abl[f]}
            order0 = sorted(abl[f], key=lambda a: -b0[f"{f}:{a}:effect@100"])
            same = RA.apply(lambda r: sorted(abl[f], key=lambda a: -r[f"{f}:{a}:effect@100"]) == order0, axis=1)
            rep["ablations"][f] = {"effects": eff, "baseline_order_by_effect": order0,
                                   "settings_with_baseline_order": f"{int(same.sum())} / {len(RA)} admissible"}

    # ---------------- log
    for f in tables:
        log.info("%s (%d claims with score > 0)", f, rep["claims"][f])
        for p in scfg["parameters"]:
            v = rep["one_at_a_time"][p] and rep["one_at_a_time"][p][f]
            if not v:
                log.info("    OAT %-56s no admissible point", p)
                continue
            log.info("    OAT %-56s (%s admissible) min spearman %.4f  min jaccard %s", p,
                     rep["one_at_a_time_admissible"][p], v["spearman"],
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
    tagged(KG / "sensitivity.json").write_text(json.dumps(rep, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s and %s (graph configuration %s)", tagged(KG / "sensitivity.json"),
             tagged(KG / "sensitivity_settings.parquet"), configuration())


if __name__ == "__main__":
    main()
