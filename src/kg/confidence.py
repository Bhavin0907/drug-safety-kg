"""Edge confidence c(e) = w_source x evidence_strength x recency x flag_factor x absence_factor.

Phase 3, step 3.5: the first three components. Phase 4, step 4.5: FAERS evidence strength comes from
IC025 (config: evidence_strength.FAERS.function); the Phase 3 ROR rule stays selectable.
Phase 4, step 4.7 (config: flag_penalties, absence_evidence):
  flag_factor     product of one configured factor per data-quality flag that is true on the edge;
                  flag_rule lists the flags applied.
  absence_factor  for edge types in absence_evidence.applies_to (CAUSES): a weak penalty when FAERS shows
                  no disproportionality for the same (drug, reaction) pair (REPORTED_WITH with a >=
                  min_reports and IC <= max_ic) or the pair is an exact zero (faers_zero_pairs);
                  absence_rule names which, absence_ref points to the FAERS evidence.
flag_factor() and absence_factor() are also used by sensitivity.py, so the rules exist once.
Run after shrinkage.py, term_filter.py, combination_filter.py and report_cluster.py.

Parameters come only from config/confidence.yaml (provisional until Phase 4). For every relationship,
the script reads the source's own evidence fields from the graph, computes the components and
writes them back as separate properties, with their product:
  w_source, evidence_strength, evidence_rule (which rule produced evidence_strength), recency,
  flag_factor, flag_rule, absence_factor, absence_rule, absence_ref, confidence, confidence_params.
Nothing is reloaded; re-running after editing the config replaces these properties only.
The script stops if an edge's source has no w_source in the config.

Log: logs/kg_confidence.log (progress after every batch; per type and source: component distributions).
"""
from __future__ import annotations

from datetime import date

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg.common import KG, driver, write
from src.kg.schema import REL_TYPES

log = get_logger("kg_confidence")
CONFIG = REPO_ROOT / "config" / "confidence.yaml"
READ = {
    "REPORTED_WITH": "e.ror_ci_low AS ror_ci_low, e.stats_status AS stats_status, e.ic025 AS ic025",
    "INTERACTS_WITH": "e.ddi_risk AS ddi_risk",
    "TARGETS": "e.is_moa AS is_moa, e.has_measured_value AS has_measured_value",
    "CAUSES": "e.freq_desc AS freq_desc, e.freq_lower AS freq_lower, e.freq_upper AS freq_upper, "
              "e.placebo_freq_lower AS placebo_freq_lower, e.placebo_freq_upper AS placebo_freq_upper",
}
TYPES = REL_TYPES
READ_LABEL = "e.certainty AS certainty"     # FDA-label edges of every type (Phase 2 step 2.8)


def age_years(source: str, source_dates: pd.Series, cfg: dict) -> pd.Series:
    """Age in years for the recency decay. Sources in recency.current_version_sources are the version in
    force when retrieved, so nothing has superseded them: age 0. Others: source_date to the reference date,
    never negative (a source date after the reference date counts as age 0)."""
    if source in cfg["recency"].get("current_version_sources", []):
        return pd.Series(0.0, index=source_dates.index)
    ref = date.fromisoformat(cfg["recency"]["reference_date"])
    return source_dates.map(lambda x: max(0.0, (ref - date.fromisoformat(x)).days / 365.25))


def sider_rule(r) -> str:
    desc = r.freq_desc or []
    num = [(lo + hi) / 2 for dsc, lo, hi in zip(desc, r.freq_lower or [], r.freq_upper or [])
           if any(ch.isdigit() for ch in dsc)]
    pla = [(lo + hi) / 2 for lo, hi in zip(r.placebo_freq_lower or [], r.placebo_freq_upper or [])]
    if not desc:
        return "no_frequency"
    if not num:
        return "category_only"
    if not pla:
        return "numeric_no_placebo_arm"
    return "numeric_exceeds_placebo" if max(num) > max(pla) else "numeric_not_above_placebo"


def evidence(rel: str, src: str, df: pd.DataFrame, es: dict) -> tuple[pd.Series, pd.Series]:
    if rel == "REPORTED_WITH" and src == "FAERS":
        cfg = es["FAERS"]
        if cfg["function"] == "one_minus_inverse_ic025_ratio":
            if df.ic025.isna().any():
                raise SystemExit("REPORTED_WITH edges without ic025: run shrinkage.py first")
            ic = df.ic025.astype(float)
            v = np.where(ic > 0, 1 - np.exp2(-ic), 0.0)
            return pd.Series(v, index=df.index), pd.Series(np.where(ic > 0, "ic025_gt_0", "ic025_le_0"), index=df.index)
        if cfg["function"] != "one_minus_inverse_ror_lower":
            raise SystemExit(f"unknown FAERS function {cfg['function']!r}")
        L = df.ror_ci_low.astype(float)
        v = np.where(df.stats_status == "below_min_reports", cfg["below_min_reports"],
            np.where(df.stats_status == "zero_cell", cfg["zero_cell"],
                     np.where(L > 1, 1 - 1 / L, 0.0)))
        rule = np.where(df.stats_status == "computed", np.where(L > 1, "ror_lower_gt_1", "ror_lower_le_1"),
                        df.stats_status)
        return pd.Series(v, index=df.index), pd.Series(rule, index=df.index)
    if rel == "INTERACTS_WITH" and src == "DrugCentral":
        cfg = es["DrugCentral_INTERACTS_WITH"]
        missing = set(df.ddi_risk) - set(cfg)
        if missing:
            raise SystemExit(f"risk levels without a value in the config: {missing}")
        return df.ddi_risk.map(cfg), "ddi_risk:" + df.ddi_risk
    if rel == "TARGETS" and src == "DrugCentral":
        cfg = es["DrugCentral_TARGETS"]
        rule = np.select([df.is_moa & df.has_measured_value, df.is_moa, df.has_measured_value],
                         ["moa_and_measured", "moa_only", "measured_only"], "neither")
        rule = pd.Series(rule, index=df.index)
        return rule.map(cfg), rule
    if src == "FDA label":
        cfg = es["FDA_label"]
        missing = set(df.certainty) - set(cfg)
        if missing:
            raise SystemExit(f"FDA label certainty values without a value in the config: {missing}")
        return df.certainty.map(cfg), "certainty:" + df.certainty
    if rel == "CAUSES" and src == "SIDER":
        cfg = es["SIDER_CAUSES"]
        rule = df.apply(sider_rule, axis=1)
        return rule.map(cfg), rule
    return pd.Series(es["default"], index=df.index), pd.Series("default", index=df.index)


def flag_factor(df: pd.DataFrame, rel: str, cfg: dict, rules: bool = True) -> tuple[np.ndarray, list[list[str]] | None]:
    """Product of the configured penalty of every flag that is true on the edge, and the flags applied
    (None when rules=False, for speed in sensitivity.py)."""
    pen = cfg.get("flag_penalties", {}).get(rel, {})
    f, applied = np.ones(len(df)), ([[] for _ in range(len(df))] if rules else None)
    for name, v in pen.items():
        if name not in df or df[name].isna().any():
            raise SystemExit(f"{rel}: flag {name!r} missing on some edges; run the script that sets it first")
        m = df[name].astype(bool).to_numpy()
        f = f * np.where(m, float(v), 1.0)
        if rules:
            for i in np.flatnonzero(m):
                applied[i].append(name)
    return f, applied


def absence_rule(df: pd.DataFrame, cfg: dict) -> np.ndarray:
    """'faers_no_disproportionality', 'faers_exact_zero' or 'none' per edge (needs faers_a, faers_ic,
    zero_expected columns)."""
    fa, ze = cfg["absence_evidence"]["faers_no_disproportionality"], cfg["absence_evidence"]["faers_exact_zero"]
    nod = (df.faers_a.notna() & (df.faers_a >= fa["min_reports"]) & (df.faers_ic <= fa["max_ic"])).to_numpy()
    zero = (df.zero_expected.notna() & (df.zero_expected >= ze["min_expected"])).to_numpy()
    if (df.faers_a.notna() & df.zero_expected.notna()).any():
        raise SystemExit("a pair is both a FAERS edge and an exact zero")
    return np.where(nod, "faers_no_disproportionality", np.where(zero, "faers_exact_zero", "none"))


def absence_factor(rule, cfg: dict) -> np.ndarray:
    ab = cfg["absence_evidence"]
    rule = np.asarray(rule)
    return np.where(rule == "faers_no_disproportionality", float(ab["faers_no_disproportionality"]["factor"]),
                    np.where(rule == "faers_exact_zero", float(ab["faers_exact_zero"]["factor"]), 1.0))


def effective_weights(cfg: dict, ages: dict[str, float]) -> dict[str, float]:
    """w_source x recency per source, for sources whose edges all have one age (years)."""
    rc = cfg["recency"]
    return {s: float(cfg["w_source"][s]) * max(float(rc["floor"]), 0.5 ** (a / float(rc["half_life_years"])))
            for s, a in ages.items()}


def ranking_violations(cfg: dict, ages: dict[str, float]) -> list[str]:
    """Pairs of sources that break config evidence_ranking on the effective weight (empty: ranking holds)."""
    eff = effective_weights(cfg, ages)
    tiers = [[s for s in t if s in eff] for t in cfg["evidence_ranking"]["tiers"]]
    return [f"{a} {eff[a]:.3f} <= {b} {eff[b]:.3f}" for i, hi in enumerate(tiers) for lo in tiers[i + 1:]
            for a in hi for b in lo if not eff[a] > eff[b]]


def zero_pairs() -> pd.DataFrame:
    z = pd.read_parquet(KG / "faers_zero_pairs.parquet")
    z["zero_expected"] = z.n_drug * z.n_reaction / z.n_total
    return z[["rxcui", "pt_key", "zero_expected"]].astype({"rxcui": str})


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--source", help="only edges of this source (others keep their stored values)")
    args = ap.parse_args()
    start_logging(log)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    ref = date.fromisoformat(cfg["recency"]["reference_date"])
    hl, floor = cfg["recency"]["half_life_years"], cfg["recency"]["floor"]
    log.info("config %s: w_source %s; recency half-life %s y, floor %s, reference %s", cfg["version"],
             cfg["w_source"], hl, floor, ref)
    log.info("flag penalties %s; absence evidence %s", cfg.get("flag_penalties"), cfg.get("absence_evidence"))
    ab_types = set(cfg["absence_evidence"]["applies_to"])
    if "REPORTED_WITH" in ab_types:
        raise SystemExit("absence evidence cannot apply to REPORTED_WITH itself")
    certain = {s: w for s, w in cfg["w_source"].items() if not float(w) < 1}
    if certain:   # decision 2026-12-31: a weight of 1 asserts a perfectly reliable source
        raise SystemExit(f"w_source must be below 1 for every source: {certain}")
    zeros = zero_pairs()
    ages = {}
    with driver() as d, d.session() as s:
        for rel in TYPES:
            for src in [r["s"] for r in s.run(f"MATCH ()-[e:{rel}]->() RETURN DISTINCT e.source AS s")]:
                if src not in cfg["w_source"]:
                    raise SystemExit(f"no w_source for source {src!r} in {CONFIG}")
                if args.source and src != args.source:
                    a = s.run(f"MATCH ()-[e:{rel}]->() WHERE e.source = $src RETURN DISTINCT toString(e.source_date) AS d",
                              src=src).data()
                    if len(a) == 1:      # keep the ranking check over every source
                        ages.setdefault(src, float(age_years(src, pd.Series([a[0]["d"]]), cfg).iloc[0]))
                    continue
                cols = ["e.edge_id AS edge_id", "toString(e.source_date) AS source_date"]
                cols += [READ_LABEL] if src == "FDA label" else ([READ[rel]] if rel in READ else [])
                cols += [f"e.{f} AS {f}" for f in cfg.get("flag_penalties", {}).get(rel, {})]
                opt = ""
                if rel in ab_types:
                    opt = "OPTIONAL MATCH (x)-[f:REPORTED_WITH]->(y) "
                    cols += ["x.rxcui AS rxcui", "y.pt_key AS pt_key", "f.a AS faers_a", "f.ic AS faers_ic",
                             "f.edge_id AS faers_edge"]
                df = pd.DataFrame(s.run(f"MATCH (x)-[e:{rel}]->(y) WHERE e.source = $src {opt}"
                                        f"RETURN {', '.join(cols)}", src=src).data())
                if df.edge_id.duplicated().any():
                    raise SystemExit(f"{rel} {src}: duplicate rows per edge")
                age = age_years(src, df.source_date, cfg)
                if age.nunique() == 1:
                    if ages.setdefault(src, float(age.iloc[0])) != float(age.iloc[0]):
                        raise SystemExit(f"{src}: edges of different types have different source dates")
                df["recency"] = np.maximum(floor, 0.5 ** (age / hl))
                df["w_source"] = float(cfg["w_source"][src])
                df["evidence_strength"], df["evidence_rule"] = evidence(rel, src, df, cfg["evidence_strength"])
                if df.evidence_strength.isna().any():
                    raise SystemExit(f"{rel} {src}: evidence_strength missing for some edges")
                df["flag_factor"], df["flag_rule"] = flag_factor(df, rel, cfg)
                if rel in ab_types:
                    df = df.merge(zeros, on=["rxcui", "pt_key"], how="left")
                    df["absence_rule"] = absence_rule(df, cfg)
                    df["absence_ref"] = np.where(
                        df.absence_rule == "faers_no_disproportionality", df.faers_edge,
                        np.where(df.absence_rule == "faers_exact_zero",
                                 "faers_zero_pairs:" + df.rxcui + ":" + df.pt_key, None))
                else:
                    df["absence_rule"], df["absence_ref"] = "none", None
                df["absence_factor"] = absence_factor(df.absence_rule, cfg)
                df["confidence"] = (df.w_source * df.evidence_strength * df.recency * df.flag_factor
                                    * df.absence_factor)
                if not (df.confidence < 1).all():
                    raise SystemExit(f"{rel} {src}: {int((df.confidence >= 1).sum())} edges with confidence 1.0 "
                                     "(no edge may be certain)")
                df["confidence_params"] = cfg["version"]
                q = (f"UNWIND $rows AS r MATCH ()-[e:{rel} {{edge_id: r.edge_id}}]->() "
                     "SET e.w_source = r.w_source, e.evidence_strength = r.evidence_strength, "
                     "e.evidence_rule = r.evidence_rule, e.recency = r.recency, e.flag_factor = r.flag_factor, "
                     "e.flag_rule = r.flag_rule, e.absence_factor = r.absence_factor, "
                     "e.absence_rule = r.absence_rule, e.absence_ref = r.absence_ref, e.confidence = r.confidence, "
                     "e.confidence_params = r.confidence_params")
                write(s, q, df[["edge_id", "w_source", "evidence_strength", "evidence_rule", "recency", "flag_factor",
                                "flag_rule", "absence_factor", "absence_rule", "absence_ref", "confidence",
                                "confidence_params"]], log, f"{rel} {src}", batch=10000)
                flagged = df.flag_factor < 1
                log.info("%s from %s: flag penalties on %d edges %s; absence evidence %s", rel, src,
                         int(flagged.sum()), pd.Series([f for fs in df.flag_rule for f in fs]).value_counts().to_dict(),
                         df.absence_rule.value_counts().to_dict())
                c = df.confidence
                log.info("%s from %s: %d edges; recency %.3f (age %.2f y); evidence rules %s; confidence median "
                         "%.3f, p10 %.3f, p90 %.3f, min %.3f, max %.3f", rel, src, len(df), df.recency.iloc[0],
                         age.iloc[0], df.evidence_rule.value_counts().head(8).to_dict(), c.median(), c.quantile(.1),
                         c.quantile(.9), c.min(), c.max())
        left = s.run("MATCH ()-[e]->() WHERE e.confidence IS NULL RETURN count(e) AS n").single()["n"]
        top = s.run("MATCH ()-[e]->() WHERE e.confidence IS NOT NULL "
                    "RETURN max(e.confidence) AS m, count(CASE WHEN e.confidence >= 1 THEN 1 END) AS n").single()
    log.info("edges without confidence after the run: %d", left)
    log.info("largest stored edge confidence %.6f; edges at 1.0: %d", top["m"], top["n"])
    if top["n"]:
        raise SystemExit(f"{top['n']} stored edges with confidence 1.0 (no edge may be certain)")
    eff = effective_weights(cfg, ages)
    bad = ranking_violations(cfg, ages)
    log.info("effective source weights (w_source x recency): %s", {s: round(v, 4) for s, v in eff.items()})
    if bad:
        msg = f"evidence ranking broken on w_source x recency: {bad}"
        if cfg["evidence_ranking"]["on_violation"] == "error":
            raise SystemExit(msg)
        log.warning(msg)
    else:
        log.info("evidence ranking holds on w_source x recency")


if __name__ == "__main__":
    main()
