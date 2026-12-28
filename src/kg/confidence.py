"""Phase 3, step 3.5: edge confidence c(e) = w_source x evidence_strength x recency.

Phase 4, step 4.5: FAERS evidence strength comes from IC025 (config: evidence_strength.FAERS.function);
the Phase 3 ROR rule stays selectable. Run after shrinkage.py.

Parameters come only from config/confidence.yaml (provisional until Phase 4). For every relationship,
the script reads the source's own evidence fields from the graph, computes the three components and
writes them back as separate properties, with their product:
  w_source, evidence_strength, evidence_rule (which rule produced evidence_strength), recency,
  confidence, confidence_params (the config version).
Nothing is reloaded; re-running after editing the config replaces these six properties only.
The script stops if an edge's source has no w_source in the config.

Log: logs/kg_confidence.log (progress after every batch; per type and source: component distributions).
"""
from __future__ import annotations

from datetime import date

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg.common import driver, write

log = get_logger("kg_confidence")
CONFIG = REPO_ROOT / "config" / "confidence.yaml"
READ = {
    "REPORTED_WITH": "e.ror_ci_low AS ror_ci_low, e.stats_status AS stats_status, e.ic025 AS ic025",
    "INTERACTS_WITH": "e.ddi_risk AS ddi_risk",
    "TARGETS": "e.is_moa AS is_moa, e.has_measured_value AS has_measured_value",
    "CAUSES": "e.freq_desc AS freq_desc, e.freq_lower AS freq_lower, e.freq_upper AS freq_upper, "
              "e.placebo_freq_lower AS placebo_freq_lower, e.placebo_freq_upper AS placebo_freq_upper",
}
TYPES = ["CAUSES", "REPORTED_WITH", "INDICATED_FOR", "CONTRAINDICATED_IN", "TARGETS", "IN_CLASS", "INTERACTS_WITH"]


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
    if rel == "CAUSES" and src == "SIDER":
        cfg = es["SIDER_CAUSES"]
        rule = df.apply(sider_rule, axis=1)
        return rule.map(cfg), rule
    return pd.Series(es["default"], index=df.index), pd.Series("default", index=df.index)


def main() -> None:
    start_logging(log)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    ref = date.fromisoformat(cfg["recency"]["reference_date"])
    hl, floor = cfg["recency"]["half_life_years"], cfg["recency"]["floor"]
    log.info("config %s: w_source %s; recency half-life %s y, floor %s, reference %s", cfg["version"],
             cfg["w_source"], hl, floor, ref)
    with driver() as d, d.session() as s:
        for rel in TYPES:
            for src in [r["s"] for r in s.run(f"MATCH ()-[e:{rel}]->() RETURN DISTINCT e.source AS s")]:
                if src not in cfg["w_source"]:
                    raise SystemExit(f"no w_source for source {src!r} in {CONFIG}")
                extra = (", " + READ[rel]) if rel in READ else ""
                df = pd.DataFrame(s.run(f"MATCH ()-[e:{rel}]->() WHERE e.source = $src "
                                        f"RETURN e.edge_id AS edge_id, toString(e.source_date) AS source_date{extra}",
                                        src=src).data())
                age = df.source_date.map(lambda x: (ref - date.fromisoformat(x)).days / 365.25)
                df["recency"] = np.maximum(floor, 0.5 ** (age / hl))
                df["w_source"] = float(cfg["w_source"][src])
                df["evidence_strength"], df["evidence_rule"] = evidence(rel, src, df, cfg["evidence_strength"])
                if df.evidence_strength.isna().any():
                    raise SystemExit(f"{rel} {src}: evidence_strength missing for some edges")
                df["confidence"] = df.w_source * df.evidence_strength * df.recency
                df["confidence_params"] = cfg["version"]
                q = (f"UNWIND $rows AS r MATCH ()-[e:{rel} {{edge_id: r.edge_id}}]->() "
                     "SET e.w_source = r.w_source, e.evidence_strength = r.evidence_strength, "
                     "e.evidence_rule = r.evidence_rule, e.recency = r.recency, e.confidence = r.confidence, "
                     "e.confidence_params = r.confidence_params")
                write(s, q, df[["edge_id", "w_source", "evidence_strength", "evidence_rule", "recency", "confidence",
                                "confidence_params"]], log, f"{rel} {src}", batch=10000)
                c = df.confidence
                log.info("%s from %s: %d edges; recency %.3f (age %.2f y); evidence rules %s; confidence median "
                         "%.3f, p10 %.3f, p90 %.3f, min %.3f, max %.3f", rel, src, len(df), df.recency.iloc[0],
                         age.iloc[0], df.evidence_rule.value_counts().head(8).to_dict(), c.median(), c.quantile(.1),
                         c.quantile(.9), c.min(), c.max())
        left = s.run("MATCH ()-[e]->() WHERE e.confidence IS NULL RETURN count(e) AS n").single()["n"]
    log.info("edges without confidence after the run: %d", left)


if __name__ == "__main__":
    main()
