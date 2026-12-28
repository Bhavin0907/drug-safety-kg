"""Phase 4, step 4.1: shrinkage estimator for FAERS disproportionality (Information Component, IC025).

The ROR is unstable when a cell of the 2x2 table is small: with c (reports of the reaction with other
drugs) near zero, a handful of reports gives an extreme ratio (Phase 3, limitation 3). The Information
Component of the BCPNN shrinks the observed-to-expected ratio towards 1 when counts are small
(Bate et al. 1998; Norén, Hopstadius and Bate 2013, Stat Methods Med Res 22:57-69):

    O = a                                    observed reports of the pair
    E = n_drug * n_reaction / n_total        expected reports if drug and reaction were independent
    IC    = log2((O + 0.5) / (E + 0.5))
    IC025 = log2(Gamma^-1(0.025; shape O + 0.5, rate E + 0.5))      lower 95% credibility bound
    IC975 = log2(Gamma^-1(0.975; shape O + 0.5, rate E + 0.5))      upper 95% credibility bound

IC025 > 0 is the WHO-UMC signal criterion. All inputs are the counts already on each REPORTED_WITH edge
(a, n_drug, n_reaction, n_total), read from the graph, so the values always match the edges. IC is
defined for every edge (a >= 1), including those below the ROR's minimum of 3 reports and those with an
empty cell, because the shrinkage is what makes small counts usable. Nothing else on the edge changes:
ROR, PRR and evidence_status (which stays ROR-based) are kept as they are. Since step 4.5 the FAERS
evidence strength in confidence.py is computed from IC025; re-run confidence.py after this script.

Written to every REPORTED_WITH edge: ic_expected, ic, ic025, ic975, ic_method.
Report (log and data/processed/kg/shrinkage.json): IC025 > 0 against ROR lower bound > 1; Spearman
rank correlation of IC025 and ROR over pairs where both exist; the top 20 by IC025 and the top 20 by ROR
(same ranking as term_filter.py: computed pairs, ROR point estimate), with and without term-flagged
edges, their overlap, and the counts behind each pair.
Run after faers_evidence.py and term_filter.py. Log: logs/kg_shrinkage.log.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy.stats import gamma

from src.ingest.common import get_logger, start_logging
from src.kg.common import KG, driver, write

log = get_logger("kg_shrinkage")
METHOD = "BCPNN IC, prior 0.5 (Noren et al. 2013); 95% interval from Gamma(O + 0.5, E + 0.5) quantiles"
TOP_N = 20

READ_Q = """
MATCH (d:Drug)-[e:REPORTED_WITH]->(r:Reaction)
RETURN e.edge_id AS edge_id, d.name AS drug, r.pt_name AS reaction, e.a AS a, e.c AS c, e.n_drug AS n_drug,
       e.n_reaction AS n_reaction, e.n_total AS n_total, e.ror AS ror, e.ror_ci_low AS ror_ci_low,
       e.stats_status AS stats_status, e.evidence_status AS evidence_status, e.term_flagged AS term_flagged,
       e.term_flags AS term_flags, e.confidence AS confidence
"""
EDGE_Q = ("UNWIND $rows AS r MATCH ()-[e:REPORTED_WITH {edge_id: r.edge_id}]->() "
          "SET e.ic_expected = r.ic_expected, e.ic = r.ic, e.ic025 = r.ic025, e.ic975 = r.ic975, e.ic_method = r.ic_method")


def information_component(a, n_drug, n_reaction, n_total) -> pd.DataFrame:
    """IC with its 95% credibility interval. Inputs are array-likes of counts (a >= 0 allowed)."""
    O = np.asarray(a, dtype=float)
    E = np.asarray(n_drug, dtype=float) * np.asarray(n_reaction, dtype=float) / np.asarray(n_total, dtype=float)
    shape, rate = O + 0.5, E + 0.5
    return pd.DataFrame({
        "ic_expected": E,
        "ic": np.log2(shape / rate),
        "ic025": np.log2(gamma.ppf(0.025, shape, scale=1 / rate)),
        "ic975": np.log2(gamma.ppf(0.975, shape, scale=1 / rate)),
    })


def top(df: pd.DataFrame, by: str, n: int = TOP_N) -> pd.DataFrame:
    return df.sort_values([by, "edge_id"], ascending=[False, True]).head(n)


def describe(t: pd.DataFrame) -> dict:
    return {"median_a": float(t.a.median()), "median_c": float(t.c.median()),
            "min_a": int(t.a.min()), "max_a": int(t.a.max()),
            "c_le_5": int((t.c <= 5).sum()), "term_flagged": int(t.term_flagged.sum())}


def rows(t: pd.DataFrame, rank_other: pd.Series, other: str) -> list[dict]:
    out = []
    for i, r in enumerate(t.itertuples(), 1):
        out.append({"rank": i, "drug": r.drug, "reaction": r.reaction, "a": int(r.a), "c": int(r.c),
                    "n_drug": int(r.n_drug), "n_reaction": int(r.n_reaction), "expected": round(r.ic_expected, 3),
                    "ic": round(r.ic, 2), "ic025": round(r.ic025, 2),
                    "ror": None if pd.isna(r.ror) else round(r.ror, 1),
                    "ror_ci_low": None if pd.isna(r.ror_ci_low) else round(r.ror_ci_low, 1),
                    "evidence_status": r.evidence_status, "term_flags": list(r.term_flags or []),
                    f"rank_by_{other}": None if pd.isna(rank_other.get(r.edge_id)) else int(rank_other[r.edge_id])})
    return out


def compare(df: pd.DataFrame, label: str) -> dict:
    comp = df[df.stats_status == "computed"]
    t_ic, t_ror = top(df, "ic025"), top(comp, "ror")
    rank_ic = df.ic025.rank(ascending=False, method="min").set_axis(df.edge_id)
    rank_ror = comp.ror.rank(ascending=False, method="min").set_axis(comp.edge_id)
    both = sorted(set(t_ic.edge_id) & set(t_ror.edge_id))
    log.info("=== %s: top %d by IC025 (all edges, a >= 1) vs top %d by ROR (computed pairs, a >= 3) ===", label,
             TOP_N, TOP_N)
    log.info("overlap: %d of %d pairs", len(both), TOP_N)
    for name, t, rk, other in [("IC025", t_ic, rank_ror, "ror"), ("ROR", t_ror, rank_ic, "ic025")]:
        d = describe(t)
        log.info("top %d by %s: a median %.0f (range %d-%d); c median %.0f; c <= 5: %d; term-flagged: %d", TOP_N,
                 name, d["median_a"], d["min_a"], d["max_a"], d["median_c"], d["c_le_5"], d["term_flagged"])
        for r in rows(t, rk, other):
            log.info("  %2d. %s | %s | a=%d c=%d E=%.2f IC=%.2f IC025=%.2f ROR=%s lower=%s | rank by %s: %s %s",
                     r["rank"], r["drug"], r["reaction"], r["a"], r["c"], r["expected"], r["ic"], r["ic025"],
                     r["ror"], r["ror_ci_low"], other, r[f"rank_by_{other}"], r["term_flags"] or "")
    return {"overlap": len(both),
            "top_ic025": {"summary": describe(t_ic), "rows": rows(t_ic, rank_ror, "ror")},
            "top_ror": {"summary": describe(t_ror), "rows": rows(t_ror, rank_ic, "ic025")}}


def main() -> None:
    start_logging(log)
    with driver() as d, d.session() as s:
        df = pd.DataFrame(s.run(READ_Q).data())
        log.info("REPORTED_WITH edges read: %d", len(df))
        if df[["a", "n_drug", "n_reaction", "n_total"]].isna().any().any():
            raise SystemExit("edges without 2x2 counts")
        if df.term_flagged.isna().any():
            raise SystemExit("edges without term_flagged: run term_filter.py first")
        if (df.a < 1).any():
            raise SystemExit("REPORTED_WITH edge with a < 1")
        ic = information_component(df.a, df.n_drug, df.n_reaction, df.n_total)
        df = pd.concat([df, ic], axis=1)
        if not np.isfinite(df[["ic", "ic025", "ic975"]].to_numpy()).all():
            raise SystemExit("non-finite IC values")
        if not ((df.ic025 <= df.ic) & (df.ic <= df.ic975)).all():
            raise SystemExit("IC outside its own interval")
        out = df[["edge_id", "ic_expected", "ic", "ic025", "ic975"]].assign(ic_method=METHOD)
        write(s, EDGE_Q, out, log, "REPORTED_WITH IC", batch=20000)
        got = s.run("MATCH ()-[e:REPORTED_WITH]->() RETURN count(e) AS n, count(e.ic025) AS ic").single()
    log.info("edges %d; with ic025 %d", got["n"], got["ic"])

    report = {"method": METHOD, "edges": len(df)}
    report["ic_distribution"] = {q: round(float(df.ic025.quantile(q)), 3) for q in (0.01, 0.25, 0.5, 0.75, 0.99)}
    sig_ic = df.ic025 > 0
    comp = df[df.stats_status == "computed"]
    r_sig, i_sig = comp.ror_ci_low > 1, comp.ic025 > 0
    report["signal_counts"] = {
        "ic025_gt_0_all_edges": int(sig_ic.sum()),
        "ic025_gt_0_by_evidence_status": df[sig_ic].evidence_status.value_counts().to_dict(),
        "computed_pairs": len(comp),
        "computed_ror_low_gt_1_and_ic025_gt_0": int((r_sig & i_sig).sum()),
        "computed_ror_low_gt_1_only": int((r_sig & ~i_sig).sum()),
        "computed_ic025_gt_0_only": int((~r_sig & i_sig).sum()),
        "computed_neither": int((~r_sig & ~i_sig).sum()),
    }
    rho = float(comp.ic025.corr(comp.ror, method="spearman"))
    report["spearman_ic025_ror_computed"] = round(rho, 4)
    log.info("IC025 quantiles (1, 25, 50, 75, 99%%): %s", report["ic_distribution"])
    log.info("signal counts: %s", report["signal_counts"])
    log.info("Spearman rank correlation of IC025 and ROR over %d computed pairs: %.4f", len(comp), rho)

    report["all_edges"] = compare(df, "all edges")
    report["unflagged_edges"] = compare(df[~df.term_flagged.astype(bool)], "term-flagged edges excluded")
    (KG / "shrinkage.json").write_text(json.dumps(report, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", KG / "shrinkage.json")


if __name__ == "__main__":
    main()
