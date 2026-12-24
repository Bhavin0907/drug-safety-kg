"""Phase 3, step 3.4: FAERS disproportionality (PRR, ROR) and REPORTED_WITH edges.

2x2 table per (drug, reaction), all counts from the openFDA release 2026-10-28 (Phase 1, spelling
variants merged):
                     reaction    other reactions
    drug                a              b           n_drug     = reports listing the drug
    other drugs         c              d
                    n_reaction                     n_total    = all reports
  a = reports listing the drug and the reaction; b = n_drug - a; c = n_reaction - a;
  d = n_total - n_drug - n_reaction + a.
  PRR = [a / (a + b)] / [c / (c + d)], 95% CI exp(ln PRR +/- 1.96 sqrt(1/a - 1/(a+b) + 1/c - 1/(c+d)))
  ROR = (a d) / (b c),               95% CI exp(ln ROR +/- 1.96 sqrt(1/a + 1/b + 1/c + 1/d))
PRR and ROR are computed only when a >= MIN_REPORTS (3, the Evans et al. 2001 minimum) and b, c, d > 0;
otherwise they are null and the edge says why (stats_status). Nothing is imputed.

evidence_status names the evidence state of every pair (the last four all get evidence strength 0 in 3.5):
  significant       PRR/ROR computed and the lower 95% bound of the ROR > 1
  not_significant   computed, enough reports, lower bound of the ROR <= 1
  too_few_reports   1 <= a < MIN_REPORTS
  not_estimable     a >= MIN_REPORTS but a cell of the table is empty (in this release always c = 0:
                    every report of the term lists this drug), so the ROR is undefined
  exact_zero        a = 0 (exact pair search): no edge; the value appears only in faers_zero_pairs

Routes never mix: each drug's a and n_drug come from one query route (identifiers, or the FAERS
active-substance name for drugs without identifier matches); the script stops if a drug's pairs and
its total disagree on the route. n_reaction and n_total count all reports and do not depend on how the
drug was found.

Edges: one REPORTED_WITH per (drug, reaction) with a >= 1, carrying the raw counts, the statistics,
query_route, drug_route, pair_method, the merged spellings and the drug's truncation flag and lower-
bound coverage fraction (cover_fraction_lower; null when the list is complete, not set to 1).
Pairs with an exact count of zero (a = 0, from Phase 1's pair searches) get no edge; they are written
to faers_zero_pairs for Phase 4 as weak evidence of absence.

Outputs (data/processed/kg/): faers_pair_stats (every pair with its statistics), faers_zero_pairs.
Log: logs/kg_faers.log.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src.extract.dictionaries import norm_key
from src.ingest.common import PROCESSED, get_logger, start_logging
from src.kg.common import EVIDENCE_CLASS, FAERS, KG, delete_edges, driver, write

log = get_logger("kg_faers")
MIN_REPORTS = 3
Z = 1.959963984540054

REACTION_Q = ("UNWIND $rows AS r MERGE (n:Reaction {pt_key: r.pt_key}) "
              "SET n.in_faers = true, n.faers_pt_name = r.faers_pt_name, n.faers_total_reports = r.n_reaction, "
              "n.faers_pt_spellings = r.pt_spellings, n.pt_name = coalesce(n.pt_name, r.faers_pt_name), "
              "n.in_sider = coalesce(n.in_sider, false)")
EDGE_Q = ("UNWIND $rows AS r MATCH (a:Drug {rxcui: r._a}) MATCH (b:Reaction {pt_key: r._b}) "
          "CREATE (a)-[e:REPORTED_WITH]->(b) SET e = r, e.source_date = date(r.source_date) REMOVE e._a, e._b")


def stats(df: pd.DataFrame) -> pd.DataFrame:
    a, nd, nr, N = (df[c].astype(float) for c in ["a", "n_drug", "n_reaction", "n_total"])
    b, c = nd - a, nr - a
    d = N - nd - nr + a
    ok = (a >= MIN_REPORTS) & (b > 0) & (c > 0) & (d > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        prr = (a / (a + b)) / (c / (c + d))
        se_prr = np.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
        ror = (a * d) / (b * c)
        se_ror = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    out = df.assign(b=b.astype("int64"), c=c.astype("int64"), d=d.astype("int64"))
    for name, v in {"prr": prr, "prr_ci_low": np.exp(np.log(prr) - Z * se_prr),
                    "prr_ci_high": np.exp(np.log(prr) + Z * se_prr), "ror": ror,
                    "ror_ci_low": np.exp(np.log(ror) - Z * se_ror), "ror_ci_high": np.exp(np.log(ror) + Z * se_ror)}.items():
        out[name] = np.where(ok, v, np.nan)
    out["stats_status"] = np.select([a < MIN_REPORTS, ~ok], ["below_min_reports", "zero_cell"], "computed")
    out["min_reports"] = MIN_REPORTS
    lo = out.ror_ci_low
    out["evidence_status"] = np.select(
        [a < MIN_REPORTS, ~ok, lo > 1], ["too_few_reports", "not_estimable", "significant"], "not_significant")
    out["empty_cells"] = [",".join(n for n, v in zip("bcd", t) if v <= 0) or None
                          for t in zip(b, c, d)]
    return out


def main() -> None:
    start_logging(log)
    rmap = pd.read_parquet(KG / "rxcui_map.parquet").set_index("rxcui_as_given").rxcui.to_dict()
    to_c = lambda x: rmap.get(str(x), str(x))
    D = set(pd.read_parquet(KG / "drug_nodes.parquet").rxcui)
    pr = pd.read_parquet(PROCESSED / "faers_drug_reactions.parquet")
    dt = pd.read_parquet(PROCESSED / "faers_drug_totals.parquet")
    rt = pd.read_parquet(PROCESSED / "faers_reaction_totals.parquet")
    N = int(pd.read_parquet(PROCESSED / "faers_meta.parquet").n_reports_total.iloc[0])
    log.info("FAERS release %s: %d reports; pair rows %d; drug totals %d; reaction totals %d", FAERS["source_date"],
             N, len(pr), len(dt), len(rt))

    pr["rxcui"] = pr.ingredient_rxcui.astype(str).map(to_c)
    dt["rxcui"] = dt.ingredient_rxcui.astype(str).map(to_c)
    dt = dt.sort_values("n_reports", ascending=False).drop_duplicates("rxcui")  # merged drugs: the row with reports
    if not set(pr.rxcui) <= D:
        raise SystemExit("FAERS pairs for drugs outside the universe")
    if pr.duplicated(["rxcui", "pt_name"]).any():
        raise SystemExit("duplicate (drug, term) rows after merging split pairs; decide how to combine")
    routes = pr.groupby("rxcui").drug_route.unique()
    if (routes.map(len) > 1).any():
        raise SystemExit("a drug has pairs from more than one route")
    tot_route = dt.set_index("rxcui").query_route
    bad = [r for r, v in routes.items() if tot_route.get(r) != v[0]]
    if bad:
        raise SystemExit(f"pair route and total route disagree for {len(bad)} drugs, e.g. {bad[:5]}")
    log.info("routes: every drug's pairs and total come from one route (%s drugs by identifier, %s by name)",
             int((tot_route[routes.index] == "id").sum()), int((tot_route[routes.index] == "activesubstance_name").sum()))

    rt["pt_key"] = rt.pt_name.map(norm_key)
    if rt.pt_key.duplicated().any():
        raise SystemExit(f"reaction totals collide on pt_key: {rt[rt.pt_key.duplicated(keep=False)].pt_name.tolist()}")
    pr["pt_key"] = pr.pt_name.map(norm_key)
    x = (pr.merge(dt[["rxcui", "n_reports", "pt_truncated", "cover_fraction_lower", "cover_method"]]
                  .rename(columns={"n_reports": "n_drug"}), on="rxcui", how="left")
           .merge(rt[["pt_key", "n_reports"]].rename(columns={"n_reports": "n_reaction"}), on="pt_key", how="left"))
    if x.n_drug.isna().any() or x.n_reaction.isna().any():
        raise SystemExit("pairs without a drug or reaction total")
    x = x.rename(columns={"n_reports": "a"}).assign(n_total=N)
    viol = x[(x.a > x.n_drug) | (x.a > x.n_reaction)]
    log.info("pairs with a > n_drug or a > n_reaction: %d", len(viol))
    if len(viol):
        raise SystemExit("inconsistent counts; see log")

    zero = x[x.a == 0].assign(evidence_status="exact_zero")
    zero[["rxcui", "ingredient_rxcui", "pt_name", "pt_key", "n_drug", "n_reaction", "n_total", "drug_route",
          "query_route", "pair_method", "source", "source_date", "evidence_status"]].to_parquet(KG / "faers_zero_pairs.parquet", index=False)
    log.info("exact-zero pairs written to faers_zero_pairs (no edge): %d (%d drugs, %d terms)", len(zero),
             zero.rxcui.nunique(), zero.pt_key.nunique())
    e = stats(x[x.a >= 1].copy())
    e.to_parquet(KG / "faers_pair_stats.parquet", index=False)
    st = e.stats_status.value_counts().to_dict()
    comp = e[e.stats_status == "computed"]
    log.info("pairs with a >= 1: %d; stats_status %s", len(e), st)
    log.info("computed pairs: PRR median %.2f; ROR median %.2f; ROR lower 95%% bound > 1: %d (%.1f%%); PRR >= 2 with "
             "a >= 3 (Evans criterion, without chi-square): %d", comp.prr.median(), comp.ror.median(),
             int((comp.ror_ci_low > 1).sum()), 100 * (comp.ror_ci_low > 1).mean(), int((comp.prr >= 2).sum()))
    log.info("evidence_status: %s; empty cells among not_estimable: %s", e.evidence_status.value_counts().to_dict(),
             e[e.evidence_status == "not_estimable"].empty_cells.value_counts().to_dict())
    log.info("by drug route: %s", e.groupby("drug_route").stats_status.value_counts().unstack(fill_value=0).to_dict("index"))

    reac = (e.groupby("pt_key").agg(faers_pt_name=("pt_name", "first")).reset_index()
            .merge(rt[["pt_key", "n_reports", "pt_spellings"]].rename(columns={"n_reports": "n_reaction"}), on="pt_key"))
    reac["pt_spellings"] = reac.pt_spellings.map(list)
    edges = e.assign(_a=e.rxcui, _b=e.pt_key, edge_id="FAERS:REPORTED_WITH:" + e.rxcui + ":" + e.pt_key,
                     source=FAERS["source"], source_version=FAERS["source_version"], source_date=FAERS["source_date"],
                     source_date_basis=FAERS["source_date_basis"], evidence_class=EVIDENCE_CLASS["FAERS"],
                     extraction_method="count_query", pt_spellings=e.pt_spellings.map(list),
                     n_reports_by_spelling=e.n_reports_by_spelling.map(lambda v: [int(i) for i in v]),
                     source_ref="openFDA drug/event count queries, release " + FAERS["source_date"] + "; route "
                     + e.query_route)
    edges = edges[["_a", "_b", "edge_id", "source", "source_version", "source_date", "source_date_basis",
                   "evidence_class", "extraction_method", "source_ref", "a", "b", "c", "d", "n_drug", "n_reaction",
                   "n_total", "prr", "prr_ci_low", "prr_ci_high", "ror", "ror_ci_low", "ror_ci_high", "stats_status",
                   "min_reports", "evidence_status", "empty_cells", "drug_route", "query_route", "pair_method", "pt_truncated", "cover_fraction_lower",
                   "cover_method", "pt_spellings", "n_reports_by_spelling", "faers_latest_quarter"]]
    with driver() as d, d.session() as s:
        write(s, REACTION_Q, reac, log, "Reaction nodes (FAERS)")
        delete_edges(s, "REPORTED_WITH", FAERS["source"], log)
        n = write(s, EDGE_Q, edges, log, "REPORTED_WITH", batch=10000)
        got = s.run("MATCH ()-[e:REPORTED_WITH]->() RETURN count(e) AS n").single()["n"]
        nr = s.run("MATCH (n:Reaction) RETURN count(n) AS n, sum(CASE WHEN n.in_sider THEN 1 ELSE 0 END) AS s, "
                   "sum(CASE WHEN n.in_faers THEN 1 ELSE 0 END) AS f").single()
    log.info("REPORTED_WITH: %d written, %d in graph; Reaction nodes %d (SIDER %d, FAERS %d)", n, got, nr["n"],
             nr["s"], nr["f"])


if __name__ == "__main__":
    main()
