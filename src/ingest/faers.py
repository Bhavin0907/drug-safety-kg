"""Phase 1, step 5: FAERS report counts from openFDA (/drug/event) count queries.

Only aggregate queries are made, never case-level downloads. For each ingredient of the drug universe:
  - total reports mentioning the drug             (search=<drug>, limit=1 -> meta.results.total)
  - reports per MedDRA PT for the drug            (search=<drug>, count=patient.reaction.reactionmeddrapt.exact)
and once for the whole database:
  - total reports                                  (no search)
  - reports per PT                                 (count over all reports; PTs outside the top 1,000 are
                                                    fetched one by one with search=<PT>, limit=1)
These are the four margins of the 2x2 table, so PRR and ROR can be computed in Phase 3 (not here).

The drug is identified by identifiers first (query_route = "id"): the ingredient's UNII codes (RxNorm
MTHSPL SU rows for the IN and its PINs, plus RxNav UNII_CODE) against patient.drug.openfda.unii, OR its
single-ingredient clinical drugs (SCD) against patient.drug.openfda.rxcui. openFDA fills these fields only
from current label products, so discontinued and non-US drugs get no hits; for ingredients with zero
reports by identifier, FAERS's standardized active-substance field is searched with the RxNorm ingredient
name and its salt-form (PIN) names, exact and upper-cased (query_route = "activesubstance_name", a flagged
name match approved for this purpose). openFDA count queries cannot tie
a drug's role (suspect/concomitant) to the same array element as the search, so counts include every
report that lists the drug in any role. openFDA returns at most 1,000 terms per count query; drugs at that
limit are flagged (their rarest PTs are missing).

Responses are cached in data/raw/faers/ (resumable). Outputs (data/processed/): faers_drug_reactions,
faers_drug_totals, faers_reaction_totals, faers_meta.
"""
from __future__ import annotations

import re

import pandas as pd

from src.ingest import openfda, rxnav
from src.ingest.common import PROCESSED, RAW, get_logger, start_logging

log = get_logger("faers")
CACHE = RAW / "faers"
EP = "drug/event"
PT = "patient.reaction.reactionmeddrapt.exact"
COUNT_LIMIT = 1000


def ingredient_uniis(ings: pd.DataFrame) -> pd.Series:
    c = pd.read_csv(RAW / "rxnorm" / "rrf" / "RXNCONSO.RRF", sep="|", header=None, dtype=str, usecols=[0, 11, 12, 13])
    c.columns = ["rxcui", "sab", "tty", "code"]
    su = c[(c.sab == "MTHSPL") & (c.tty == "SU")]
    lk = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    pin = lk[lk.source_tty == "PIN"][["source_rxcui", "ingredient_rxcui"]].drop_duplicates()
    to_ing = pd.concat([pd.DataFrame({"source_rxcui": ings.ingredient_rxcui, "ingredient_rxcui": ings.ingredient_rxcui}),
                        pin], ignore_index=True)
    return su.merge(to_ing, left_on="rxcui", right_on="source_rxcui").groupby("ingredient_rxcui").code.agg(set)


def pt_total(term: str) -> tuple[int | None, str]:
    """Reports listing an exact PT. Terms with query-breaking characters (e.g. "5^NUCLEOTIDASE INCREASED")
    are rejected by openFDA (HTTP 400); for them, count exact PTs over the reports whose PT contains the
    term's words as a phrase. Every report with the exact term is in that set, so its count is exact."""
    try:
        return openfda.total(openfda.get(EP, {"search": f'{PT}:"{term}"', "limit": 1}, CACHE)), "search_total"
    except openfda.OpenFDAError as e:
        if e.status != 400:
            raise
    words = " ".join(re.findall(r"[A-Za-z0-9]+", term))
    res = openfda.get(EP, {"search": f'patient.reaction.reactionmeddrapt:"{words}"', "count": PT,
                           "limit": COUNT_LIMIT}, CACHE).get("results") or []
    hit = [int(c["count"]) for c in res if c["term"] == term]
    return (hit[0], "phrase_count") if hit else (None, "unresolved")


def main() -> None:
    d = pd.read_parquet(PROCESSED / "sider_drugs.parquet")
    d = d[d.in_drug_names & d.ingredient_rxcui.notna()]
    ings = d.drop_duplicates("ingredient_rxcui")[["ingredient_rxcui", "ingredient_name"]].sort_values("ingredient_rxcui")
    log.info("drug universe: %d SIDER drugs, %d ingredients", len(d), len(ings))

    # ---- database-wide margins ----
    allr = openfda.get(EP, {"limit": 1}, CACHE)
    last_updated, n_all = allr["meta"]["last_updated"], openfda.total(allr)
    newest = openfda.get(EP, {"sort": "receivedate:desc", "limit": 1}, CACHE)["results"][0]["receivedate"]
    oldest = openfda.get(EP, {"sort": "receivedate:asc", "limit": 1}, CACHE)["results"][0]["receivedate"]
    ts = pd.Timestamp(newest)
    quarter = f"{ts.year}Q{(ts.month - 1) // 3 + 1}"
    log.info("FAERS via openFDA: last_updated %s; %d reports; receivedate %s .. %s (latest quarter %s)",
             last_updated, n_all, oldest, newest, quarter)

    local = ingredient_uniis(ings)
    lk = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    salt_names = lk[lk.source_tty == "PIN"].groupby("ingredient_rxcui").name_raw.agg(set)
    totals, reac = [], []
    for i, r in enumerate(ings.itertuples(index=False), 1):
        uniis = sorted(local.get(r.ingredient_rxcui, set()) | set(rxnav.unii_codes(r.ingredient_rxcui)))
        scds = [rx for rx, nm in rxnav.related(r.ingredient_rxcui, "SCD") if " / " not in nm]
        parts = [f"{f}:(" + " OR ".join(f'"{x}"' for x in ids) + ")"
                 for f, ids in (("patient.drug.openfda.unii", uniis), ("patient.drug.openfda.rxcui", scds)) if ids]
        row = dict(ingredient_rxcui=r.ingredient_rxcui, ingredient_name=r.ingredient_name, query_route=None,
                   query_ids=",".join(uniis + scds) or None, n_reports=0, n_pt_terms=0, pt_truncated=False)
        search = " OR ".join(parts) if parts else None
        if search:
            row.update(query_route="id", n_reports=openfda.total(openfda.get(EP, {"search": search, "limit": 1}, CACHE)))
        if row["n_reports"] == 0:  # approved fallback: FAERS's standardized active-substance name, flagged
            names = sorted({r.ingredient_name.upper()} | {n.upper() for n in salt_names.get(r.ingredient_rxcui, set())})
            search = "patient.drug.activesubstance.activesubstancename.exact:(" + " OR ".join(
                f'"{n}"' for n in names) + ")"
            n_name = openfda.total(openfda.get(EP, {"search": search, "limit": 1}, CACHE))
            if n_name:
                row.update(query_route="activesubstance_name", query_ids="; ".join(names), n_reports=n_name)
        if row["n_reports"]:
            cnt = openfda.get(EP, {"search": search, "count": PT, "limit": COUNT_LIMIT}, CACHE).get("results") or []
            row.update(n_pt_terms=len(cnt), pt_truncated=len(cnt) >= COUNT_LIMIT)
            reac += [dict(ingredient_rxcui=r.ingredient_rxcui, pt_name=c["term"], n_reports=int(c["count"]),
                          query_route=row["query_route"]) for c in cnt]
        totals.append(row)
        if i % 100 == 0 or i == len(ings):
            log.info("drugs: %d / %d queried; %d with reports (%d by name fallback); openFDA %s", i, len(ings),
                     sum(t["n_reports"] > 0 for t in totals),
                     sum(t["query_route"] == "activesubstance_name" for t in totals), openfda.stats)

    T, R = pd.DataFrame(totals), pd.DataFrame(reac)
    # ---- per-PT totals over all reports ----
    top = openfda.get(EP, {"count": PT, "limit": COUNT_LIMIT}, CACHE)["results"]
    pt_tot = {c["term"]: int(c["count"]) for c in top}
    src = {t: "count_top1000" for t in pt_tot}
    need = sorted(set(R.pt_name) - set(pt_tot))
    log.info("distinct PTs in drug counts: %d; in the database-wide top %d: %d; fetching %d individually",
             R.pt_name.nunique(), COUNT_LIMIT, R.pt_name.nunique() - len(need), len(need))
    for i, t in enumerate(need, 1):
        pt_tot[t], src[t] = pt_total(t)
        if i % 100 == 0 or i == len(need):
            log.info("PT totals: %d / %d fetched; openFDA %s", i, len(need), openfda.stats)
    PTT = pd.DataFrame({"pt_name": list(pt_tot), "n_reports": list(pt_tot.values())}).assign(
        total_from=lambda x: x.pt_name.map(src))
    log.info("PT totals by method: %s", PTT.total_from.value_counts().to_dict())

    prov = dict(source="FAERS (openFDA drug/event)", source_date=last_updated, faers_latest_quarter=quarter)
    T.assign(**prov).to_parquet(PROCESSED / "faers_drug_totals.parquet", index=False)
    R.assign(**prov).to_parquet(PROCESSED / "faers_drug_reactions.parquet", index=False)
    PTT.assign(**prov).to_parquet(PROCESSED / "faers_reaction_totals.parquet", index=False)
    pd.DataFrame([dict(n_reports_total=n_all, last_updated=last_updated, receivedate_min=oldest,
                       receivedate_max=newest, latest_quarter=quarter)]).to_parquet(
        PROCESSED / "faers_meta.parquet", index=False)

    n = len(T)
    log.info("query route: %s", T.query_route.value_counts(dropna=False).to_dict())
    log.info("ingredients with reports by route: %s", T[T.n_reports > 0].query_route.value_counts().to_dict())
    log.info("ingredients with >=1 report: %d / %d (%.1f%%)", int((T.n_reports > 0).sum()), n,
             100 * (T.n_reports > 0).mean())
    for lo, hi in ((0, 0), (1, 9), (10, 99), (100, 999), (1000, 9999), (10000, None)):
        m = (T.n_reports >= lo) & ((T.n_reports <= hi) if hi is not None else True)
        log.info("  reports %s: %d ingredients", f"{lo}-{hi}" if hi is not None else f">={lo}", int(m.sum()))
    log.info("drugs at the %d-term count limit (truncated): %d", COUNT_LIMIT, int(T.pt_truncated.sum()))
    log.info("drug-PT rows: %d; with >=3 reports: %d", len(R), int((R.n_reports >= 3).sum()))
    cov = d.merge(T[["ingredient_rxcui", "n_reports"]], on="ingredient_rxcui")
    log.info("SIDER drugs with >=1 FAERS report: %d / %d (%.1f%%)", int((cov.n_reports > 0).sum()), len(cov),
             100 * (cov.n_reports > 0).mean())
    log.info("ingredients with 0 reports: %s", sorted(T[T.n_reports == 0].ingredient_name))


if __name__ == "__main__":
    start_logging(log)
    main()
