"""Phase 1, step 4: one current FDA label per drug from openFDA (/drug/label).

Drug universe: the ingredients of the 1,321 mapped SIDER drugs (sider_drugs, in_drug_names). Each
ingredient is looked up by three identifier routes, in order, and the first that yields a
single-ingredient label wins:

  1. rxcui  - the ingredient's single-ingredient clinical drugs (SCD, via RxNav) against openfda.rxcui
  2. unii   - the ingredient's UNII codes (RxNorm MTHSPL SU rows for the IN and its PINs, plus RxNav
              UNII_CODE) against openfda.unii
  3. name   - the ingredient name against openfda.generic_name; accepted only if a label generic name,
              after removing salt words, equals the ingredient name exactly

"Current label" = the most recent effective_time among matching labels. Prescription labels are
searched first; OTC and other product types only if no prescription label exists. If no
single-ingredient label exists at all, the newest combination-product label found by the rxcui or unii
route is taken, flagged is_combination with its substances listed (its sections describe the product). A label counts as
single-ingredient when its openfda block lists exactly one UNII (else one substance name, else generic
names without " AND ").

Raw openFDA responses are cached in data/raw/fda_labels/. Outputs (data/processed/):
  fda_labels.parquet       one row per ingredient with a label: provenance, route, sections
  fda_label_drugs.parquet  one row per SIDER drug: which label (if any) covers it
"""
from __future__ import annotations

import pandas as pd

from src.ingest import openfda, rxnav
from src.ingest.common import PROCESSED, RAW, get_logger, norm_name, start_logging, strip_salt

log = get_logger("fda_labels")
CACHE = RAW / "fda_labels"
SECTIONS = ["boxed_warning", "contraindications", "warnings_and_cautions", "drug_interactions",
            "adverse_reactions", "mechanism_of_action"]
LEGACY = ["warnings", "precautions"]  # pre-2006 (non-PLR) labels carry these instead of warnings_and_cautions
RX = 'openfda.product_type:"HUMAN PRESCRIPTION DRUG"'
MAX_PAGES = 10  # labels inspected per query (one label per request, newest first)
OR_CHUNK = 30   # identifiers per OR query


def single_ingredient(lab: dict) -> bool:
    o = lab.get("openfda") or {}
    if o.get("unii"):
        return len(o["unii"]) == 1
    if o.get("substance_name"):
        return len(o["substance_name"]) == 1
    names = o.get("generic_name") or []  # some labels carry neither UNII nor substance name
    return bool(names) and not any(" AND " in g.upper() for g in names)


def first_single(search: str, accept=lambda lab: True, combo: bool = False) -> dict | None:
    """Newest label matching search (and accept), inspecting up to MAX_PAGES; single-ingredient
    labels only unless combo (the combination fallback)."""
    for skip in range(MAX_PAGES):
        d = openfda.get("drug/label", {"search": search, "sort": "effective_time:desc", "limit": 1,
                                       "skip": skip}, CACHE)
        if not d.get("results"):
            return None
        lab = d["results"][0]
        if (combo or single_ingredient(lab)) and accept(lab):
            return lab
        if skip + 1 >= openfda.total(d):
            return None
    return None


def or_query(field: str, values: list[str]) -> list[str]:
    vals = sorted(values)
    return [f"{field}:(" + " OR ".join(f'"{v}"' for v in vals[i:i + OR_CHUNK]) + ")"
            for i in range(0, len(vals), OR_CHUNK)]


def find_label(ing: str, name: str, scds: list[str], uniis: list[str], rx_only: bool, combo: bool = False):
    """(label, route, matched identifiers) or None. With combo, scds should include combination SCDs and
    any label naming the drug is accepted (identifier routes only)."""
    pre = f"{RX} AND " if rx_only else ""
    best = None
    for q in or_query("openfda.rxcui", scds):  # newest across all chunks
        lab = first_single(pre + q, combo=combo)
        if lab and (best is None or lab.get("effective_time", "") > best.get("effective_time", "")):
            best = lab
    if best:
        hit = sorted(set(best["openfda"].get("rxcui") or []) & set(scds))
        return best, "rxcui", ",".join(hit)
    for q in or_query("openfda.unii", uniis):
        lab = first_single(pre + q, lambda lab: bool(set(lab["openfda"].get("unii") or []) & set(uniis)), combo)
        if lab and (best is None or lab.get("effective_time", "") > best.get("effective_time", "")):
            best = lab
    if best:
        return best, "unii", ",".join(sorted(set(best["openfda"]["unii"]) & set(uniis)))
    if combo:
        return None
    want = norm_name(name)

    def name_ok(lab: dict) -> bool:
        o = lab.get("openfda") or {}
        return any(strip_salt(norm_name(g)) == want or norm_name(g) == want
                   for g in (o.get("generic_name") or []) + (o.get("substance_name") or []))
    for field in ("openfda.generic_name", "openfda.substance_name"):
        lab = first_single(pre + f'{field}:"{name}"', name_ok)
        if lab:
            return lab, "name", name
    return None


def main() -> None:
    d = pd.read_parquet(PROCESSED / "sider_drugs.parquet")
    d = d[d.in_drug_names & d.ingredient_rxcui.notna()]
    ings = d.drop_duplicates("ingredient_rxcui")[["ingredient_rxcui", "ingredient_name"]].sort_values("ingredient_rxcui")
    log.info("drug universe: %d SIDER drugs, %d ingredients", len(d), len(ings))

    # UNIIs per ingredient: RxNorm MTHSPL SU rows on the IN or its PINs
    c = pd.read_csv(RAW / "rxnorm" / "rrf" / "RXNCONSO.RRF", sep="|", header=None, dtype=str, usecols=[0, 11, 12, 13])
    c.columns = ["rxcui", "sab", "tty", "code"]
    su = c[(c.sab == "MTHSPL") & (c.tty == "SU")]
    lk = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    pin = lk[lk.source_tty == "PIN"][["source_rxcui", "ingredient_rxcui"]].drop_duplicates()
    to_ing = pd.concat([pd.DataFrame({"source_rxcui": ings.ingredient_rxcui, "ingredient_rxcui": ings.ingredient_rxcui}),
                        pin], ignore_index=True)
    local_unii = su.merge(to_ing, left_on="rxcui", right_on="source_rxcui").groupby("ingredient_rxcui").code.agg(set)

    rows, n = [], len(ings)
    for i, r in enumerate(ings.itertuples(index=False), 1):
        all_scds = [rx for rx, nm in rxnav.related(r.ingredient_rxcui, "SCD")]
        scds = [rx for rx, nm in rxnav.related(r.ingredient_rxcui, "SCD") if " / " not in nm]
        uniis = sorted(local_unii.get(r.ingredient_rxcui, set()) | set(rxnav.unii_codes(r.ingredient_rxcui)))
        found = None
        # single-ingredient labels first (prescription, then any); combination labels only as a fallback
        for combo, rx_only in ((False, True), (False, False), (True, True), (True, False)):
            found = find_label(r.ingredient_rxcui, r.ingredient_name, all_scds if combo else scds, uniis,
                               rx_only, combo)
            if found:
                break
        row = dict(ingredient_rxcui=r.ingredient_rxcui, ingredient_name=r.ingredient_name, n_scd=len(scds),
                   n_unii=len(uniis), found_by=None)
        if found:
            lab, route, matched = found
            o = lab.get("openfda") or {}
            row.update(found_by=route, matched_ids=matched, rx_label=rx_only, set_id=lab.get("set_id"),
                       spl_id=lab.get("id"), version=lab.get("version"), effective_time=lab.get("effective_time"),
                       product_type=";".join(o.get("product_type") or []),
                       generic_name=";".join(o.get("generic_name") or []),
                       brand_name=";".join(o.get("brand_name") or []),
                       manufacturer=";".join(o.get("manufacturer_name") or []),
                       label_rxcuis=",".join(o.get("rxcui") or []), label_uniis=",".join(o.get("unii") or []),
                       is_plr="warnings_and_cautions" in lab, is_combination=not single_ingredient(lab),
                       label_substances=";".join(o.get("substance_name") or o.get("generic_name") or []),
                       **{s: "\n".join(lab[s]) if s in lab else None for s in SECTIONS + LEGACY})
        rows.append(row)
        if i % 100 == 0 or i == n:
            got = sum(x["found_by"] is not None for x in rows)
            log.info("labels: %d / %d ingredients searched, %d with a label; openFDA %s", i, n, got, openfda.stats)

    lab = pd.DataFrame(rows)
    found = lab[lab.found_by.notna()].copy()
    found = found.assign(source="FDA label (openFDA drug/label)",
                         source_date=pd.to_datetime(found.effective_time, format="%Y%m%d").dt.date.astype(str),
                         source_ref=found.set_id, evidence_strength="regulatory_label")
    for s in SECTIONS + LEGACY:
        found[f"has_{s}"] = found[s].notna()
    found.to_parquet(PROCESSED / "fda_labels.parquet", index=False)

    drugs = d[["stitch_id", "sider_name", "ingredient_rxcui", "ingredient_name"]].merge(
        found[["ingredient_rxcui", "set_id", "version", "effective_time", "found_by", "rx_label"]],
        on="ingredient_rxcui", how="left")
    drugs.to_parquet(PROCESSED / "fda_label_drugs.parquet", index=False)

    n_ing, n_drug = len(found), int(drugs.set_id.notna().sum())
    log.info("ingredients with a label: %d / %d (%.1f%%); SIDER drugs covered: %d / %d (%.1f%%)", n_ing, len(ings),
             100 * n_ing / len(ings), n_drug, len(drugs), 100 * n_drug / len(drugs))
    log.info("by route: %s", found.found_by.value_counts().to_dict())
    log.info("combination-product labels (fallback): %d: %s", int(found.is_combination.sum()),
             sorted(found[found.is_combination].ingredient_name))
    rx = found.rx_label.astype(bool)
    log.info("prescription labels: %d, other product types: %d", int(rx.sum()), int((~rx).sum()))
    log.info("PLR-format labels (warnings_and_cautions present): %d", int(found.is_plr.sum()))
    for s in SECTIONS + LEGACY:
        log.info("  section %-22s present in %4d / %d labels", s, int(found[f"has_{s}"].sum()), n_ing)
    log.info("effective_time range: %s .. %s", found.effective_time.min(), found.effective_time.max())
    pres = d.drop_duplicates("ingredient_rxcui").set_index("ingredient_rxcui").in_prescribable
    miss = lab[lab.found_by.isna()]
    log.info("ingredients without a label: %d (in Prescribable: %d)", len(miss),
             int(pres.reindex(miss.ingredient_rxcui).fillna(False).astype(bool).sum()))
    log.info("ingredients without a label: %s", sorted(miss.ingredient_name))


if __name__ == "__main__":
    start_logging(log)
    main()
