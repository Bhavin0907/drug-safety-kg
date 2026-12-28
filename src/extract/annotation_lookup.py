"""Phase 2, step 2.2b: normalisation lookup for annotators (guidelines section 7).

Two uses:
  python -m src.extract.annotation_lookup build
      writes data/processed/annotation/lookup_sheet.csv: one row per (type, norm_id, name) for
      DRUG (RxNorm ingredients and their names, brand names and salts, including the names
      outside the Prescribable subset from the step 2.2 dictionary, marked
      outside_prescribable = True: withdrawn and non-US drugs such as indinavir or Coumadin),
      DRUG_CLASS (DrugCentral
      pharmacologic classes and DDI classes), TARGET (DrugCentral targets and gene symbols) and
      CONDITION (DrugCentral indication/contraindication concepts). Open it in Excel and filter.
  python -m src.extract.annotation_lookup search REACTION "liver enzymes increased"
      prints ten identifiers for a phrase: exact match, then names containing every word typed
      (shortest first), then the closest by rapidfuzz WRatio. Works for every type. String
      matching does not know synonyms: also try other words ("hepatic" for "liver").

Reactions are deliberately not in the sheet: CLAUDE.md forbids writing out a standalone MedDRA term
list. Reaction preferred terms (FAERS and SIDER terms, as in Phase 1) are read from the processed
tables into memory by the search command only.

Identifier formats written into norm_id:
  rxcui:<RxCUI>                 DRUG (ingredient level)
  dc_class:<source>:<code>      DRUG_CLASS, DrugCentral pharmacologic class (FDA EPC/MoA/PE/CS, MeSH, ChEBI)
  dc_ddiclass:<id>              DRUG_CLASS, DrugCentral DDI class (e.g. "CYP3A4 Inhibitors")
  dc_target:<target_id>         TARGET
  dc_concept:<concept_id>       CONDITION
  pt:<preferred term>           REACTION, and CONDITION when no DrugCentral concept fits
  NONE                          nothing fits (write the closest candidate in the note)
"""
from __future__ import annotations

import sys
from functools import lru_cache

import pandas as pd
from rapidfuzz import fuzz, process

from src.ingest.common import PROCESSED, get_logger, start_logging

log = get_logger("annotation_lookup")
OUT = PROCESSED / "annotation"
COLS = ["type", "norm_id", "preferred_name", "name", "detail", "outside_prescribable"]
CHECK = ["indinavir", "saquinavir", "Coumadin"]  # names labels use that the Prescribable subset lacks


def drugs() -> pd.DataFrame:
    ing = pd.read_parquet(PROCESSED / "rxnorm_ingredients.parquet")
    names = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    a = pd.DataFrame({"norm_id": "rxcui:" + ing.rxcui.astype(str), "preferred_name": ing.name,
                      "name": ing.name, "detail": "RxNorm ingredient"})
    names = names[names.n_ingredients == 1]
    b = pd.DataFrame({"norm_id": "rxcui:" + names.ingredient_rxcui.astype(str),
                      "preferred_name": names.ingredient_name, "name": names.name_raw,
                      "detail": "RxNorm " + names.source_tty.astype(str)})
    # names outside the Prescribable subset (step 2.2 dictionary, precedence applied), single ingredient only,
    # like the Prescribable names above; combinations have no single identifier
    d = pd.read_parquet(PROCESSED / "dict_drugs.parquet")
    d = d[d.outside_prescribable]
    multi = d.norm_ids.map(len) > 1
    log.info("drug names outside the Prescribable subset: %d single-ingredient kept, %d combinations left out",
             int((~multi).sum()), int(multi.sum()))
    d = d[~multi]
    c = pd.DataFrame({"norm_id": d.norm_ids.str[0], "preferred_name": d.norm_name, "name": d.surface,
                      "detail": "RxNorm " + d.sources.map(lambda v: "+".join(x.split(":")[1] for x in v))
                      + ", outside Prescribable subset", "outside_prescribable": True})
    return pd.concat([a.assign(outside_prescribable=False), b.assign(outside_prescribable=False), c]).assign(type="DRUG")


def classes() -> pd.DataFrame:
    pc = pd.read_parquet(PROCESSED / "drugcentral_pharma_class.parquet")
    code = pc.class_code.fillna(pc.name)
    a = pd.DataFrame({"norm_id": "dc_class:" + pc.class_source + ":" + code.astype(str),
                      "preferred_name": pc.name, "name": pc.name,
                      "detail": pc.class_source + " " + pc.type})
    dc = pd.read_parquet(PROCESSED / "drugcentral_drug_class.parquet")
    b = pd.DataFrame({"norm_id": "dc_ddiclass:" + dc.drug_class_id.astype(str),
                      "preferred_name": dc.class_name, "name": dc.class_name,
                      "detail": "DrugCentral DDI class (" + dc.class_source.astype(str) + ")"})
    return pd.concat([a, b]).assign(type="DRUG_CLASS", outside_prescribable=False)


def targets() -> pd.DataFrame:
    t = pd.read_parquet(PROCESSED / "drugcentral_targets.parquet")
    nid = "dc_target:" + t.target_id.astype(str)
    detail = t.target_class.fillna("") + " " + t.organism.fillna("")
    a = pd.DataFrame({"norm_id": nid, "preferred_name": t.target_name, "name": t.target_name,
                      "detail": detail})
    g = t[t.gene.notna()].assign(gene=lambda d: d.gene.str.split("|")).explode("gene")
    b = pd.DataFrame({"norm_id": "dc_target:" + g.target_id.astype(str),
                      "preferred_name": g.target_name, "name": g.gene,
                      "detail": "gene; " + g.target_class.fillna("") + " " + g.organism.fillna("")})
    return pd.concat([a, b]).assign(type="TARGET", outside_prescribable=False)


def conditions() -> pd.DataFrame:
    i = pd.read_parquet(PROCESSED / "drugcentral_indications.parquet")
    nid = "dc_concept:" + i.concept_id.astype(str)
    a = pd.DataFrame({"norm_id": nid, "preferred_name": i.concept_name, "name": i.concept_name,
                      "detail": "DrugCentral " + i.relationship_name})
    s = i[i.snomed_full_name.notna()]
    b = pd.DataFrame({"norm_id": "dc_concept:" + s.concept_id.astype(str),
                      "preferred_name": s.concept_name, "name": s.snomed_full_name,
                      "detail": "SNOMED name"})
    return pd.concat([a, b]).assign(type="CONDITION", outside_prescribable=False)


def reactions() -> pd.DataFrame:
    """In memory only; never written to disk. FAERS writes terms in capitals and SIDER in mixed
    case: one row per term ignoring case, shown in SIDER's form when SIDER has it."""
    faers = pd.read_parquet(PROCESSED / "faers_reaction_totals.parquet").pt_name.dropna()
    sider = pd.read_parquet(PROCESSED / "sider_side_effects.parquet").pt_name.dropna()
    form = {t.lower(): t for t in faers}
    form.update({t.lower(): t for t in sider})
    terms = sorted(form.values(), key=str.lower)
    return pd.DataFrame({"type": "REACTION", "norm_id": ["pt:" + t for t in terms],
                         "preferred_name": terms, "name": terms, "detail": "FAERS/SIDER term",
                         "outside_prescribable": False})


@lru_cache(maxsize=1)
def sheet() -> pd.DataFrame:
    df = pd.concat([drugs(), classes(), targets(), conditions()])[COLS]
    df = df[df.name.notna() & (df.name.astype(str).str.strip() != "")]
    # one row per name; for the same (type, norm_id, name), keep the first detail
    df = df.drop_duplicates(["type", "norm_id", "name"])
    return df.sort_values(["type", "preferred_name", "name"]).reset_index(drop=True)


def build() -> None:
    start_logging(log)
    OUT.mkdir(parents=True, exist_ok=True)
    df = sheet()
    df.to_csv(OUT / "lookup_sheet.csv", index=False, encoding="utf-8-sig")
    log.info("lookup sheet rows by type: %s", df.type.value_counts().to_dict())
    log.info("distinct identifiers by type: %s", df.groupby("type").norm_id.nunique().to_dict())
    dr = df[df.type == "DRUG"]
    op = dr[dr.outside_prescribable]
    log.info("DRUG rows outside the Prescribable subset: %d (%d identifiers, %d of them not among the Prescribable "
             "identifiers)", len(op), op.norm_id.nunique(), len(set(op.norm_id) - set(dr[~dr.outside_prescribable].norm_id)))
    for n in CHECK:
        hit = search("DRUG", n, k=1)
        log.info("check %r -> %s", n, hit[["norm_id", "preferred_name", "name", "how"]].to_dict("records"))
    log.info("wrote %s", OUT / "lookup_sheet.csv")


def search(kind: str, phrase: str, k: int = 10) -> pd.DataFrame:
    kind = kind.upper()
    df = reactions() if kind == "REACTION" else sheet()
    if kind == "CONDITION":  # conditions fall back to preferred terms (guidelines 7)
        df = pd.concat([df[df.type == "CONDITION"], reactions()])
    elif kind != "REACTION":
        df = df[df.type == kind]
    if df.empty:
        raise SystemExit(f"unknown type {kind}; use DRUG, DRUG_CLASS, TARGET, REACTION, CONDITION")
    names = df.name.astype(str).str.lower()
    words = phrase.lower().split()
    # 1) names containing every word typed (shortest first), 2) closest by rapidfuzz WRatio
    has_all = names.map(lambda n: all(w in n for w in words))
    contains = df[has_all.values].assign(score=100, how="contains",
                                         _len=names[has_all].str.len().values)
    contains = contains.sort_values("_len").drop(columns="_len")
    hits = process.extract(phrase.lower(), names.tolist(), scorer=fuzz.WRatio, limit=k * 3)
    fuzzy = df.iloc[[h[2] for h in hits]].assign(score=[round(h[1]) for h in hits], how="fuzzy")
    exact = df[(names == phrase.lower()).values].assign(score=100, how="exact")
    rows = pd.concat([exact, contains.head(k), fuzzy]).drop_duplicates("norm_id").head(k)
    return rows[["norm_id", "preferred_name", "name", "how", "score", "detail", "outside_prescribable"]]


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "build":
        build()
    elif len(sys.argv) >= 4 and sys.argv[1] == "search":
        with pd.option_context("display.width", 200, "display.max_colwidth", 60):
            print(search(sys.argv[2], " ".join(sys.argv[3:])).to_string(index=False))
    else:
        print(__doc__)
