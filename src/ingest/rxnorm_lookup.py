"""Phase 1, step 1: RxNorm name -> ingredient RxCUI lookup.

Every drug name variant (ingredient, precise ingredient / salt, brand,
multi-ingredient, synonym, SPL substance name) is resolved to the
ingredient-level (TTY=IN) RxCUI(s) it contains. Later steps use this table to
put SIDER, DrugCentral, FDA label and FAERS drugs on the same Drug node.

Inputs  (data/raw/rxnorm/rrf/): RXNCONSO.RRF, RXNREL.RRF
Outputs (data/processed/):
  rxnorm_ingredients.parquet   one row per IN concept: rxcui, name
  rxnorm_name_lookup.parquet   one row per (name_norm, ingredient_rxcui)

Usage (from repo root):
    .venv\\Scripts\\python.exe -m src.ingest.rxnorm_lookup
"""

from __future__ import annotations

import pandas as pd

from src.ingest.common import PROCESSED, RAW, get_logger, start_logging, norm_name

RRF = RAW / "rxnorm" / "rrf"
log = get_logger("rxnorm_lookup")

CONSO_COLS = ["RXCUI", "LAT", "TS", "LUI", "STT", "SUI", "ISPREF", "RXAUI", "SAUI",
              "SCUI", "SDUI", "SAB", "TTY", "CODE", "STR", "SRL", "SUPPRESS", "CVF"]
REL_COLS = ["RXCUI1", "RXAUI1", "STYPE1", "REL", "RXCUI2", "RXAUI2", "STYPE2", "RELA",
            "RUI", "SRUI", "SAB", "SL", "DIR", "RG", "SUPPRESS", "CVF"]

# Concept types that represent a drug "name" we want to resolve, most specific first.
CONCEPT_TTYS = ["IN", "PIN", "MIN", "BN"]
# Relations used to walk to the ingredient. In RRF a row reads
# "RXCUI2 <RELA> RXCUI1", so subject = RXCUI2, object = RXCUI1.
# Expected (subject TTY, object TTY) for each relation, checked at run time.
WALK_RELAS = {
    # PIN -> IN is "form_of" (e.g. atorvastatin calcium form_of atorvastatin);
    # "precise_ingredient_of" links PINs to components/brands, not to the IN.
    "form_of": ("PIN", "IN"),
    "has_part": ("MIN", "IN"),
    "tradename_of": ("BN", "IN"),
}
# Preference when the same name reaches an ingredient by several routes.
TTY_PRIORITY = {t: i for i, t in enumerate(
    ["IN", "PIN", "MIN", "BN", "SY", "TMSY", "PSN", "SU"])}


def read_rrf(path, cols) -> pd.DataFrame:
    df = pd.read_csv(path, sep="|", header=None, dtype=str, keep_default_na=False,
                     quoting=3, encoding="utf-8")
    df = df.iloc[:, : len(cols)]
    df.columns = cols
    return df


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)

    conso = read_rrf(RRF / "RXNCONSO.RRF", CONSO_COLS)
    log.info("RXNCONSO rows: %d", len(conso))
    conso = conso[(conso.LAT == "ENG") & (conso.SUPPRESS == "N")]
    log.info("RXNCONSO rows after LAT=ENG, SUPPRESS=N: %d", len(conso))

    # ---- concept type per RXCUI (from RxNorm's own atoms) ----
    rx = conso[(conso.SAB == "RXNORM") & conso.TTY.isin(CONCEPT_TTYS)]
    rx = rx.assign(prio=rx.TTY.map({t: i for i, t in enumerate(CONCEPT_TTYS)}))
    concept = (rx.sort_values("prio").drop_duplicates("RXCUI")
                 .set_index("RXCUI")[["TTY", "STR"]])
    for t in CONCEPT_TTYS:
        log.info("concepts with TTY=%s: %d", t, int((concept.TTY == t).sum()))
    ing_name = concept[concept.TTY == "IN"].STR.to_dict()

    # ---- relations, with a direction check ----
    rel = read_rrf(RRF / "RXNREL.RRF", REL_COLS)
    rel = rel[(rel.SAB == "RXNORM") & rel.RELA.isin(WALK_RELAS)
              & (rel.STYPE1 == "CUI") & (rel.STYPE2 == "CUI")]
    rel = rel.assign(subj=rel.RXCUI2, obj=rel.RXCUI1,
                     subj_tty=rel.RXCUI2.map(concept.TTY),
                     obj_tty=rel.RXCUI1.map(concept.TTY))
    for rela, (s_exp, o_exp) in WALK_RELAS.items():
        r = rel[rel.RELA == rela]
        ok = ((r.subj_tty == s_exp) & (r.obj_tty == o_exp)).sum()
        log.info("relation %-22s rows=%6d  subj=%s,obj=%s matched=%d  "
                 "(other TTY pairs: %s)", rela, len(r), s_exp, o_exp, ok,
                 r[~((r.subj_tty == s_exp) & (r.obj_tty == o_exp))]
                 .groupby(["subj_tty", "obj_tty"], dropna=False).size().to_dict())
        # Relations also link other concept types (dose forms etc.), so only fail if
        # the reversed pair (object TTY as subject) is more common than the expected one.
        reversed_ = ((r.subj_tty == o_exp) & (r.obj_tty == s_exp)).sum()
        if reversed_ > ok or ok == 0:
            raise RuntimeError(f"Relation {rela} direction looks reversed; check RRF reading.")

    # ---- resolve every concept to its ingredient set ----
    to_ing: dict[str, set[str]] = {c: {c} for c in ing_name}
    # PINs first, so MIN/BN links that point at a PIN (e.g. a combination listing
    # a salt as its part) can be resolved through the PIN to its IN.
    pin_edges = rel[(rel.RELA == "form_of") & (rel.subj_tty == "PIN") & (rel.obj_tty == "IN")]
    for subj, grp in pin_edges.groupby("subj"):
        to_ing.setdefault(subj, set()).update(grp.obj)
    other = rel[(rel.RELA != "form_of") & rel.subj_tty.isin(["MIN", "BN"])
                & rel.obj_tty.isin(["IN", "PIN"])]
    via_pin = 0
    for subj, obj, obj_tty in other[["subj", "obj", "obj_tty"]].itertuples(index=False):
        targets = {obj} if obj_tty == "IN" else to_ing.get(obj, set())
        via_pin += obj_tty == "PIN" and bool(targets)
        if targets:
            to_ing.setdefault(subj, set()).update(targets)
    log.info("MIN/BN links resolved through a PIN: %d", via_pin)
    unresolved = [c for c in concept.index if c not in to_ing]
    log.info("concepts resolved to >=1 ingredient: %d / %d", len(to_ing), len(concept))
    unres_tty = concept.loc[unresolved].TTY.value_counts().to_dict() if unresolved else {}
    log.info("unresolved concepts by TTY: %s", unres_tty)
    if unresolved:
        log.info("sample unresolved: %s",
                 concept.loc[unresolved[:10]].apply(lambda r: f"{r.STR} [{r.TTY}]", axis=1).tolist())

    # ---- every English, unsuppressed string attached to a resolved concept ----
    names = conso[conso.RXCUI.isin(to_ing.keys())][["RXCUI", "SAB", "TTY", "STR"]].copy()
    log.info("name strings attached to resolved concepts: %d (by SAB/TTY: %s)", len(names),
             names.groupby(["SAB", "TTY"]).size().sort_values(ascending=False).to_dict())
    names["concept_tty"] = names.RXCUI.map(concept.TTY)
    names["name_norm"] = names.STR.map(norm_name)
    names["ingredient_rxcui"] = names.RXCUI.map(lambda c: sorted(to_ing[c]))
    names = names.explode("ingredient_rxcui")
    names["ingredient_name"] = names.ingredient_rxcui.map(ing_name)
    names["prio"] = names.TTY.map(TTY_PRIORITY).fillna(len(TTY_PRIORITY))

    lookup = (names.sort_values(["name_norm", "ingredient_rxcui", "prio"])
                   .drop_duplicates(["name_norm", "ingredient_rxcui"])
                   .rename(columns={"STR": "name_raw", "RXCUI": "source_rxcui",
                                    "TTY": "source_tty", "SAB": "source_sab"}))
    lookup["n_ingredients"] = lookup.groupby("name_norm").ingredient_rxcui.transform("nunique")
    lookup = lookup[["name_norm", "name_raw", "ingredient_rxcui", "ingredient_name",
                     "source_rxcui", "source_tty", "source_sab", "concept_tty",
                     "n_ingredients"]].reset_index(drop=True)

    ingredients = (pd.Series(ing_name, name="name").rename_axis("rxcui").reset_index()
                     .sort_values("rxcui", key=lambda s: s.astype(int)).reset_index(drop=True))

    # ---- stats ----
    per_name = lookup.drop_duplicates("name_norm")
    log.info("ingredients (IN): %d", len(ingredients))
    log.info("lookup rows: %d; distinct normalised names: %d", len(lookup), len(per_name))
    log.info("names -> 1 ingredient: %d; -> >1 ingredient: %d",
             int((per_name.n_ingredients == 1).sum()), int((per_name.n_ingredients > 1).sum()))
    log.info("distinct names by concept type: %s", per_name.concept_tty.value_counts().to_dict())
    # Names with >1 ingredient that do NOT come from a MIN/combo brand are true ambiguities.
    single_concept = lookup.groupby("name_norm").source_rxcui.nunique()
    log.info("names reached from >1 distinct concept: %d", int((single_concept > 1).sum()))
    ingredients_with_names = lookup.ingredient_rxcui.nunique()
    log.info("ingredients reachable from the lookup: %d", ingredients_with_names)
    for probe in ["atorvastatin", "lipitor", "atorvastatin calcium", "warfarin sodium",
                  "coumadin", "tylenol", "vicodin"]:
        hit = lookup[lookup.name_norm == probe]
        log.info("probe %-22s -> %s", probe,
                 hit[["ingredient_rxcui", "ingredient_name", "source_tty"]].values.tolist() or "MISS")

    ingredients.to_parquet(PROCESSED / "rxnorm_ingredients.parquet", index=False)
    lookup.to_parquet(PROCESSED / "rxnorm_name_lookup.parquet", index=False)
    log.info("wrote %s and %s", PROCESSED / "rxnorm_ingredients.parquet",
             PROCESSED / "rxnorm_name_lookup.parquet")


if __name__ == "__main__":
    start_logging(log)
    main()
