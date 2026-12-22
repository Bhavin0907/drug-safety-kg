"""Record RxNorm ingredient "splits" for Phase 3 (no data is changed here).

RxNorm sometimes has two ingredient (IN) concepts for what a source treats as one
drug. Sources may land on either side, so Phase 3 must decide whether to merge
them when joining SIDER, DrugCentral, FDA label and FAERS edges on RxCUI.

  element_vs_ion        "X" and "X ion" / "X cation" / "X anion" are both INs
                        (found automatically over all ingredient names seen)
  duplicate_ingredient  two INs for the same compound (curated from Step 2 review)
  ester_vs_parent       parent and ester/salt are separate INs (curated)

Inputs:  data/processed/rxnorm_ingredients.parquet, sider_drugs.parquet
Output:  logs/rxcui_splits.csv

Usage (from repo root, after src.ingest.sider):
    .venv\\Scripts\\python.exe -m src.ingest.rxcui_splits
"""

from __future__ import annotations

import pandas as pd

from src.ingest import rxnav
from src.ingest.common import LOGS, PROCESSED, get_logger, start_logging, norm_name

log = get_logger("rxcui_splits")
ION_WORDS = ("ion", "cation", "anion")
# Curated pairs (same compound, two INs), with where they were found.
S2 = "Phase 1 step 2: SIDER-name conflict review"
S3 = "Phase 1 step 3: DrugCentral structure UNII vs RxCUI conflict"
CURATED = [
    ("mesna", "2-mercaptoethanesulfonic acid", "duplicate_ingredient", S2),
    ("carbachol", "carbamoylcholine", "duplicate_ingredient", S2),
    ("loteprednol", "loteprednol etabonate", "ester_vs_parent", S2),
    ("meclofenamate", "meclofenamic acid", "duplicate_ingredient", S3),
    ("risedronate", "risedronic acid", "duplicate_ingredient", S3),
]


def main() -> None:
    ing = pd.read_parquet(PROCESSED / "rxnorm_ingredients.parquet")
    d = pd.read_parquet(PROCESSED / "sider_drugs.parquet")
    names: dict[str, str] = {norm_name(n): rx for rx, n in zip(ing.rxcui, ing.name)}
    for col_rx, col_nm in (("ingredient_rxcui", "ingredient_name"),
                           ("proposed_ingredient_rxcui", "proposed_ingredient_name"),
                           ("flat_ingredient_rxcui", "flat_ingredient_name")):
        for rx, nm in d[[col_rx, col_nm]].dropna().itertuples(index=False):
            names.setdefault(norm_name(nm), rx)
    log.info("ingredient names considered: %d", len(names))

    rows = []
    for nm, rx in names.items():
        words = nm.split(" ")
        if len(words) > 1 and words[-1] in ION_WORDS:
            base = " ".join(words[:-1])
            if base in names and names[base] != rx:
                rows.append(dict(rxcui_a=names[base], name_a=base, rxcui_b=rx, name_b=nm,
                                 split_type="element_vs_ion", evidence="name pattern over RxNorm INs"))
    for a, b, kind, evidence in CURATED:
        rx_a = names.get(a) or next(iter(rxnav.exact_rxcuis(a)), None)
        rx_b = names.get(b) or next(iter(rxnav.exact_rxcuis(b)), None)
        rows.append(dict(rxcui_a=rx_a, name_a=a, rxcui_b=rx_b, name_b=b, split_type=kind,
                         evidence=evidence))
    out = pd.DataFrame(rows).drop_duplicates(["rxcui_a", "rxcui_b"]).sort_values(["split_type", "name_a"])
    out["in_sider"] = out.rxcui_a.isin(set(d.ingredient_rxcui) | set(d.proposed_ingredient_rxcui)) | \
        out.rxcui_b.isin(set(d.ingredient_rxcui) | set(d.proposed_ingredient_rxcui))
    out.to_csv(LOGS / "rxcui_splits.csv", index=False, encoding="utf-8")
    log.info("wrote %d split pairs to %s: %s", len(out), LOGS / "rxcui_splits.csv",
             out.split_type.value_counts().to_dict())


if __name__ == "__main__":
    start_logging(log)
    main()
