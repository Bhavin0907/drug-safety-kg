"""Phase 3, step 3.2: identifier reconciliation for Drug nodes.

1. RxNorm split pairs (logs/rxcui_splits.csv, 17 pairs recorded in Phase 1): two RxNorm ingredients
   that denote one substance are merged into one node. The canonical RxCUI is the side present in the
   drug universe; if both are (lithium / lithium cation), the first-listed side. The other RxCUI is kept
   on the node (merged_rxcuis) and every row records the RxCUI it was given (rxcui_as_given).
2. Forms within one ingredient: SIDER compounds (STITCH IDs) and DrugCentral structures (struct_id) that
   map to the same RxNorm ingredient are collapsed onto one Drug node. Nothing is dropped: drug_forms
   lists every (canonical RxCUI, source, form id, form name) so the collapse can be audited, and every
   edge keeps the form ids it came from.
3. Different RxNorm ingredients that are salt, ester or parent of each other (e.g. isosorbide /
   isosorbide dinitrate) are NOT merged: they are different products with different facts. They are
   listed in related_ingredients_not_merged for the record.

Drug universe: the 1,321 SIDER drugs with side-effect data mapped in Phase 1 (1,259 ingredients).

Outputs (data/processed/kg/): drug_nodes, drug_forms, rxcui_map (as-given RxCUI -> canonical),
related_ingredients_not_merged. Log: logs/kg_reconcile.log.
"""
from __future__ import annotations

import pandas as pd

from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging
from src.kg.common import KG

log = get_logger("kg_reconcile")


def main() -> None:
    start_logging(log)
    KG.mkdir(parents=True, exist_ok=True)
    sd = pd.read_parquet(PROCESSED / "sider_drugs.parquet")
    u = sd[sd.ingredient_rxcui.notna() & sd.in_drug_names.astype(bool)].copy()
    u["ingredient_rxcui"] = u.ingredient_rxcui.astype(str)
    U = set(u.ingredient_rxcui)
    log.info("drug universe: %d SIDER drugs, %d ingredients", len(u), len(U))

    # 1. split pairs
    sp = pd.read_csv(REPO_ROOT / "logs" / "rxcui_splits.csv", dtype={"rxcui_a": str, "rxcui_b": str})
    rows, merged = [], []
    for r in sp.itertuples(index=False):
        a_in, b_in = r.rxcui_a in U, r.rxcui_b in U
        canon, other = (r.rxcui_b, r.rxcui_a) if (b_in and not a_in) else (r.rxcui_a, r.rxcui_b)
        rows.append({"rxcui_as_given": other, "rxcui": canon, "split_type": r.split_type,
                     "name_canonical": r.name_b if canon == r.rxcui_b else r.name_a,
                     "name_as_given": r.name_a if canon == r.rxcui_b else r.name_b,
                     "both_in_universe": a_in and b_in, "in_universe": a_in or b_in})
    smap = pd.DataFrame(rows)
    log.info("split pairs: %d; with a side in the universe %d; both sides in the universe %d %s",
             len(smap), int(smap.in_universe.sum()), int(smap.both_in_universe.sum()),
             smap[smap.both_in_universe][["name_canonical", "name_as_given"]].values.tolist())
    for r in smap.itertuples():
        log.info("  merge %s (%s) -> %s (%s) [%s]%s", r.name_as_given, r.rxcui_as_given, r.name_canonical,
                 r.rxcui, r.split_type, "" if r.in_universe else " (neither side has data; alias only)")
    canon = dict(zip(smap.rxcui_as_given, smap.rxcui))
    to_c = lambda x: canon.get(str(x), str(x))

    # every RxCUI that any Phase 1 table uses must be in the universe after mapping
    used = {}
    for t in ["sider_side_effects", "sider_frequencies", "sider_indications", "drugcentral_targets",
              "drugcentral_indications", "drugcentral_pharma_class", "drugcentral_drug_class",
              "faers_drug_totals", "faers_drug_reactions"]:
        s = pd.read_parquet(PROCESSED / f"{t}.parquet", columns=["ingredient_rxcui"]).ingredient_rxcui.dropna()
        ids = set(s.astype(str).map(to_c))
        used[t] = ids
        log.info("table %s: %d ingredients; outside the universe after mapping: %d", t, len(ids),
                 len(ids - {to_c(x) for x in U}))
    remapped = {t: len(ids & set(canon)) for t, ids in used.items()}
    log.info("tables using a non-canonical RxCUI of a split pair: %s", {k: v for k, v in remapped.items() if v})

    # 2. forms within one ingredient
    u["rxcui"] = u.ingredient_rxcui.map(to_c)
    dm = pd.read_parquet(PROCESSED / "drugcentral_drug_map.parquet")
    dm = dm[dm.kept.astype(bool)].copy()
    dm["rxcui"] = dm.ingredient_rxcui.astype(str).map(to_c)
    forms = pd.concat([
        pd.DataFrame({"rxcui": u.rxcui, "rxcui_as_given": u.ingredient_rxcui, "source": "SIDER",
                      "form_id": u.stitch_id, "form_name": u.pubchem_title.fillna(u.sider_name),
                      "basis": u.map_method}),
        pd.DataFrame({"rxcui": dm.rxcui, "rxcui_as_given": dm.ingredient_rxcui.astype(str), "source": "DrugCentral",
                      "form_id": dm.struct_id.astype(str), "form_name": dm.struct_name,
                      "basis": dm.struct_check + dm.decided_by.map(lambda v: f" ({v})" if isinstance(v, str) else "")}),
    ]).drop_duplicates(["rxcui", "source", "form_id"]).sort_values(["rxcui", "source", "form_id"])
    forms.to_parquet(KG / "drug_forms.parquet", index=False)
    nf = forms.groupby(["rxcui", "source"]).size().unstack(fill_value=0)
    log.info("forms: %d rows; ingredients with >1 SIDER compound %d, with >1 DrugCentral structure %d (max %d)",
             len(forms), int((nf.get("SIDER", 0) > 1).sum()), int((nf.get("DrugCentral", 0) > 1).sum()),
             int(nf.get("DrugCentral", pd.Series([0])).max()))
    multi = forms[forms.rxcui.isin(nf[nf.get("DrugCentral", 0) > 1].index) & (forms.source == "DrugCentral")]
    ex = multi.groupby("rxcui").form_name.apply(lambda s: sorted(set(s))[:4]).head(8)
    log.info("examples of collapsed DrugCentral structures: %s", ex.to_dict())

    # Drug nodes
    ing = pd.read_parquet(PROCESSED / "rxnorm_ingredients.parquet").set_index("rxcui").name.to_dict()
    lab = pd.read_parquet(PROCESSED / "fda_labels.parquet", columns=["ingredient_rxcui", "set_id", "is_combination"])
    lab["rxcui"] = lab.ingredient_rxcui.astype(str).map(to_c)
    ft = pd.read_parquet(PROCESSED / "faers_drug_totals.parquet",
                         columns=["ingredient_rxcui", "query_route", "n_reports", "pt_truncated"])
    ft["rxcui"] = ft.ingredient_rxcui.astype(str).map(to_c)
    # a merged drug can have one FAERS totals row per RxCUI it was queried under; route statistics must
    # not mix, so keep the row with reports and stop if more than one has them
    dup = ft[ft.rxcui.duplicated(keep=False)]
    for r, part in dup.groupby("rxcui"):
        if (part.n_reports > 0).sum() > 1:
            raise SystemExit(f"merged drug {r}: FAERS reports under more than one RxCUI/route; decide before merging")
        log.info("merged drug %s: FAERS totals %s; kept the row with reports", r,
                 part[["ingredient_rxcui", "query_route", "n_reports"]].to_dict("records"))
    ft = ft.sort_values("n_reports", ascending=False).drop_duplicates("rxcui")
    if lab.rxcui.duplicated().any():
        raise SystemExit("more than one FDA label per merged drug")
    g = u.groupby("rxcui")
    nodes = pd.DataFrame({
        "name": g.ingredient_name.first(),
        "in_prescribable": g.in_prescribable.agg(lambda s: bool(s.fillna(False).any())),
        "stitch_ids": g.stitch_id.agg(lambda s: sorted(set(s))),
    })
    nodes["name"] = [ing.get(r, n) for r, n in zip(nodes.index, nodes.name)]
    nodes["merged_rxcuis"] = [sorted(k for k, v in canon.items() if v == r) for r in nodes.index]
    nodes["dc_struct_ids"] = [sorted(set(forms[(forms.rxcui == r) & (forms.source == "DrugCentral")].form_id))
                              for r in nodes.index]
    nodes = nodes.join(lab.set_index("rxcui")[["set_id", "is_combination"]].rename(
        columns={"set_id": "fda_set_id", "is_combination": "fda_label_is_combination"}))
    nodes = nodes.join(ft.set_index("rxcui")[["query_route", "n_reports", "pt_truncated"]].rename(
        columns={"query_route": "faers_drug_route", "n_reports": "faers_n_reports", "pt_truncated": "faers_pt_truncated"}))
    nodes = nodes.reset_index().rename(columns={"index": "rxcui"})
    nodes.to_parquet(KG / "drug_nodes.parquet", index=False)
    log.info("Drug nodes: %d (from %d ingredients; %d merged away); with DrugCentral structure %d, FDA label %d, "
             "FAERS route %s", len(nodes), len(U), len(U) - len(nodes), int((nodes.dc_struct_ids.map(len) > 0).sum()),
             int(nodes.fda_set_id.notna().sum()), nodes.faers_drug_route.value_counts().to_dict())

    full = pd.DataFrame({"rxcui_as_given": sorted(U | set(canon))})
    full["rxcui"] = full.rxcui_as_given.map(to_c)
    full.to_parquet(KG / "rxcui_map.parquet", index=False)

    # 3. related ingredients, recorded but not merged
    names = {r: n.lower() for r, n in zip(nodes.rxcui, nodes.name)}
    by = {n: r for r, n in names.items()}
    rel = []
    for r, n in names.items():
        w = n.split()
        for i in range(1, len(w)):
            if " ".join(w[:i]) in by and by[" ".join(w[:i])] != r:
                rel.append({"parent_rxcui": by[" ".join(w[:i])], "parent_name": " ".join(w[:i]),
                            "derived_rxcui": r, "derived_name": n})
    rel = pd.DataFrame(rel).sort_values("parent_name")
    rel.to_parquet(KG / "related_ingredients_not_merged.parquet", index=False)
    log.info("related ingredients left as separate nodes (name = parent + suffix): %d %s", len(rel),
             [f"{a} / {b}" for a, b in zip(rel.parent_name, rel.derived_name)])


if __name__ == "__main__":
    main()
