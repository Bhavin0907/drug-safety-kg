"""Phase 1, step 2 report: SIDER drug-mapping summary for review.

Writes logs/sider_report.txt and data/processed/sider_fuzzy_review.csv.

Usage (from repo root, after src.ingest.sider):
    .venv\\Scripts\\python.exe -X utf8 -m src.ingest.sider_report
"""

from __future__ import annotations

import io

import pandas as pd

from src.ingest.common import LOGS, PROCESSED

SEED = 42
N_SPOT = 30


def main() -> None:
    pd.set_option("display.width", 250, "display.max_colwidth", 70, "display.max_rows", 5000)
    d = pd.read_parquet(PROCESSED / "sider_drugs.parquet")
    r = pd.read_parquet(PROCESSED / "sider_fuzzy_review.parquet")
    r.to_csv(PROCESSED / "sider_fuzzy_review.csv", index=False, encoding="utf-8-sig")
    out = io.StringIO()
    p = lambda *a: print(*a, file=out)  # noqa: E731

    u = d[d.in_drug_names]
    p(f"== map_method (drug_names universe, n={len(u)})"); p(u.map_method.value_counts().to_string())
    x = d[~d.in_drug_names]
    p(f"\n== indication-only ids (n={len(x)})"); p(x.map_method.value_counts().to_string())
    p("\n== review reasons (universe)")
    p(u[u.review_reason.notna()].groupby(["map_method", "review_reason"]).size().to_string())
    m = u[u.ingredient_rxcui.notna()]
    p(f"\nmapped {len(m)} / {len(u)}; in_prescribable=False: {int((m.in_prescribable == False).sum())}")  # noqa: E712
    b = u[u.unii_ingredients.notna() & u.synonym_ingredients.notna()
          & ~u.unii_ingredients.str.contains(",") & ~u.synonym_ingredients.str.contains(",")]
    ag = int((b.unii_ingredients == b.synonym_ingredients).sum())
    p(f"UNII vs synonym agreement (both give one IN): {ag} / {len(b)} = {100 * ag / max(len(b), 1):.1f}%")

    s = m.groupby("ingredient_rxcui").agg(n=("stitch_id", "nunique"), ingredient=("ingredient_name", "first"),
                                         drugs=("sider_name", lambda v: " | ".join(map(str, v))),
                                         pubchem_titles=("pubchem_title", lambda v: " | ".join(map(str, v))))
    s = s[s.n > 1].sort_values(["n", "ingredient"], ascending=[False, True])
    p(f"\n== ingredient RxCUIs shared by >1 STITCH id: {len(s)} (covering {int(s.n.sum())} drugs)")
    p(s.to_string())

    ex = m[m.map_method == "sider_name_exact"]
    spot = ex.sample(n=min(N_SPOT, len(ex)), random_state=SEED).sort_values("sider_name", key=lambda c: c.str.lower())
    cols = ["stitch_id", "sider_name", "pubchem_title", "ingredient_name", "ingredient_rxcui", "sider_name_source",
            "route_ingredients"]
    p(f"\n== spot-check: {len(spot)} random sider_name_exact drugs (seed {SEED}, pool {len(ex)})")
    p(spot[cols].to_string(index=False))
    tb = m[m.map_method == "sider_name_tiebreak"]
    p(f"\n== all sider_name_tiebreak drugs ({len(tb)})")
    p(tb[cols + ["flat_map_method"]].to_string(index=False))

    se = pd.read_parquet(PROCESSED / "sider_side_effects.parquet")
    se = se[se.in_drug_names]
    excl = u[u.map_method == "excluded"]
    in_scope = u[u.map_method != "excluded"]
    se_scope = se[~se.stitch_id.isin(excl.stitch_id)]
    p(f"\n== final coverage (drug_names universe)")
    p(f"drugs: mapped {len(m)} / {len(u)} = {100 * len(m) / len(u):.1f}%; excluded {len(excl)}; "
      f"mapped {len(m)} / {len(in_scope)} in-scope = {100 * len(m) / len(in_scope):.1f}%")
    p(f"side-effect rows: mapped {int(se.ingredient_rxcui.notna().sum())} / {len(se)} = "
      f"{100 * se.ingredient_rxcui.notna().mean():.1f}%; in-scope {int(se_scope.ingredient_rxcui.notna().sum())} / "
      f"{len(se_scope)} = {100 * se_scope.ingredient_rxcui.notna().mean():.1f}%")
    left = in_scope[in_scope.ingredient_rxcui.isna()].copy()
    left["n_se_rows"] = left.stitch_id.map(se.groupby("stitch_id").size()).fillna(0).astype(int)
    p(f"\n== left in review / unmapped: {len(left)} drugs, {int(left.n_se_rows.sum())} side-effect rows")
    p(left.groupby(["map_method", "sider_name_check"], dropna=False)
          .agg(drugs=("stitch_id", "size"), se_rows=("n_se_rows", "sum")).to_string())

    p(f"\n== suffix counts among mapped: _stereo_override={int(m.map_method.str.contains('_stereo_override').sum())}, "
      f"_stereo (fallback)={int(m.map_method.str.endswith('_stereo').sum())}, "
      f"_stripped={int(m.map_method.str.contains('_stripped').sum())}, majority rule={int((m.synonym_rule == 'majority').sum())}")
    ov = m[m.map_method.str.contains("_stereo_override")]
    p(f"\n== _stereo_override drugs ({len(ov)}): flat result -> stereo result")
    p(ov[["stitch_id", "sider_name", "flat_ingredient_name", "flat_map_method", "ingredient_name",
          "map_method", "decided_on_cid"]].to_string(index=False))
    ol = d[d.stereo_override.notna()]
    p(f"\n== stereo override log ({len(ol)}): {ol.stereo_override.value_counts().to_dict()}")
    p(ol[["stitch_id", "sider_name", "stereo_override", "flat_ingredient_name", "stereo_override_name",
          "sider_name_rxcui", "sider_name_source", "ingredient_name", "map_method"]].to_string(index=False))
    man = d[d.map_method == "manual"]
    p(f"\n== manual decisions applied: {len(man)}")
    p(man[["stitch_id", "sider_name", "ingredient_name", "matched_name"]].to_string(index=False))
    st = m[m.map_method.str.contains("_stripped")]
    p(f"\n== _stripped drugs ({len(st)})")
    p(st[["stitch_id", "sider_name", "pubchem_title", "ingredient_name", "map_method", "matched_name"]].to_string(index=False))
    for reason in ("sider_name_conflict", "forced_review"):
        c = d[d.map_method == f"review_{reason}"]
        p(f"\n== review_{reason} ({len(c)}; in drug_names: {int(c.in_drug_names.sum())})")
        cols = ["stitch_id", "sider_name", "pubchem_title", "proposed_ingredient_name", "map_method", "review_reason"]
        if reason == "sider_name_conflict":
            sn = r[(r.review_reason == reason) & (r.candidate_source == "sider_name_truncated")]
            c = c.merge(sn[["stitch_id", "candidate_ingredient_name"]].rename(
                columns={"candidate_ingredient_name": "sider_name_ingredient"}), on="stitch_id", how="left")
            cols = ["stitch_id", "sider_name", "pubchem_title", "proposed_ingredient_name", "sider_name_ingredient"]
        p(c[cols].to_string(index=False))

    un = u[u.ingredient_rxcui.isna()]
    p(f"\n== 20 not-mapped drugs (of {len(un)})")
    p(un[["stitch_id", "sider_name", "pubchem_title", "map_method", "review_reason"]].head(20).to_string(index=False))
    top = (r.groupby("stitch_id", sort=False)
             .agg(sider_name=("sider_name", "first"), pubchem_title=("pubchem_title", "first"),
                  review_reason=("review_reason", "first"), n_side_effect_rows=("n_side_effect_rows", "first"),
                  n_candidates=("candidate_source", "size"))
             .merge(d.set_index("stitch_id")[["map_method", "in_drug_names"]], left_index=True, right_index=True)
             .sort_values("n_side_effect_rows", ascending=False))
    p(f"\n== top 50 review drugs by side-effect rows (of {len(top)} drugs in review; "
      f"{int(top.n_side_effect_rows.sum())} side-effect rows in review in total)")
    p(top.head(50).reset_index()[["stitch_id", "sider_name", "pubchem_title", "map_method", "review_reason",
                                  "n_side_effect_rows", "n_candidates"]].to_string(index=False))
    p(f"\n== review file: {len(r)} rows, {r.stitch_id.nunique()} drugs")
    p(r.groupby(["review_reason", "candidate_source"]).size().to_string())
    p("")
    p(r[["stitch_id", "sider_name", "pubchem_title", "review_reason", "candidate_source", "candidate_name",
         "candidate_ingredient_name", "score"]].to_string(index=False))

    (LOGS / "sider_report.txt").write_text(out.getvalue(), encoding="utf-8")
    print(out.getvalue())


if __name__ == "__main__":
    main()
