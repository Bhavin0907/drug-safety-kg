"""Phase 4, step 4.6: flag FAERS pairs whose counts suggest a report cluster (flag, never filter).

Rule (config/report_cluster.yaml, version-tagged). For each reaction with n_reaction >= min_reaction_reports:
  forced(i, j) = max(0, a_i + a_j - n_reaction) / n_reaction    lower bound on the share of the term's
                                                                 reports that list both drug i and drug j
A pair qualifies when forced(i, j) >= min_forced_fraction and i, j are not ingredients of one RxNorm
multi-ingredient concept (combination_filter.rxnorm_combinations). If at least min_drugs drugs on the
term have a qualifying partner, every one of their REPORTED_WITH edges on that term is flagged.

Separately named flag (config two_drug_cooccurrence): on terms whose qualifying pairs involve fewer than
min_drugs drugs (in practice a single pair), both drugs' edges get two_drug_cooccurrence instead, so later
steps can weight a two-drug co-listing (usually a regimen) apart from a multi-drug cluster. The two flags
never fall on the same term.

This cannot be diagnosed from count queries alone (see the config): the flag says the co-occurrence is
implausible, not that the reports are duplicates.

Every REPORTED_WITH edge gets report_cluster_suspected (bool), two_drug_cooccurrence (bool) and
report_cluster_version; flagged edges also get report_cluster_reason / report_cluster_partners or
two_drug_cooccurrence_reason / two_drug_cooccurrence_partner (partner, forced share). Reaction nodes
get report_cluster_drugs (number of flagged drugs; removed when 0). Counts, statistics and confidence
are not touched; re-running resets these properties first.

Report (log and data/processed/kg/report_cluster.json): flagged edges, terms and drugs; the terms with
their drug groups; terms excluded by min_drugs; overlap with the term filter; flagged pairs among the top 20
by IC025 and by ROR.
Run after faers_evidence.py, shrinkage.py and term_filter.py. Log: logs/kg_report_cluster.log.
"""
from __future__ import annotations

import json
from collections import defaultdict

import pandas as pd
import yaml

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg.combination_filter import rxnorm_combinations
from src.kg.common import KG, driver, write

log = get_logger("kg_report_cluster")
CONFIG = REPO_ROOT / "config" / "report_cluster.yaml"
LIMITATION = ("cannot be confirmed or ruled out from count queries alone; needs report-level data "
              "(FAERS case IDs and report sources)")

READ_Q = """
MATCH (d:Drug)-[e:REPORTED_WITH]->(r:Reaction)
RETURN e.edge_id AS edge_id, d.rxcui AS rxcui, d.name AS drug, r.pt_key AS pt_key, r.pt_name AS reaction,
       e.a AS a, e.n_reaction AS n_reaction, e.ic025 AS ic025, e.ror AS ror, e.stats_status AS stats_status,
       e.term_flagged AS term_flagged
"""
RESET_Q = ("MATCH ()-[e:REPORTED_WITH]->() CALL (e) { SET e.report_cluster_suspected = false, "
           "e.two_drug_cooccurrence = false, e.report_cluster_version = $v "
           "REMOVE e.report_cluster_reason, e.report_cluster_partners, e.two_drug_cooccurrence_reason, "
           "e.two_drug_cooccurrence_partner } IN TRANSACTIONS OF 20000 ROWS")
RESET_NODES_Q = "MATCH (r:Reaction) REMOVE r.report_cluster_drugs"
EDGE_Q = ("UNWIND $rows AS r MATCH ()-[e:REPORTED_WITH {edge_id: r.edge_id}]->() "
          "SET e.report_cluster_suspected = true, e.report_cluster_reason = r.reason, "
          "e.report_cluster_partners = r.partners")
PAIR_Q = ("UNWIND $rows AS r MATCH ()-[e:REPORTED_WITH {edge_id: r.edge_id}]->() "
          "SET e.two_drug_cooccurrence = true, e.two_drug_cooccurrence_reason = r.reason, "
          "e.two_drug_cooccurrence_partner = r.partners")
NODE_Q = "UNWIND $rows AS r MATCH (n:Reaction {pt_key: r.pt_key}) SET n.report_cluster_drugs = r.k"


def qualifying_pairs(df: pd.DataFrame, cfg: dict, partners: dict) -> pd.DataFrame:
    """Drug pairs on one term whose forced co-listing meets the threshold (same-product pairs marked)."""
    rows = []
    big = df[df.n_reaction >= cfg["min_reaction_reports"]]
    for pt, g in big.groupby("pt_key"):
        n = int(g.n_reaction.iloc[0])
        share = g.a / n
        # a pair can only reach the threshold if its larger share does with the term's top drug
        cand = g[share + share.max() - 1 >= cfg["min_forced_fraction"]].sort_values("a", ascending=False)
        v = cand[["rxcui", "drug", "a", "edge_id"]].to_numpy()
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                f = (v[i][2] + v[j][2] - n) / n
                if f >= cfg["min_forced_fraction"]:
                    rows.append({"pt_key": pt, "n_reaction": n, "rx_i": v[i][0], "drug_i": v[i][1], "a_i": int(v[i][2]),
                                 "edge_i": v[i][3], "rx_j": v[j][0], "drug_j": v[j][1], "a_j": int(v[j][2]),
                                 "edge_j": v[j][3], "forced": f,
                                 "same_product": v[j][0] in partners.get(v[i][0], {})})
    return pd.DataFrame(rows)


def main() -> None:
    start_logging(log)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    log.info("config %s: %s", cfg["version"], {k: v for k, v in cfg.items() if k != "version"})
    rmap = pd.read_parquet(KG / "rxcui_map.parquet").set_index("rxcui_as_given").rxcui.to_dict()
    partners, _ = rxnorm_combinations(rmap, set(pd.read_parquet(KG / "drug_nodes.parquet").rxcui))
    with driver() as d, d.session() as s:
        df = pd.DataFrame(s.run(READ_Q).data())
    log.info("REPORTED_WITH edges read: %d; terms with n_reaction >= %d: %d", len(df), cfg["min_reaction_reports"],
             df[df.n_reaction >= cfg["min_reaction_reports"]].pt_key.nunique())

    pairs = qualifying_pairs(df, cfg, partners)
    log.info("drug pairs with forced co-listing >= %.0f%% of the term's reports: %d on %d terms; same combination "
             "product: %d", 100 * cfg["min_forced_fraction"], len(pairs), pairs.pt_key.nunique(),
             int(pairs.same_product.sum()))
    if cfg["exclude_same_combination_product"]:
        pairs = pairs[~pairs.same_product]

    # per (term, drug): qualifying partners
    part = defaultdict(list)
    for r in pairs.itertuples():
        part[(r.pt_key, r.edge_i)].append((r.drug_j, r.rx_j, r.forced))
        part[(r.pt_key, r.edge_j)].append((r.drug_i, r.rx_i, r.forced))
    per_term = defaultdict(set)
    for pt, e in part:
        per_term[pt].add(e)
    keep = {pt for pt, es in per_term.items() if len(es) >= cfg["min_drugs"]}
    excluded = sorted(set(per_term) - keep)
    info = df.set_index("edge_id")
    rows = []
    for (pt, e), ps in part.items():
        if pt not in keep:
            continue
        ps = sorted(ps, key=lambda p: (-p[2], p[0]))
        n, k = int(info.at[e, "n_reaction"]), len(per_term[pt])
        reason = (f"counts force co-listing with {len(ps)} other drug(s) on this term's reports, not one combination "
                  f"product (largest: {ps[0][0]}, at least {ps[0][2]:.0%} of {n} reports); {k} drugs on the term "
                  f"are in such pairs; suspected report cluster (duplicated or multi-drug report series) or a multi-drug "
                  f"regimen not recorded as one product, so the reaction cannot be attributed to one drug from counts; "
                  f"{LIMITATION}")
        rows.append({"edge_id": e, "pt_key": pt, "reason": reason,
                     "partners": [f"{name} ({rx}): {f:.3f}" for name, rx, f in ps]})
    fl = pd.DataFrame(rows)

    # two_drug_cooccurrence: terms with qualifying pairs but fewer than min_drugs drugs
    rows2 = []
    if cfg.get("two_drug_cooccurrence"):
        for (pt, e), ps in part.items():
            if pt in keep:
                continue
            ps = sorted(ps, key=lambda p: (-p[2], p[0]))
            n = int(info.at[e, "n_reaction"])
            others = ", ".join(f"{name} (at least {f:.0%})" for name, _, f in ps)
            reason = (f"counts force co-listing with {others} of this term's {n} reports, not one combination product, "
                      f"and no other drug on the term is in such a pair; either the two drugs are given together "
                      f"(a regimen) or the reports come from one two-drug report series, so the reaction cannot be "
                      f"attributed to one of them from counts; {LIMITATION}")
            rows2.append({"edge_id": e, "pt_key": pt, "reason": reason,
                          "partners": [f"{name} ({rx}): {f:.3f}" for name, rx, f in ps]})
    fl2 = pd.DataFrame(rows2, columns=["edge_id", "pt_key", "reason", "partners"])
    nodes = pd.DataFrame({"pt_key": sorted(keep), "k": [len(per_term[pt]) for pt in sorted(keep)]})

    with driver() as d, d.session() as s:
        s.run(RESET_Q, v=cfg["version"]).consume()
        s.run(RESET_NODES_Q).consume()
        write(s, EDGE_Q, fl[["edge_id", "reason", "partners"]], log, "REPORTED_WITH report_cluster_suspected")
        if len(fl2):
            write(s, PAIR_Q, fl2[["edge_id", "reason", "partners"]], log, "REPORTED_WITH two_drug_cooccurrence")
        write(s, NODE_Q, nodes, log, "Reaction report_cluster_drugs")
        got = s.run("MATCH ()-[e:REPORTED_WITH]->() RETURN count(e) AS n, "
                    "sum(CASE WHEN e.report_cluster_suspected THEN 1 ELSE 0 END) AS f, "
                    "sum(CASE WHEN e.two_drug_cooccurrence THEN 1 ELSE 0 END) AS f2, "
                    "sum(CASE WHEN e.report_cluster_suspected AND e.two_drug_cooccurrence THEN 1 ELSE 0 END) AS both, "
                    "count(e.report_cluster_version) AS v").single()
    log.info("REPORTED_WITH edges %d; report_cluster_suspected %d; two_drug_cooccurrence %d; both %d; with version %d",
             got["n"], got["f"], got["f2"], got["both"], got["v"])
    if got["both"]:
        raise SystemExit("an edge carries both flags; they must fall on disjoint terms")

    x = df[df.edge_id.isin(set(fl.edge_id))]
    log.info("flagged: %d edges, %d terms, %d drugs; %d of them also term-flagged; evidence: IC025 > 0 on %d",
             len(x), x.pt_key.nunique(), x.rxcui.nunique(), int(x.term_flagged.sum()), int((x.ic025 > 0).sum()))
    terms = []
    for pt in sorted(keep, key=lambda p: -len(per_term[p])):
        g = x[x.pt_key == pt].sort_values("a", ascending=False)
        terms.append({"term": g.reaction.iloc[0], "n_reaction": int(g.n_reaction.iloc[0]), "drugs": len(g),
                      "top_drugs": [f"{r.drug} ({r.a})" for r in g.head(8).itertuples()]})
        log.info("  %-55s n=%6d drugs=%2d  %s", terms[-1]["term"], terms[-1]["n_reaction"], terms[-1]["drugs"],
                 ", ".join(terms[-1]["top_drugs"]))
    ex = pairs[pairs.pt_key.isin(excluded)]
    x2 = df[df.edge_id.isin(set(fl2.edge_id))]
    log.info("terms with qualifying pairs but fewer than %d drugs (not report_cluster_suspected): %d", cfg["min_drugs"],
             len(excluded))
    for r in ex.itertuples():
        log.info("  %s (n=%d): %s + %s, forced %.3f", r.pt_key, r.n_reaction, r.drug_i, r.drug_j, r.forced)
    log.info("two_drug_cooccurrence: %d edges, %d terms, %d drugs; %d also term-flagged; IC025 > 0 on %d",
             len(x2), x2.pt_key.nunique(), x2.rxcui.nunique(), int(x2.term_flagged.sum()), int((x2.ic025 > 0).sum()))
    pairs2 = [{"term": g.reaction.iloc[0], "n_reaction": int(g.n_reaction.iloc[0]),
               "drugs": [f"{r.drug} ({r.a}, IC025 {r.ic025:.2f})" for r in g.sort_values("a", ascending=False).itertuples()]}
              for _, g in x2.groupby("pt_key")]

    flagged, flagged2 = set(fl.edge_id), set(fl2.edge_id)
    tops = {}
    comp = df[df.stats_status == "computed"]
    for name, t in [("ic025", df.sort_values(["ic025", "edge_id"], ascending=[False, True]).head(20)),
                    ("ror", comp.sort_values(["ror", "edge_id"], ascending=[False, True]).head(20))]:
        hit, hit2 = t[t.edge_id.isin(flagged)], t[t.edge_id.isin(flagged2)]
        tops[name] = {"flagged": len(hit), "pairs": [f"{r.drug} | {r.reaction}" for r in hit.itertuples()],
                      "two_drug_cooccurrence": [f"{r.drug} | {r.reaction}" for r in hit2.itertuples()]}
        log.info("top 20 by %s: %d report_cluster_suspected %s; %d two_drug_cooccurrence %s", name, len(hit),
                 tops[name]["pairs"], len(hit2), tops[name]["two_drug_cooccurrence"])

    report = {"config": cfg, "limitation": LIMITATION, "edges": got["n"], "flagged_edges": int(got["f"]),
              "flagged_terms": len(keep), "flagged_drugs": int(x.rxcui.nunique()),
              "also_term_flagged": int(x.term_flagged.sum()), "flagged_with_ic025_gt_0": int((x.ic025 > 0).sum()),
              "terms": terms, "excluded_by_min_drugs": ex[["pt_key", "n_reaction", "drug_i", "drug_j", "forced"]]
              .to_dict("records"),
              "two_drug_cooccurrence": {"edges": int(got["f2"]), "terms": int(x2.pt_key.nunique()),
                                        "drugs": int(x2.rxcui.nunique()), "also_term_flagged": int(x2.term_flagged.sum()),
                                        "with_ic025_gt_0": int((x2.ic025 > 0).sum()), "pairs": pairs2},
              "top20": tops}
    (KG / "report_cluster.json").write_text(json.dumps(report, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", KG / "report_cluster.json")


if __name__ == "__main__":
    main()
