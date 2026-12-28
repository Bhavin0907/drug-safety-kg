"""Phase 3, step 3.6: graph validation.

Counts nodes per label and edges per type and source; degree distributions per label; orphan nodes;
provenance completeness; and spot checks against known pharmacology:
  1. warfarin with CYP2C9 inhibitors (direct DrugCentral interactions, and CYP2C9 target activity of
     the partner);
  2. a known contraindication (metformin in lactic acidosis and kidney disease);
  3. drug-reaction pairs with a high ROR (top pairs by lower 95% bound; clozapine-agranulocytosis);
  4. a three-edge interaction path through IN_CLASS (warfarin -> CYP2C9 Substrates <-> class <- drug),
     with the product of the three edge confidences (a preview of Phase 4 path confidence).
Writes every result to the log and to data/processed/kg/validation.json.
Log: logs/kg_validate.log.
"""
from __future__ import annotations

import json

import numpy as np

from src.ingest.common import get_logger, start_logging
from src.kg.common import KG, driver

log = get_logger("kg_validate")
LABELS = ["Drug", "Reaction", "Condition", "Target", "DrugClass"]

SPOT = {
    "warfarin_cyp2c9_inhibitors": """
        MATCH (w:Drug {name: 'warfarin'})-[e:INTERACTS_WITH {level: 'ingredient'}]-(x:Drug)
        WHERE EXISTS { (x)-[:IN_CLASS]->(:DrugClass {name: 'Strong CYP2C9 Inhibitors'}) }
           OR EXISTS { (x)-[t:TARGETS]->(g:Target) WHERE g.genes CONTAINS 'CYP2C9' AND t.is_human }
        OPTIONAL MATCH (x)-[t:TARGETS]->(g:Target) WHERE g.genes CONTAINS 'CYP2C9'
        RETURN x.name AS partner, e.ddi_risk AS risk, round(e.confidence, 3) AS confidence,
               EXISTS { (x)-[:IN_CLASS]->(:DrugClass {name: 'Strong CYP2C9 Inhibitors'}) } AS strong_cyp2c9_inhibitor_class,
               collect(DISTINCT t.act_type + ' ' + toString(t.act_value)) AS cyp2c9_activity, e.edge_id AS edge_id
        ORDER BY strong_cyp2c9_inhibitor_class DESC, risk, partner""",
    "metformin_contraindications": """
        MATCH (:Drug {name: 'metformin'})-[e:CONTRAINDICATED_IN]->(c:Condition)
        WHERE toLower(c.name) CONTAINS 'lactic' OR toLower(c.name) CONTAINS 'kidney' OR toLower(c.name) CONTAINS 'renal'
        RETURN c.name AS condition, c.condition_id AS condition_id, e.source AS source, e.evidence_tier AS tier,
               e.dc_row_ids AS dc_row_ids, round(e.confidence, 3) AS confidence""",
    "metformin_contraindication_count": """
        MATCH (:Drug {name: 'metformin'})-[e:CONTRAINDICATED_IN]->(c) RETURN count(e) AS n""",
    "top_ror_pairs": """
        MATCH (d:Drug)-[e:REPORTED_WITH]->(r:Reaction) WHERE e.stats_status = 'computed' AND e.a >= 20
        RETURN d.name AS drug, r.pt_name AS reaction, e.a AS a, e.n_drug AS n_drug, e.n_reaction AS n_reaction,
               round(e.ror, 1) AS ror, round(e.ror_ci_low, 1) AS ror_low, round(e.ror_ci_high, 1) AS ror_high,
               round(e.prr, 1) AS prr, e.drug_route AS route, round(e.confidence, 3) AS confidence
        ORDER BY e.ror_ci_low DESC LIMIT 10""",
    "clozapine_agranulocytosis": """
        MATCH (d:Drug {name: 'clozapine'})-[e]->(r:Reaction) WHERE r.pt_key = 'agranulocytosis'
        RETURN type(e) AS type, e.source AS source, e.a AS a, e.n_drug AS n_drug, round(e.ror, 1) AS ror,
               round(e.ror_ci_low, 1) AS ror_low, round(e.prr, 1) AS prr, e.freq_desc AS sider_freq,
               round(e.confidence, 3) AS confidence""",
    "class_path_3_edges": """
        MATCH p = (w:Drug {name: 'warfarin'})-[e1:IN_CLASS]->(c1:DrugClass {name: 'CYP2C9 Substrates'})
                  -[e2:INTERACTS_WITH]-(c2:DrugClass)<-[e3:IN_CLASS]-(x:Drug)
        WHERE x <> w
        RETURN c2.name AS partner_class, e2.ddi_risk AS risk, x.name AS partner,
               round(e1.confidence * e2.confidence * e3.confidence, 3) AS path_confidence_product,
               EXISTS { (w)-[:INTERACTS_WITH {level: 'ingredient'}]-(x) } AS also_direct
        ORDER BY partner_class, partner""",
}


def main() -> None:
    start_logging(log)
    out = {}
    with driver() as d, d.session() as s:
        out["nodes"] = {l: s.run(f"MATCH (n:{l}) RETURN count(n) AS n").single()["n"] for l in LABELS}
        out["edges"] = s.run("MATCH ()-[e]->() RETURN type(e) AS type, e.source AS source, count(*) AS n, "
                             "round(avg(e.confidence), 3) AS mean_confidence ORDER BY type, source").data()
        out["edges_total"] = sum(r["n"] for r in out["edges"])
        out["missing_provenance"] = s.run(
            "MATCH ()-[e]->() WHERE e.edge_id IS NULL OR e.source IS NULL OR e.source_date IS NULL OR "
            "e.source_version IS NULL OR e.confidence IS NULL RETURN count(e) AS n").single()["n"]
        log.info("nodes: %s", out["nodes"])
        for r in out["edges"]:
            log.info("edges: %-18s %-11s %9d  mean confidence %s", r["type"], r["source"], r["n"], r["mean_confidence"])
        log.info("edges total %d; edges missing edge_id, source, source_date, source_version or confidence: %d",
                 out["edges_total"], out["missing_provenance"])

        out["faers_evidence_status"] = s.run(
            "MATCH ()-[e:REPORTED_WITH]->() RETURN e.evidence_status AS status, count(*) AS n, "
            "sum(CASE WHEN e.term_flagged THEN 1 ELSE 0 END) AS term_flagged, "
            "sum(CASE WHEN e.term_flagged IS NULL THEN 1 ELSE 0 END) AS filter_not_run, "
            "round(avg(e.confidence), 3) AS mean_confidence ORDER BY n DESC").data()
        for r in out["faers_evidence_status"]:
            log.info("FAERS evidence_status %s", r)

        out["contraindication_flags"] = s.run(
            "MATCH ()-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->() RETURN count(x) AS n, "
            "sum(CASE WHEN x.indication_overlap THEN 1 ELSE 0 END) AS indication_overlap, "
            "sum(CASE WHEN x.combination_carryover THEN 1 ELSE 0 END) AS combination_carryover, "
            "sum(CASE WHEN x.combination_carryover IS NULL OR x.indication_overlap IS NULL THEN 1 ELSE 0 END) "
            "AS filter_not_run").single().data()
        log.info("DrugCentral contraindication flags %s", out["contraindication_flags"])

        out["degree"], out["orphans"] = {}, {}
        for i, l in enumerate(LABELS, 1):
            deg = s.run(f"MATCH (n:{l}) RETURN COUNT {{ (n)--() }} AS k, coalesce(n.name, n.pt_name) AS name").data()
            k = np.array([r["k"] for r in deg])
            top = sorted(deg, key=lambda r: -r["k"])[:5]
            out["degree"][l] = {"min": int(k.min()), "median": float(np.median(k)), "p90": float(np.percentile(k, 90)),
                                "p99": float(np.percentile(k, 99)), "max": int(k.max()),
                                "top": [(r["name"], r["k"]) for r in top]}
            orph = [r["name"] for r in deg if r["k"] == 0]
            out["orphans"][l] = {"n": len(orph), "examples": sorted(orph)[:10]}
            log.info("[%d/%d] degree %s: %s", i, len(LABELS), l, out["degree"][l])
            log.info("      orphans %s: %d %s", l, len(orph), sorted(orph)[:10])
        out["drug_degree_by_type"] = s.run(
            "MATCH (d:Drug) WITH d, COUNT{(d)-[:CAUSES]->()} AS causes, COUNT{(d)-[:REPORTED_WITH]->()} AS faers, "
            "COUNT{(d)-[:TARGETS]->()} AS targets, COUNT{(d)-[:INTERACTS_WITH]-()} AS ddi, "
            "COUNT{(d)-[:CONTRAINDICATED_IN]->()} AS contra "
            "RETURN percentileCont(causes, 0.5) AS causes_median, percentileCont(faers, 0.5) AS faers_median, "
            "percentileCont(targets, 0.5) AS targets_median, percentileCont(ddi, 0.5) AS ddi_median, "
            "percentileCont(contra, 0.5) AS contra_median, sum(CASE WHEN causes = 0 THEN 1 ELSE 0 END) AS no_causes, "
            "sum(CASE WHEN faers = 0 THEN 1 ELSE 0 END) AS no_faers, sum(CASE WHEN targets = 0 THEN 1 ELSE 0 END) AS no_targets, "
            "sum(CASE WHEN ddi = 0 THEN 1 ELSE 0 END) AS no_ddi").single().data()
        log.info("Drug degree by type (medians, and drugs with none): %s", out["drug_degree_by_type"])

        out["spot_checks"] = {}
        for name, q in SPOT.items():
            rows = s.run(q).data()
            out["spot_checks"][name] = rows
            log.info("spot check %s: %d rows", name, len(rows))
            for r in rows[:40]:
                log.info("    %s", r)
    (KG / "validation.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", KG / "validation.json")


if __name__ == "__main__":
    main()
