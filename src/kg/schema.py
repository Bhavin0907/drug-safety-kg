"""Phase 3, step 3.1: graph schema and constraints (Neo4j).

The ontology is described in docs/kg/ontology.md. This module only creates constraints and indexes;
it loads no data. Every statement uses IF NOT EXISTS, so it is safe to re-run.

Node keys (unique and required):
  Drug.rxcui           RxNorm ingredient RxCUI (string), after merging the RxNorm split pairs
  Reaction.pt_key      MedDRA preferred term, case-folded with spelling variants unified (norm_key)
  Condition.condition_id
  Target.target_id     "dc_target:<DrugCentral target id>"
  DrugClass.class_id   "dc_class:<vocabulary>:<code>" or "dc_ddiclass:<DrugCentral DDI class name>"

Relationships (Novelty 1): every relationship must carry edge_id (unique per type, deterministic, so
loads are idempotent and later sources add edges without touching existing ones), source,
source_version and source_date. The same fact from two sources is two relationships with different
edge_id and source; nothing merges them.
"""
from __future__ import annotations

import os

from src.ingest.common import REPO_ROOT, get_logger, start_logging

log = get_logger("kg_schema")

NODE_KEYS = {"Drug": "rxcui", "Reaction": "pt_key", "Condition": "condition_id", "Target": "target_id",
             "DrugClass": "class_id"}
REL_TYPES = ["CAUSES", "REPORTED_WITH", "INDICATED_FOR", "CONTRAINDICATED_IN", "TARGETS", "IN_CLASS",
             "INTERACTS_WITH",
             # Phase 2 step 2.8: Drug -> Target relations stated in FDA labels (enzyme or transporter roles)
             "INHIBITS", "INDUCES", "METABOLIZED_BY"]
REQUIRED_REL_PROPS = ["edge_id", "source", "source_version", "source_date"]
NODE_INDEXES = {"Drug": ["name"], "Reaction": ["pt_name"], "Condition": ["name", "umls_cui"],
                "Target": ["name"], "DrugClass": ["name"]}
REL_INDEXES = ["source"]  # every relationship type: filter or ablate by source


def statements() -> list[str]:
    out = []
    for label, key in NODE_KEYS.items():
        out.append(f"CREATE CONSTRAINT {label.lower()}_key IF NOT EXISTS FOR (n:{label}) REQUIRE n.{key} IS NODE KEY")
    for rel in REL_TYPES:
        out.append(f"CREATE CONSTRAINT {rel.lower()}_edge_id IF NOT EXISTS FOR ()-[r:{rel}]-() "
                   f"REQUIRE r.edge_id IS UNIQUE")
        for p in REQUIRED_REL_PROPS:
            out.append(f"CREATE CONSTRAINT {rel.lower()}_{p}_exists IF NOT EXISTS FOR ()-[r:{rel}]-() "
                       f"REQUIRE r.{p} IS NOT NULL")
        for p in REL_INDEXES:
            out.append(f"CREATE INDEX {rel.lower()}_{p} IF NOT EXISTS FOR ()-[r:{rel}]-() ON (r.{p})")
    for label, props in NODE_INDEXES.items():
        for p in props:
            out.append(f"CREATE INDEX {label.lower()}_{p} IF NOT EXISTS FOR (n:{label}) ON (n.{p})")
    return out


def driver():
    from dotenv import load_dotenv
    from neo4j import GraphDatabase
    load_dotenv(REPO_ROOT / ".env")
    return GraphDatabase.driver(os.environ["NEO4J_URI"],
                                auth=(os.environ["NEO4J_USER"], os.environ["NEO4J_PASSWORD"]))


def main() -> None:
    start_logging(log)
    with driver() as d, d.session() as s:
        for q in statements():
            s.run(q).consume()
        cons = s.run("SHOW CONSTRAINTS YIELD name, type RETURN name, type").data()
        idx = s.run("SHOW INDEXES YIELD name, type WHERE type <> 'LOOKUP' RETURN name, type").data()
        n = s.run("MATCH (n) RETURN count(n) AS n").single()["n"]
    log.info("constraints: %d (%s)", len(cons), sorted({c["type"] for c in cons}))
    log.info("indexes (excluding lookup, including those backing constraints): %d", len(idx))
    log.info("nodes in database: %d (schema only, nothing loaded)", n)


if __name__ == "__main__":
    main()
