"""Shared helpers for Phase 3: Neo4j access, batched writes, provenance constants."""
from __future__ import annotations

import math
import os
from datetime import date

import numpy as np
import pandas as pd

from src.ingest.common import PROCESSED, REPO_ROOT

KG = PROCESSED / "kg"          # node and edge tables built in Phase 3 (gitignored)
BATCH = 5000                   # rows per write transaction

# provenance per source (source_date and source_version as recorded in the Phase 1 tables)
SIDER = {"source": "SIDER", "source_version": "4.1", "source_date": "2015-10-21",
         # no release date is stated in the SIDER data; 2015-10-21 is the timestamp of the 4.1 files
         "source_date_basis": "file timestamp (proxy for release date)"}
DRUGCENTRAL = {"source": "DrugCentral", "source_version": "56", "source_date": "2026-09-02",
               "source_date_basis": "database timestamp (dbversion)"}
FAERS = {"source": "FAERS", "source_version": "openFDA release 2026-10-28", "source_date": "2026-10-28",
         "source_date_basis": "openFDA last_updated"}
# evidence class (CLAUDE.md ranking: FDA label > curated > disproportionality signal > text-mined)
EVIDENCE_CLASS = {"SIDER": "curated", "DrugCentral": "curated", "FAERS": "disproportionality_signal",
                  "FDA label": "regulatory_label"}


# Polarity guard (Phase 2 step 2.8). FDA-label edges carry polarity = "affirmed" or "negated"; a negated
# edge records that a label DENIES the relation ("no interaction was observed"). It must never be read as
# an assertion. Every query that reads relationships as claims (paths, claim tables, retrieval, context)
# applies one of these conditions; edges without the property (all other sources) are affirmed.
# tests/test_negation_guard.py checks that every such query uses them and that negated edges stay out.
def affirmed(var: str) -> str:
    """Cypher condition: relationship `var` is not a negated statement."""
    return f"coalesce({var}.polarity, 'affirmed') <> 'negated'"


AFFIRMED_PATH = "all(r_ IN relationships(p) WHERE coalesce(r_.polarity, 'affirmed') <> 'negated')"


def driver():
    from dotenv import load_dotenv
    from neo4j import GraphDatabase
    load_dotenv(REPO_ROOT / ".env")
    return GraphDatabase.driver(os.environ["NEO4J_URI"],
                                auth=(os.environ["NEO4J_USER"], os.environ["NEO4J_PASSWORD"]))


def clean(v):
    """Python value safe for Neo4j: NaN/NA -> None, numpy scalars -> Python, arrays -> lists."""
    if isinstance(v, (list, tuple, np.ndarray)):
        return [clean(x) for x in v]
    if v is None or v is pd.NA or v is pd.NaT:
        return None
    if isinstance(v, float) and math.isnan(v):
        return None
    if isinstance(v, np.generic):
        v = v.item()
        return None if isinstance(v, float) and math.isnan(v) else v
    if isinstance(v, (pd.Timestamp, date)):
        return v.isoformat()[:10]
    return v


def records(df: pd.DataFrame) -> list[dict]:
    cols = list(df.columns)
    return [{c: clean(v) for c, v in zip(cols, row)} for row in df.itertuples(index=False, name=None)]


def write(session, query: str, df: pd.DataFrame, log, what: str, batch: int = BATCH) -> int:
    """Run `query` (which reads $rows) over df in batches; logs progress after every batch."""
    rows = records(df)
    n = len(rows)
    for i in range(0, n, batch):
        session.run(query, rows=rows[i:i + batch]).consume()
        log.info("  %s: %d / %d written", what, min(i + batch, n), n)
    return n


def delete_edges(session, rel: str, source: str, log) -> None:
    """Remove one source's relationships of one type, so a re-run replaces exactly what it loaded."""
    q = (f"MATCH ()-[r:{rel}]->() WHERE r.source = $source "
         "CALL (r) { DELETE r } IN TRANSACTIONS OF 10000 ROWS")
    session.run(q, source=source).consume()
    log.info("  removed earlier %s edges from %s (if any)", rel, source)
