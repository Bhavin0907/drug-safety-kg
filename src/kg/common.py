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


# Claim-edge guard (Phase 2 step 2.8; Phase 6 graph configurations). Every query that reads relationships as
# claims (paths, claim tables, retrieval, context) applies claim_edge() or claim_path(); it admits an edge when
#   1. it is not a negated statement: FDA-label edges carry polarity = "affirmed" or "negated", and a negated
#      edge records that a label DENIES the relation ("no interaction was observed"), so it must never be read
#      as an assertion (edges of other sources have no polarity and count as affirmed); and
#   2. its source is in the active graph configuration (below).
# tests/test_negation_guard.py checks that every such query uses them and that excluded edges stay out.
#
# Graph configurations (Phase 6 compares them). "full" is the live graph. "pre_label" leaves out every
# FDA-label edge, which is the graph of docs/kg/snapshots/pre_label_edges.json (src/kg/snapshot.py verify
# checks that it still reproduces the manifest). Select with the environment variable KG_CONFIGURATION or
# set_configuration() before running a step; outputs of configuration-dependent steps are written to
# tagged() paths, so the two configurations never overwrite each other.
GRAPH_CONFIGURATIONS = {"full": [], "pre_label": ["FDA label"]}     # name -> excluded sources
_configuration = os.environ.get("KG_CONFIGURATION", "full")


def set_configuration(name: str) -> None:
    global _configuration
    if name not in GRAPH_CONFIGURATIONS:
        raise SystemExit(f"unknown graph configuration {name!r}; one of {sorted(GRAPH_CONFIGURATIONS)}")
    _configuration = name


def configuration() -> str:
    if _configuration not in GRAPH_CONFIGURATIONS:
        raise SystemExit(f"KG_CONFIGURATION={_configuration!r}: one of {sorted(GRAPH_CONFIGURATIONS)}")
    return _configuration


def excluded_sources() -> list[str]:
    return list(GRAPH_CONFIGURATIONS[configuration()])


def tagged(path):
    """Output path for the active configuration: unchanged for "full", name_<configuration>.ext otherwise."""
    c = configuration()
    return path if c == "full" else path.with_name(f"{path.stem}_{c}{path.suffix}")


def affirmed(var: str) -> str:
    """Cypher condition: relationship `var` is not a negated statement (polarity only; readers use claim_edge)."""
    return f"coalesce({var}.polarity, 'affirmed') <> 'negated'"


def claim_edge(var: str) -> str:
    """Cypher condition: relationship `var` may be read as a claim in the active graph configuration."""
    ex = excluded_sources()
    src = "" if not ex else " AND NOT coalesce({v}.source, '') IN [{l}]".format(
        v=var, l=", ".join("'" + x.replace("'", "\\'") + "'" for x in ex))
    return affirmed(var) + src


def claim_path(p: str = "p") -> str:
    """Cypher condition: every relationship of path `p` may be read as a claim."""
    return f"all(r_ IN relationships({p}) WHERE {claim_edge('r_')})"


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
