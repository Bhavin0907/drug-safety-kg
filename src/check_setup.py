"""Phase 0 setup verification.

Checks, each independent so one failure does not hide the others:
  1. .env loads and has the required keys
  2. Neo4j is reachable; prints server version and APOC version
  3. RxNorm, SIDER and DDI raw files exist; prints sizes
  4. openFDA label API and RxNav API each answer one request
  5. Public DrugCentral Postgres answers one query

Usage (from repo root):
    .venv\\Scripts\\python.exe src\\check_setup.py

Exits 0 if every check passes, 1 otherwise.
"""

from __future__ import annotations

import logging
import os
import sys
import time
from pathlib import Path

import requests
from dotenv import load_dotenv

REPO_ROOT = Path(__file__).resolve().parents[1]
RAW = REPO_ROOT / "data" / "raw"
TEST_DRUG = "warfarin"  # one well-known drug used across all API checks
HTTP_TIMEOUT = 30

log = logging.getLogger("check_setup")


def human_size(n_bytes: int) -> str:
    size = float(n_bytes)
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            return f"{size:,.1f} {unit}"
        size /= 1024
    return f"{size:,.1f} GB"


def get_with_backoff(url: str, params: dict, retries: int = 3) -> requests.Response:
    """GET with exponential backoff on HTTP 429 (rate limit)."""
    for attempt in range(retries):
        resp = requests.get(url, params=params, timeout=HTTP_TIMEOUT)
        if resp.status_code != 429:
            resp.raise_for_status()
            return resp
        wait = 2 ** attempt
        log.warning("HTTP 429 from %s, retrying in %ss", url, wait)
        time.sleep(wait)
    resp.raise_for_status()
    return resp


# ---------------------------------------------------------------- 1. .env
def check_env() -> None:
    env_path = REPO_ROOT / ".env"
    if not env_path.exists():
        raise FileNotFoundError(f"{env_path} not found")
    load_dotenv(env_path)
    required = ["NEO4J_URI", "NEO4J_USER", "NEO4J_PASSWORD", "OPENFDA_API_KEY"]
    missing = [k for k in required if not os.getenv(k)]
    if missing:
        raise KeyError(f"missing or empty in .env: {', '.join(missing)}")
    log.info("All %d keys present: %s (values not shown)", len(required), ", ".join(required))
    log.info("NEO4J_URI = %s", os.getenv("NEO4J_URI"))


# ---------------------------------------------------------------- 2. Neo4j
def check_neo4j() -> None:
    from neo4j import GraphDatabase

    uri = os.environ["NEO4J_URI"]
    auth = (os.environ["NEO4J_USER"], os.environ["NEO4J_PASSWORD"])
    with GraphDatabase.driver(uri, auth=auth) as driver:
        driver.verify_connectivity()
        records, _, _ = driver.execute_query(
            "CALL dbms.components() YIELD name, versions, edition "
            "RETURN name, versions, edition"
        )
        for r in records:
            edition = f" ({r['edition']} edition)" if r["edition"] else ""
            log.info("Neo4j component: %s %s%s", r["name"], ", ".join(r["versions"]), edition)

        records, _, _ = driver.execute_query("MATCH (n) RETURN count(n) AS n")
        log.info("Nodes currently in database: %d", records[0]["n"])

        try:
            records, _, _ = driver.execute_query("RETURN apoc.version() AS v")
            log.info("APOC version: %s", records[0]["v"])
        except Exception as exc:  # APOC missing is a setup error per CLAUDE.md
            raise RuntimeError(f"Neo4j reachable but APOC not available: {exc}") from exc


# ---------------------------------------------------------------- 3. Raw files
def check_raw_files() -> None:
    expected = {
        "RxNorm": [RAW / "rxnorm" / "rrf" / f for f in ("RXNCONSO.RRF", "RXNREL.RRF", "RXNSAT.RRF")],
        "SIDER": [
            RAW / "sider" / f
            for f in ("drug_names.tsv", "meddra_all_se.tsv", "meddra_freq.tsv", "meddra_all_indications.tsv")
        ],
    }
    missing: list[str] = []
    for dataset, paths in expected.items():
        for p in paths:
            if p.exists():
                log.info("%-7s %-30s %12s", dataset, p.name, human_size(p.stat().st_size))
            else:
                log.error("%-7s %-30s MISSING", dataset, p.name)
                missing.append(str(p.relative_to(REPO_ROOT)))

    # DDIExtraction 2013 corpus: count XML documents per split.
    ddi_root = RAW / "ddi" / "DDICorpus-2013" / "DDICorpus"
    for split in ("Train", "Test"):
        split_dir = ddi_root / split
        xmls = list(split_dir.rglob("*.xml")) if split_dir.exists() else []
        if not xmls:
            log.error("DDI     %-30s MISSING or no XML files", f"{split}/")
            missing.append(str(split_dir.relative_to(REPO_ROOT)))
            continue
        total = sum(x.stat().st_size for x in xmls)
        log.info("DDI     %-30s %12s  (%d XML files)", f"{split}/", human_size(total), len(xmls))
        for sub in sorted(d for d in split_dir.iterdir() if d.is_dir()):
            n = len(list(sub.rglob("*.xml")))
            log.info("          %-28s %d XML files", sub.name, n)

    if missing:
        raise FileNotFoundError(f"missing: {missing}")


# ---------------------------------------------------------------- 4. Web APIs
def check_openfda() -> None:
    url = "https://api.fda.gov/drug/label.json"
    params = {
        "search": f'openfda.generic_name:"{TEST_DRUG}"',
        "limit": 1,
        "api_key": os.environ["OPENFDA_API_KEY"],
    }
    data = get_with_backoff(url, params).json()
    total = data["meta"]["results"]["total"]
    label = data["results"][0]
    ofda = label.get("openfda", {})
    log.info("openFDA labels matching %s: %d", TEST_DRUG, total)
    log.info(
        "First label: brand=%s set_id=%s effective_time=%s rxcui_count=%d",
        ofda.get("brand_name", ["?"])[0],
        label.get("set_id"),
        label.get("effective_time"),
        len(ofda.get("rxcui", [])),
    )
    sections = [s for s in ("contraindications", "warnings", "boxed_warning", "drug_interactions",
                            "adverse_reactions", "mechanism_of_action") if s in label]
    log.info("Safety sections present: %s", ", ".join(sections) or "none")


def check_rxnav() -> None:
    url = "https://rxnav.nlm.nih.gov/REST/rxcui.json"
    data = get_with_backoff(url, {"name": TEST_DRUG}).json()
    ids = data.get("idGroup", {}).get("rxnormId", [])
    if not ids:
        raise ValueError(f"RxNav returned no RxCUI for {TEST_DRUG}")
    log.info("RxNav: %s -> RxCUI %s", TEST_DRUG, ", ".join(ids))


# ---------------------------------------------------------------- 5. DrugCentral
def check_drugcentral() -> None:
    import psycopg2

    conn = psycopg2.connect(
        host="unmtid-dbs.net", port=5433, dbname="drugcentral",
        user="drugman", password="dosage", connect_timeout=20,
    )
    try:
        with conn.cursor() as cur:
            cur.execute("SELECT version()")
            log.info("Postgres: %s", cur.fetchone()[0].split(",")[0])
            try:
                cur.execute("SELECT version, dtime FROM dbversion ORDER BY dtime DESC LIMIT 1")
                ver, dtime = cur.fetchone()
                log.info("DrugCentral db version %s (%s)", ver, dtime)
            except psycopg2.Error as exc:
                conn.rollback()
                log.warning("Could not read dbversion table: %s", exc)
            cur.execute("SELECT count(*) FROM structures")
            log.info("Drugs in structures table: %d", cur.fetchone()[0])
            cur.execute("SELECT id, name, cas_reg_no FROM structures WHERE lower(name) = %s", (TEST_DRUG,))
            row = cur.fetchone()
            if row is None:
                raise ValueError(f"{TEST_DRUG} not found in DrugCentral structures")
            log.info("Lookup: id=%s name=%s CAS=%s", *row)
    finally:
        conn.close()


CHECKS = [
    ("1. .env", check_env),
    ("2. Neo4j", check_neo4j),
    ("3. Raw files", check_raw_files),
    ("4a. openFDA label API", check_openfda),
    ("4b. RxNav API", check_rxnav),
    ("5. DrugCentral Postgres", check_drugcentral),
]


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S")
    logging.getLogger("neo4j").setLevel(logging.WARNING)
    results: list[tuple[str, bool, str]] = []
    for name, fn in CHECKS:
        log.info("=== %s ===", name)
        try:
            fn()
            results.append((name, True, ""))
        except Exception as exc:
            log.error("FAILED: %s: %s", type(exc).__name__, exc)
            results.append((name, False, f"{type(exc).__name__}: {exc}"))

    print("\nSummary")
    for name, ok, err in results:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -> {err[:150]}" if err else ""))
    n_ok = sum(ok for _, ok, _ in results)
    print(f"{n_ok}/{len(results)} checks passed")
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
