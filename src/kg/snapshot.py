"""Snapshot of the knowledge graph before label-derived edges are loaded (Phase 2 step 2.8 prerequisite).

Phase 6 evaluates two graph configurations: the Phase 3-5 graph (DrugCentral, SIDER, FAERS) and the
same graph plus FDA-label edges from Phase 2. This script preserves the first in two ways:

  python -m src.kg.snapshot manifest [--name NAME]
      reads every relationship and node and writes docs/kg/snapshots/<NAME>.json (committed):
      relationship counts per (source, type), node counts per label, and two SHA-256 hashes over
      the relationships sorted by (edge_id, type): one over type and edge_id alone (which edges
      exist; an edge_id encodes source, type, endpoints and source record, Phase 3) and one over
      each edge's type, endpoint node keys and complete property map (what they say). Fails if
      a relationship has no edge_id or two of one type share one.

  python -m src.kg.snapshot backup [--name NAME]
      takes an online backup of the database with neo4j-admin (the live database is neither
      stopped nor changed) into data/processed/kg/snapshots/<NAME>/ (gitignored), recomputes the
      manifest after the backup to show that nothing changed while it ran, and adds the artifact's
      file name, size and SHA-256 to the manifest. Needs NEO4J_HOME (the DBMS directory) and
      JAVA_HOME (a Java 21+ runtime) in the environment or .env.

  python -m src.kg.snapshot verify [--name NAME] [--exclude-source "FDA label"]
      recomputes the manifest over the live graph, leaving out relationships of the excluded
      sources, and compares it with the stored one. This is how Phase 6 confirms that its
      "without label edges" configuration is exactly the snapshot.

Restoring the backup: neo4j-admin database restore --from-path=<artifact> --overwrite-destination
(or into a second database name) with the DBMS stopped.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone
from pathlib import Path

from src.ingest.common import get_logger, start_logging
from src.kg.common import KG, REPO_ROOT, driver
from src.kg.schema import NODE_KEYS

MANIFESTS = REPO_ROOT / "docs" / "kg" / "snapshots"
BACKUPS = KG / "snapshots"
DEFAULT = "pre_label_edges"
FETCH = 20000

log = get_logger("kg_snapshot")


def node_key(labels: list[str], props: dict) -> str:
    for label in sorted(labels):
        if label in NODE_KEYS:
            return f"{label}:{props.get(NODE_KEYS[label])}"
    raise SystemExit(f"node with labels {labels} has no schema key")


def compute(exclude: list[str]) -> dict:
    """Manifest fields for the live graph, leaving out relationships whose source is in exclude.

    Rows are streamed unsorted; each is reduced to (edge_id, type, sha256 of its canonical line),
    and the hashes are taken over these sorted by (edge_id, type), so the result does not depend
    on the order Neo4j returns them in. edge_id is unique per relationship type (Phase 3)."""
    q = ("MATCH (a)-[r]->(b) WHERE NOT coalesce(r.source, '') IN $ex "
         "RETURN r.edge_id AS id, type(r) AS t, r.source AS src, labels(a) AS la, properties(a) AS pa, "
         "labels(b) AS lb, properties(b) AS pb, properties(r) AS pr")
    rows, counts = [], {}
    with driver() as d, d.session() as s:
        for i, rec in enumerate(s.run(q, ex=exclude, fetch_size=FETCH), 1):
            if rec["id"] is None:
                raise SystemExit(f"a {rec['t']} relationship has no edge_id; the manifest needs one per edge")
            line = json.dumps([rec["id"], rec["t"], node_key(rec["la"], rec["pa"]),
                               node_key(rec["lb"], rec["pb"]), rec["pr"]],
                              sort_keys=True, ensure_ascii=False, default=str)
            rows.append((rec["id"], rec["t"], hashlib.sha256(line.encode()).digest()))
            k = f"{rec['src']}|{rec['t']}"
            counts[k] = counts.get(k, 0) + 1
            if i % 100000 == 0:
                log.info("read %d relationships", i)
        nodes = {r["l"]: r["n"] for r in s.run("MATCH (x) UNWIND labels(x) AS l RETURN l, count(*) AS n ORDER BY l")}
        version = s.run("CALL dbms.components() YIELD name, versions, edition WHERE name = 'Neo4j Kernel' "
                        "RETURN versions[0] AS v, edition AS e").single()
    rows.sort(key=lambda r: (r[0], r[1]))
    ids, full = hashlib.sha256(), hashlib.sha256()
    for j, (eid, t, h) in enumerate(rows):
        if j and (eid, t) == rows[j - 1][:2]:
            raise SystemExit(f"duplicate edge_id {eid} for {t}")
        ids.update(f"{t}|{eid}\n".encode())
        full.update(h)
    return {"relationships": len(rows), "relationships_by_source_type": dict(sorted(counts.items())),
            "nodes_by_label": nodes, "sha256_edge_ids": ids.hexdigest(),
            "sha256_edges_with_properties": full.hexdigest(), "excluded_sources": exclude,
            "neo4j": f"{version['v']} {version['e']}"}


def manifest(name: str) -> dict:
    m = compute([])
    m.update({"name": name, "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
              "database": "neo4j"})
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    path = MANIFESTS / f"{name}.json"
    path.write_text(json.dumps(m, indent=1, ensure_ascii=False), encoding="utf-8")
    log.info("wrote %s: %d relationships, ids %s", path.relative_to(REPO_ROOT), m["relationships"],
             m["sha256_edge_ids"][:16])
    return m


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def backup(name: str) -> None:
    from dotenv import load_dotenv
    load_dotenv(REPO_ROOT / ".env")
    home, java = os.environ.get("NEO4J_HOME"), os.environ.get("JAVA_HOME")
    if not home or not java:
        raise SystemExit("set NEO4J_HOME (DBMS directory) and JAVA_HOME (Java 21+) first")
    before = manifest(name)
    out = BACKUPS / name
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"{out} is not empty; choose another --name")
    out.mkdir(parents=True, exist_ok=True)
    admin = Path(home) / "bin" / ("neo4j-admin.bat" if os.name == "nt" else "neo4j-admin")
    cmd = [str(admin), "database", "backup", "--from=localhost:6362", f"--to-path={out}", "--compress=true", "neo4j"]
    log.info("running %s", " ".join(cmd))
    t0 = datetime.now(timezone.utc)
    subprocess.run(cmd, check=True, env={**os.environ, "NEO4J_HOME": home, "JAVA_HOME": java})
    after = compute([])
    for k in ("relationships", "sha256_edge_ids", "sha256_edges_with_properties", "nodes_by_label"):
        if before[k] != after[k]:
            raise SystemExit(f"the graph changed while the backup ran ({k}); take it again")
    artifacts = sorted(p for p in out.iterdir() if p.is_file())
    before["backup"] = {
        "tool": "neo4j-admin database backup (online, compressed)",
        "taken": t0.isoformat(timespec="seconds"),
        "location": str(out.relative_to(REPO_ROOT)).replace("\\", "/"),
        "artifacts": [{"file": p.name, "bytes": p.stat().st_size, "sha256": sha256_file(p)} for p in artifacts],
        "graph_unchanged_during_backup": True,
    }
    (MANIFESTS / f"{name}.json").write_text(json.dumps(before, indent=1, ensure_ascii=False), encoding="utf-8")
    log.info("backup done: %s", [(a["file"], a["bytes"]) for a in before["backup"]["artifacts"]])


def verify(name: str, exclude: list[str]) -> None:
    stored = json.loads((MANIFESTS / f"{name}.json").read_text(encoding="utf-8"))
    now = compute(exclude)
    keys = ("relationships", "relationships_by_source_type", "sha256_edge_ids", "sha256_edges_with_properties")
    diff = [k for k in keys if stored[k] != now[k]]
    if diff:
        for k in diff:
            log.error("%s differs: stored %s, now %s", k, stored[k], now[k])
        raise SystemExit(f"graph without {exclude} does not match snapshot {name}")
    log.info("graph without %s matches snapshot %s (%d relationships)", exclude, name, now["relationships"])


def main() -> None:
    start_logging(log)
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["manifest", "backup", "verify"])
    ap.add_argument("--name", default=DEFAULT)
    ap.add_argument("--exclude-source", action="append", default=None)
    a = ap.parse_args()
    if a.cmd == "manifest":
        manifest(a.name)
    elif a.cmd == "backup":
        backup(a.name)
    else:
        verify(a.name, a.exclude_source or ["FDA label"])


if __name__ == "__main__":
    main()
