"""Small cached client for PubChem PUG-REST (https://pubchem.ncbi.nlm.nih.gov/rest/pug).

Used to recover full drug names for SIDER, whose drug_names.tsv keeps only the
first token of each name. Each compound's raw PubChem record (Title, synonym
list) is cached as one JSON file per CID under data/raw/pubchem_cache/.

PubChem limits: 5 requests/second and 400 requests/minute. We send at most
one request every 0.25 s (4/s, 240/min), batch up to 100 CIDs per request,
and back off on HTTP 503 / "server busy" responses.
"""

from __future__ import annotations

import json
import logging
import time

import requests

from src.ingest.common import RAW

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"
CACHE = RAW / "pubchem_cache"
MIN_INTERVAL = 0.25
BATCH = 100
log = logging.getLogger("pubchem")

_session = requests.Session()
_last = 0.0
stats = {"cache_hits": 0, "live_requests": 0}


def _post(op: str, cids: list[int]) -> dict | None:
    """POST a batch; returns parsed JSON, or None if PubChem rejects the batch (400/404)."""
    global _last
    for attempt in range(6):
        wait = MIN_INTERVAL - (time.monotonic() - _last)
        if wait > 0:
            time.sleep(wait)
        _last = time.monotonic()
        r = _session.post(f"{BASE}/{op}/JSON", data={"cid": ",".join(map(str, cids))}, timeout=60)
        stats["live_requests"] += 1
        if r.status_code in (429, 503) or r.status_code >= 500:
            backoff = 2 ** (attempt + 1)
            log.warning("PubChem %s on %s (%d cids); retrying in %ss", r.status_code, op, len(cids), backoff)
            time.sleep(backoff)
            continue
        if r.status_code in (400, 404):
            return None
        r.raise_for_status()
        return r.json()
    raise RuntimeError(f"PubChem {op} failed after retries")


def _fetch(cids: list[int]) -> dict[int, dict]:
    """Title and synonyms for a batch of CIDs; falls back to one-by-one if a batch is rejected."""
    out: dict[int, dict] = {c: {"cid": c, "title": None, "synonyms": []} for c in cids}
    t = _post("property/Title", cids)
    s = _post("synonyms", cids)
    if (t is None or s is None) and len(cids) > 1:
        for c in cids:
            out.update(_fetch([c]))
        return out
    for p in (t or {}).get("PropertyTable", {}).get("Properties", []):
        out[p["CID"]]["title"] = p.get("Title")
    for info in (s or {}).get("InformationList", {}).get("Information", []):
        if "CID" in info:
            out[info["CID"]]["synonyms"] = info.get("Synonym", [])
    return out


def records(cids: list[int]) -> dict[int, dict]:
    """{cid: {"cid", "title", "synonyms"}} for every CID, using the cache where possible."""
    CACHE.mkdir(parents=True, exist_ok=True)
    out, todo = {}, []
    for c in cids:
        f = CACHE / f"{c}.json"
        if f.exists():
            out[c] = json.loads(f.read_text(encoding="utf-8"))
            stats["cache_hits"] += 1
        else:
            todo.append(c)
    for i in range(0, len(todo), BATCH):
        batch = todo[i:i + BATCH]
        got = _fetch(batch)
        for c, rec in got.items():
            (CACHE / f"{c}.json").write_text(json.dumps(rec), encoding="utf-8")
        out.update(got)
        log.info("PubChem: fetched %d / %d uncached CIDs", min(i + BATCH, len(todo)), len(todo))
    return out
