"""Cached openFDA client (Phase 1, steps 4 and 5).

Every response is written to disk before it is used, keyed by endpoint and query, so runs are
resumable and repeatable. "No matches" (HTTP 404 NOT_FOUND) is a valid answer and is cached too.
Rate: openFDA allows 240 requests/min with an API key; we stay at <= 200/min. HTTP 429, 5xx and
network errors back off exponentially. The API key comes from .env (OPENFDA_API_KEY) and is
never written to the cache key or the cached file.
"""
from __future__ import annotations

import hashlib
import json
import logging
import os
import time
from pathlib import Path

import requests
from dotenv import load_dotenv

from src.ingest.common import REPO_ROOT

load_dotenv(REPO_ROOT / ".env")
BASE = "https://api.fda.gov"
MIN_INTERVAL = 0.3  # seconds between live requests (200/min)
log = logging.getLogger("openfda")
_session = requests.Session()
_last = 0.0
stats = {"cache_hits": 0, "live_requests": 0}


class OpenFDAError(RuntimeError):
    """HTTP error from openFDA; the message names the query but not the URL or API key."""

    def __init__(self, status: int, query: str):
        super().__init__(f"openFDA HTTP {status} for {query}")
        self.status = status


def get(endpoint: str, params: dict, cache_dir: Path) -> dict:
    """GET {BASE}/{endpoint}.json with params; returns the JSON body ({} results on 404)."""
    global _last
    cache_dir.mkdir(parents=True, exist_ok=True)
    key = endpoint + "?" + "&".join(f"{k}={params[k]}" for k in sorted(params))
    f = cache_dir / (hashlib.sha1(key.encode()).hexdigest() + ".json")
    if f.exists():
        stats["cache_hits"] += 1
        return json.loads(f.read_text(encoding="utf-8"))["response"]
    q = dict(params)
    if os.getenv("OPENFDA_API_KEY"):
        q["api_key"] = os.environ["OPENFDA_API_KEY"]
    for attempt in range(8):
        wait = MIN_INTERVAL - (time.monotonic() - _last)
        if wait > 0:
            time.sleep(wait)
        _last = time.monotonic()
        try:
            r = _session.get(f"{BASE}/{endpoint}.json", params=q, timeout=60)
        except (requests.ConnectionError, requests.Timeout) as e:
            backoff = 2 ** attempt
            log.warning("openFDA %s for %s; retrying in %ss", type(e).__name__, key, backoff)
            time.sleep(backoff)
            continue
        if r.status_code == 429 or r.status_code >= 500:
            backoff = 2 ** attempt
            log.warning("openFDA HTTP %s for %s; retrying in %ss", r.status_code, key, backoff)
            time.sleep(backoff)
            continue
        if r.status_code == 404:  # NOT_FOUND = no matching records
            data = {"meta": None, "results": []}
        elif r.status_code >= 400:  # never let the URL (which carries the API key) reach a log or traceback
            raise OpenFDAError(r.status_code, key)
        else:
            data = r.json()
        stats["live_requests"] += 1
        f.write_text(json.dumps({"request": key, "response": data}), encoding="utf-8")
        return data
    raise RuntimeError(f"openFDA request failed after retries: {key}")


def total(data: dict) -> int:
    """meta.results.total of a search response (0 when nothing matched)."""
    return int(((data.get("meta") or {}).get("results") or {}).get("total") or 0)
