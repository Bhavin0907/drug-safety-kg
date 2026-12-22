"""Small cached client for the public RxNav REST API (https://rxnav.nlm.nih.gov).

Every response is cached as JSON under data/raw/rxnav_cache/, so re-runs make no
network calls. RxNav allows ~20 requests/second; we stay well below that and
back off on HTTP 429 / 5xx.
"""

from __future__ import annotations

import hashlib
import json
import logging
import time

import requests

from src.ingest.common import RAW

BASE = "https://rxnav.nlm.nih.gov/REST"
CACHE = RAW / "rxnav_cache"
MIN_INTERVAL = 0.1  # seconds between live requests
log = logging.getLogger("rxnav")

_session = requests.Session()
_last = 0.0
stats = {"cache_hits": 0, "live_requests": 0}


def _get(path: str, params: dict) -> dict:
    global _last
    CACHE.mkdir(parents=True, exist_ok=True)
    key = path + "?" + "&".join(f"{k}={params[k]}" for k in sorted(params))
    f = CACHE / (hashlib.sha1(key.encode()).hexdigest() + ".json")
    if f.exists():
        stats["cache_hits"] += 1
        return json.loads(f.read_text(encoding="utf-8"))["response"]
    for attempt in range(6):
        wait = MIN_INTERVAL - (time.monotonic() - _last)
        if wait > 0:
            time.sleep(wait)
        _last = time.monotonic()
        try:
            r = _session.get(f"{BASE}/{path}", params=params, timeout=30)
        except (requests.ConnectionError, requests.Timeout) as e:  # network errors: back off and retry too
            backoff = 2 ** attempt
            log.warning("RxNav %s for %s; retrying in %ss", type(e).__name__, key, backoff)
            time.sleep(backoff)
            continue
        if r.status_code == 429 or r.status_code >= 500:
            backoff = 2 ** attempt
            log.warning("RxNav %s for %s; retrying in %ss", r.status_code, key, backoff)
            time.sleep(backoff)
            continue
        r.raise_for_status()
        data = r.json()
        stats["live_requests"] += 1
        f.write_text(json.dumps({"request": key, "response": data}), encoding="utf-8")
        return data
    raise RuntimeError(f"RxNav request failed after retries: {key}")


def exact_rxcuis(name: str) -> list[str]:
    """RxCUIs whose name matches exactly (search=0; case-insensitive, no normalisation).
    Normalised search (search=2) was dropped: it mapped the synonym "Amidal" to the
    brand Amidate (etomidate) for an amiloride product."""
    d = _get("rxcui.json", {"name": name, "search": 0})
    return d.get("idGroup", {}).get("rxnormId", []) or []


def unii_rxcuis(unii: str) -> list[str]:
    """RxCUIs carrying this FDA UNII code (searches all of RxNorm, not only Prescribable)."""
    d = _get("rxcui.json", {"idtype": "UNII_CODE", "id": unii})
    return d.get("idGroup", {}).get("rxnormId", []) or []


def approximate(name: str, max_entries: int = 1) -> list[dict]:
    """approximateTerm candidates: dicts with rxcui, name, score, rank, source."""
    d = _get("approximateTerm.json", {"term": name, "maxEntries": max_entries})
    return d.get("approximateGroup", {}).get("candidate", []) or []


def ingredients_of(rxcui: str) -> list[tuple[str, str]]:
    """(rxcui, name) of the IN concept(s) for any RxCUI; an IN returns itself."""
    d = _get(f"rxcui/{rxcui}/related.json", {"tty": "IN"})
    out = []
    for g in (d.get("relatedGroup") or {}).get("conceptGroup", []) or []:
        for c in g.get("conceptProperties", []) or []:
            out.append((c["rxcui"], c["name"]))
    return sorted(set(out))


def concept_name(rxcui: str) -> tuple[str | None, str | None]:
    """(name, tty) of any RxCUI, active or not, from its history status."""
    a = (_get(f"rxcui/{rxcui}/historystatus.json", {}).get("rxcuiStatusHistory") or {}).get("attributes") or {}
    return a.get("name") or None, a.get("tty") or None


def unii_codes(rxcui: str) -> list[str]:
    """UNII codes RxNorm records for a concept (allProperties, prop=codes)."""
    d = _get(f"rxcui/{rxcui}/allProperties.json", {"prop": "codes"})
    props = ((d.get("propConceptGroup") or {}).get("propConcept")) or []
    return sorted({p["propValue"] for p in props if p.get("propName") == "UNII_CODE"})


def related(rxcui: str, tty: str) -> list[tuple[str, str]]:
    """(rxcui, name) of concepts of the given TTY related to rxcui (e.g. tty="SCD")."""
    d = _get(f"rxcui/{rxcui}/related.json", {"tty": tty})
    out = []
    for g in (d.get("relatedGroup") or {}).get("conceptGroup", []) or []:
        for c in g.get("conceptProperties", []) or []:
            out.append((c["rxcui"], c["name"]))
    return sorted(set(out))
