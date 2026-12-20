"""Shared paths and logging for Phase 1 ingestion scripts."""

from __future__ import annotations

import logging
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW = REPO_ROOT / "data" / "raw"
PROCESSED = REPO_ROOT / "data" / "processed"
LOGS = REPO_ROOT / "logs"


def get_logger(name: str) -> logging.Logger:
    """Log to stdout and to logs/<name>.log (overwritten on each run)."""
    LOGS.mkdir(exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    for h in (logging.StreamHandler(sys.stdout),
              logging.FileHandler(LOGS / f"{name}.log", mode="w", encoding="utf-8")):
        h.setFormatter(fmt)
        logger.addHandler(h)
    return logger


_WS = re.compile(r"\s+")


def norm_name(s: str) -> str:
    """Normalise a drug name for lookup: lowercase, trim, collapse whitespace."""
    return _WS.sub(" ", str(s).strip().lower())
