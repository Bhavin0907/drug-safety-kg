"""Shared paths and configuration for Phase 5 retrieval."""
from __future__ import annotations

import yaml

from src.ingest.common import PROCESSED, REPO_ROOT

RETRIEVAL = PROCESSED / "retrieval"     # passage table, indexes (gitignored)
CONFIG = REPO_ROOT / "config" / "retrieval.yaml"
PASSAGES = RETRIEVAL / "passages.parquet"
LINKS = RETRIEVAL / "passage_links.parquet"


def load_config() -> dict:
    with open(CONFIG, encoding="utf-8") as f:
        return yaml.safe_load(f)
