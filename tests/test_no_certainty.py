"""No edge confidence and no claim score may equal 1.0 (decision 2026-12-31; Novelty 2).

A source weight of 1.0 asserts that the source is perfectly reliable. With it, one definite FDA-label
sentence produced c(e) = 1.0, and noisy-OR leaves certainty unchanged by any further evidence, so tens of
thousands of claims tied at 1.0 (confidence provisional-2026-12-29.5). A claim at exactly 1.0 says no
further evidence could alter it, which no drug safety assertion warrants. confidence.py and scoring.py
stop when they would produce such a value; these tests check the configuration and every stored output:

  * config: every w_source is below 1, and so is every w_source range of the sensitivity analysis, so with evidence strength, recency and factors at most 1 no edge
    confidence can reach 1 (and noisy-OR over values below 1 stays below 1 in exact arithmetic);
  * graph: no stored edge confidence is 1.0;
  * claim tables: no claim score is 1.0, in either graph configuration (full, pre_label);
  * sensitivity: no admissible setting of the sensitivity analysis gives an edge or a claim at 1.0.

The graph and data tests need Neo4j and the built outputs; set SKIP_NEO4J_TESTS=1 to skip them (the
config tests always run). A missing output fails the test: run confidence.py, scoring.py and
sensitivity.py (both configurations) first.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
KG = ROOT / "data" / "processed" / "kg"
CONFIGS = {"full": "", "pre_label": "_pre_label"}


def _skip_data():
    if os.environ.get("SKIP_NEO4J_TESTS") == "1":
        pytest.skip("SKIP_NEO4J_TESTS=1")


def _output(name: str) -> Path:
    p = KG / name
    if not p.exists():
        pytest.fail(f"{p} missing: build it before running this test")
    return p


def test_every_source_weight_is_below_one():
    cfg = yaml.safe_load((ROOT / "config" / "confidence.yaml").read_text(encoding="utf-8"))
    certain = {s: w for s, w in cfg["w_source"].items() if not float(w) < 1}
    assert not certain, f"source weights of 1 assert a perfectly reliable source: {certain}"

    def values(x):
        if isinstance(x, dict):
            for v in x.values():
                yield from values(v)
        elif isinstance(x, (int, float)) and not isinstance(x, bool):
            yield float(x)

    # the other factors of c(e) are at most 1, so the weight alone keeps every edge below 1
    strengths = {k: v for k, v in cfg["evidence_strength"].items() if k != "FAERS"}   # FAERS: a formula below 1
    assert max(values(strengths)) <= 1
    assert cfg["recency"]["floor"] <= 1
    assert 0 < float(cfg["inference_penalty"]["factor"]) <= 1   # a path factor, never above 1
    assert max(values(cfg.get("flag_penalties", {}))) <= 1
    assert max(cfg["absence_evidence"][r]["factor"] for r in ("faers_no_disproportionality", "faers_exact_zero")) <= 1


def test_every_sensitivity_weight_range_is_below_one():
    # by design, not by recency: a sampled weight of 1 would assert a perfectly reliable source even where
    # that source's recency happens to keep its edges below 1
    scfg = yaml.safe_load((ROOT / "config" / "sensitivity.yaml").read_text(encoding="utf-8"))
    ranges = {p: r for p, r in scfg["parameters"].items() if p.startswith("w_source.")}
    assert ranges
    certain = {p: r for p, r in ranges.items() if not max(r) < 1}
    assert not certain, f"source weight ranges reaching 1: {certain}"


def test_no_stored_edge_confidence_is_one():
    _skip_data()
    from src.kg.common import driver
    with driver() as d, d.session() as s:
        r = s.run("MATCH ()-[e]->() WHERE e.confidence IS NOT NULL "
                  "RETURN max(e.confidence) AS m, count(CASE WHEN e.confidence >= 1 THEN 1 END) AS n").single()
    assert r["n"] == 0, f"{r['n']} edges with confidence 1.0"
    assert r["m"] < 1


@pytest.mark.parametrize("config", list(CONFIGS))
def test_no_claim_score_is_one(config):
    _skip_data()
    df = pd.read_parquet(_output(f"claim_scores{CONFIGS[config]}.parquet"), columns=["family", "score"])
    at_one = df[df.score >= 1].family.value_counts().to_dict()
    assert not at_one, f"{config}: claims scoring 1.0 by family {at_one}"


@pytest.mark.parametrize("config", list(CONFIGS))
def test_no_sensitivity_setting_reaches_one(config):
    _skip_data()
    rep = json.loads(_output(f"sensitivity{CONFIGS[config]}.json").read_text(encoding="utf-8"))
    assert "certainty" in rep, f"{config}: sensitivity output predates the certainty check: re-run sensitivity.py"
    c = rep["certainty"]
    assert c["settings_with_an_edge_at_1"] == 0 and c["max_edge_confidence"] < 1, c
    for k, v in c.items():
        if k.endswith(":settings_with_a_claim_at_1"):
            assert v == 0, (k, v)
        if k.endswith(":max_score"):
            assert v < 1, (k, v)
