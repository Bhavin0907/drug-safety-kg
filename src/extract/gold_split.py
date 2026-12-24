"""Phase 2, gold set: calibration / test split of the stratified group, drawn before any annotation.

Why. Several Phase 2 choices are set on annotated data: the acceptance cut-offs of the fuzzy and
SapBERT normalisation candidates (step 2.4b) and any tuning of the negation and certainty rules
(step 2.5). Scores measured on the same sentences used to make those choices would be optimistic, so
the stratified group is split once into a calibration half (choices are made here) and a test half
(scored once, at the end). The split is drawn before anyone has seen an annotation and is tracked in
git, so it cannot be redrawn after looking at results.

Input: data/gold/gold_manifest.csv (tracked; the frozen sample from gold_sample.py). The sample itself
and the Label Studio tasks are not touched, and the split never appears in the tasks, so annotators
cannot tell which half a sentence is in.

Rule (seed SEED, stream [SEED, 4], separate from the four sampling streams of gold_sample.py):
  stratified (150)  Within each of the six section groups (25 sentences), the shared sentences and the
                    other sentences are each put in random order, shared first; the sentences are then
                    assigned alternately to calibration and test. Three groups, chosen at random,
                    start with calibration (13 calibration, 12 test) and three with test (12, 13), so
                    each half has 75 sentences, balanced by section group and, within one sentence per
                    group, by shared (double-annotated) status.
  negation_supplement (60, and any later top-up)  split = "negation_test": never used for calibration.
                    The supplement is only for negation and certainty scores; they are reported on the
                    stratified test half alone and on the test half plus the supplement.

Output (tracked): data/gold/gold_split.csv (item_id, sent_id, sample_group, section_group, shared,
split) and data/gold/gold_split.json (rule, seed, counts). Log: logs/gold_split.log.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from src.ingest.common import REPO_ROOT, get_logger, start_logging

log = get_logger("gold_split")
SEED = 42
STREAM = [SEED, 4]
TRACKED = REPO_ROOT / "data" / "gold"


def main() -> None:
    start_logging(log)
    m = pd.read_csv(TRACKED / "gold_manifest.csv", dtype={"item_id": str, "sent_id": str})
    log.info("manifest: %d items %s", len(m), m.sample_group.value_counts().to_dict())
    rng = np.random.default_rng(STREAM)
    groups = sorted(m[m.sample_group == "stratified"].section_group.unique())
    cal_first = set(rng.choice(groups, size=len(groups) // 2, replace=False).tolist())
    rows = []
    for g in groups:
        part = m[(m.sample_group == "stratified") & (m.section_group == g)].sort_values("item_id")
        order = []
        for flag in (True, False):  # shared first, then the rest, each in random order
            ids = part[part.shared == flag].item_id.tolist()
            order += [ids[i] for i in rng.permutation(len(ids))]
        first, second = ("calibration", "test") if g in cal_first else ("test", "calibration")
        rows += [(iid, first if k % 2 == 0 else second) for k, iid in enumerate(order)]
    split = dict(rows)
    m["split"] = m.item_id.map(split).fillna("negation_test")
    assert (m[m.sample_group != "stratified"].split == "negation_test").all()
    out = m[["item_id", "sent_id", "sample_group", "section_group", "shared", "split"]].sort_values("item_id")
    out.to_csv(TRACKED / "gold_split.csv", index=False, encoding="utf-8")

    s = m[m.sample_group == "stratified"]
    counts = {
        "by_split": m.split.value_counts().to_dict(),
        "stratified_by_section_group": {g: s[s.section_group == g].split.value_counts().to_dict() for g in groups},
        "shared_by_split": s[s.shared].split.value_counts().to_dict(),
        "groups_starting_with_calibration": sorted(cal_first),
    }
    (TRACKED / "gold_split.json").write_text(json.dumps({
        "rule": "stratified: per section group, shared then other sentences each in random order, assigned "
                "alternately; three random groups start with calibration. negation_supplement and any "
                "top-up: negation_test (never used for calibration).",
        "seed_stream": STREAM, "drawn_before_annotation": True, "counts": counts}, indent=2), encoding="utf-8")
    log.info("split: %s", counts["by_split"])
    log.info("stratified by section group: %s", counts["stratified_by_section_group"])
    log.info("shared (double-annotated) sentences by split: %s", counts["shared_by_split"])
    log.info("groups starting with calibration: %s", counts["groups_starting_with_calibration"])
    log.info("negation-word sentences by split (stratified): %s",
             s[s.neg_words.notna() & (s.neg_words.astype(str) != "")].split.value_counts().to_dict())
    log.info("wrote %s and %s", TRACKED / "gold_split.csv", TRACKED / "gold_split.json")


if __name__ == "__main__":
    main()
