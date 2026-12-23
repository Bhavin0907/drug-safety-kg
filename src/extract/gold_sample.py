"""Phase 2, step 2.2a: draw the gold annotation sample and write Label Studio tasks.

Input: data/processed/label_sentences.parquet (step 2.1) and fda_labels.parquet (brand names).

Eligible sentences (the population the sample represents): kind == "sentence", not part of a
highlights block, not inside a located table or table-like, not a repeated copy of other text
(dup_of empty), and 4 to 100 tokens long. Highlights and repeats are excluded because the same
statements appear again in the full text, so annotating them would mean annotating the same fact
twice; the length limits drop heading fragments and flattened tables.

Two groups are drawn with fixed seeds (docs/annotation/guidelines.md, section 9):
- stratified: 25 sentences at random from each of the six section groups (150). All extraction
  scores are computed on this group.
- negation_supplement: 30 drug-interaction and 30 adverse-reaction sentences containing a word from
  NEGATION_WORDS, not already in the stratified group (60). Used for negation and certainty scores
  only. Boilerplate is removed from the pool first (BOILERPLATE rule below). The whole qualifying
  pool is ranked by one random draw and saved, so that a top-up of 20 (10 + 10) is the next ranks.
- shared: 50 stratified sentences chosen at random for the second annotator.

Boilerplate rule (supplement pool only, pinned 2026-12-23): a sentence's opening is its first
BOILER_WORDS (12) words after lower-casing and removing every character other than a-z and spaces.
An opening shared by BOILER_MIN_LABELS (10) or more distinct labels (spl_id), counted over all
eligible sentences of all six section groups, marks the sentence as boilerplate (e.g. "Because these
reactions are reported voluntarily from a population of uncertain size ..."). Such sentences carry
no relation, so they are dropped from the negation pool; the stratified group keeps them, so
boilerplate is still represented in proportion there.

Each stage has its own seeded random stream (stratified, supplement, shared, order), so changing one
stage leaves the draws of the others unchanged.

The word list was fixed before any negation rules were written; it is saved next to the sample.
Annotation order: the 50 shared sentences first (shuffled), then the other 160 shuffled together,
so the annotator cannot tell the groups apart. Group membership is kept only in the manifest, never
in the Label Studio tasks.

Each task's annotated text is "[LABEL DRUG] " followed by the sentence; a prediction pre-marks the
"[LABEL DRUG]" span. Gold offsets map back as  sentence offset = Label Studio offset - PREFIX_LEN,
section offset = sentence offset + char_start.

Outputs (data/processed/annotation/, gitignored): gold_manifest.parquet, negation_pool.parquet,
ls_tasks_all.json (210 tasks), ls_tasks_shared.json (50 tasks).
Tracked in git (data/gold/): gold_manifest.csv (which sentences the annotations cover),
negation_words.json, negation_boilerplate_excluded.csv (pool sentences dropped as boilerplate).
Log: logs/gold_sample.log.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd

from src.ingest.common import PROCESSED, get_logger, start_logging

log = get_logger("gold_sample")
SEED = 42
OUT = PROCESSED / "annotation"
TRACKED = PROCESSED.parent / "gold"

GROUPS = ["boxed_warning", "contraindications", "warnings", "drug_interactions",
          "adverse_reactions", "mechanism_of_action"]
PER_GROUP = 25
SUPPLEMENT = {"drug_interactions": 30, "adverse_reactions": 30}
N_SHARED = 50
MIN_TOKENS, MAX_TOKENS = 4, 100
CONTEXT_CHARS = 500
BOILER_WORDS, BOILER_MIN_LABELS = 12, 10
# independent seeded streams per stage
STREAMS = {"stratified": SEED, "supplement": [SEED, 1], "shared": [SEED, 2], "order": [SEED, 3]}

# Frozen on 2026-12-23 (guidelines section 9), before any pipeline negation rule existed.
NEGATION_WORDS = ["no", "not", "without", "neither", "nor", "absence", "unchanged", "did not",
                  "similar to placebo"]
NEG_RE = re.compile(r"\b(?:" + "|".join(re.escape(w).replace(r"\ ", r"\s+") for w in NEGATION_WORDS)
                    + r")\b", re.I)

PREFIX = "[LABEL DRUG] "
PREFIX_LEN = len(PREFIX)
SECTION_TITLES = {
    "boxed_warning": "Boxed Warning", "contraindications": "Contraindications",
    "warnings_and_cautions": "Warnings and Precautions", "warnings": "Warnings",
    "precautions": "Precautions", "drug_interactions": "Drug Interactions",
    "adverse_reactions": "Adverse Reactions", "mechanism_of_action": "Mechanism of Action",
}


def neg_hits(text: str) -> list[str]:
    return sorted({m.group(0).lower() for m in NEG_RE.finditer(text)})


def opening(text: str) -> str:
    return " ".join(re.sub(r"[^a-z ]", "", text.lower()).split()[:BOILER_WORDS])


def clip(text: str, keep_end: bool) -> str:
    if not isinstance(text, str) or len(text) <= CONTEXT_CHARS:
        return text if isinstance(text, str) else ""
    return "… " + text[-CONTEXT_CHARS:] if keep_end else text[:CONTEXT_CHARS] + " …"


def header(r) -> str:
    names = " + ".join(r.ingredient_names)
    brand = f" ({r.brand_name})" if isinstance(r.brand_name, str) and r.brand_name else ""
    sub = ""
    if isinstance(r.subsection_title, str) and r.subsection_title:
        num = f"{r.subsection_num} " if isinstance(r.subsection_num, str) else ""
        sub = f" › {num}{r.subsection_title}"
    return f"{names}{brand} · {SECTION_TITLES[r.section]}{sub}"


def task(r) -> dict:
    return {
        "data": {"item_id": r.item_id, "header": header(r), "before": r.before,
                 "text": PREFIX + r.text, "after": r.after},
        "predictions": [{
            "model_version": "label_drug_marker",
            "result": [{"id": "label_drug", "from_name": "mention", "to_name": "text",
                        "type": "labels",
                        "value": {"start": 0, "end": PREFIX_LEN - 1, "text": PREFIX.strip(),
                                  "labels": ["LABEL_DRUG"]}}],
        }],
    }


def main() -> None:
    start_logging(log)
    OUT.mkdir(parents=True, exist_ok=True)
    units = pd.read_parquet(PROCESSED / "label_sentences.parquet")
    labels = pd.read_parquet(PROCESSED / "fda_labels.parquet", columns=["spl_id", "brand_name"])
    brand = labels.drop_duplicates("spl_id").set_index("spl_id").brand_name

    # context: the unit before and after, within the same section of the same label
    units = units.sort_values(["spl_id", "section", "unit_idx"]).reset_index(drop=True)
    same = ["spl_id", "section"]
    units["before"] = units.groupby(same).text.shift(1)
    units["after"] = units.groupby(same).text.shift(-1)

    sent = units[units.kind == "sentence"]
    clean = sent[~sent.is_highlights & ~sent.in_table & ~sent.table_like & sent.dup_of.isna()]
    elig = clean[clean.n_tokens.between(MIN_TOKENS, MAX_TOKENS)].sort_values("sent_id")
    log.info("sentences %d; outside highlights, tables and repeats %d; eligible (%d-%d tokens) %d",
             len(sent), len(clean), MIN_TOKENS, MAX_TOKENS, len(elig))
    log.info("eligible by group: %s", elig.section_group.value_counts().to_dict())
    log.info("eligible labels by group: %s",
             elig.groupby("section_group").spl_id.nunique().to_dict())

    elig = elig.assign(opening=elig.text.map(opening))
    n_labels = elig.groupby("opening").spl_id.nunique()
    elig = elig.assign(opening_labels=elig.opening.map(n_labels))
    elig = elig.assign(boilerplate=elig.opening_labels >= BOILER_MIN_LABELS)
    log.info("boilerplate rule: first %d words shared by >= %d labels; eligible sentences flagged %d "
             "(%d distinct openings); by group %s", BOILER_WORDS, BOILER_MIN_LABELS,
             elig.boilerplate.sum(), elig[elig.boilerplate].opening.nunique(),
             elig[elig.boilerplate].section_group.value_counts().to_dict())

    rng = np.random.default_rng(STREAMS["stratified"])
    parts = []
    for g in GROUPS:
        pick = elig[elig.section_group == g].sample(n=PER_GROUP, random_state=rng)
        parts.append(pick.assign(sample_group="stratified", draw_rank=range(1, PER_GROUP + 1)))
    strat = pd.concat(parts)

    elig = elig.assign(neg_words=elig.text.map(neg_hits))
    rng = np.random.default_rng(STREAMS["supplement"])
    pool_parts, excluded = [], []
    for g, n in SUPPLEMENT.items():
        cand = elig[(elig.section_group == g) & elig.neg_words.map(bool)
                    & ~elig.sent_id.isin(strat.sent_id)]
        excluded.append(cand[cand.boilerplate])
        pool = cand[~cand.boilerplate]
        log.info("negation candidates %s: %d; boilerplate excluded %d", g, len(cand),
                 cand.boilerplate.sum())
        ranked = pool.sample(frac=1.0, random_state=rng)
        pool_parts.append(ranked.assign(draw_rank=range(1, len(ranked) + 1)))
        log.info("negation pool %s: %d sentences (%d labels); drawing %d",
                 g, len(pool), pool.spl_id.nunique(), n)
    pool = pd.concat(pool_parts)
    supp = pool[pool.apply(lambda r: r.draw_rank <= SUPPLEMENT[r.section_group], axis=1)]
    supp = supp.assign(sample_group="negation_supplement")

    rng = np.random.default_rng(STREAMS["shared"])
    shared_ids = set(strat.sample(n=N_SHARED, random_state=rng).sent_id)
    gold = pd.concat([strat, supp.drop(columns=["neg_words"])], ignore_index=True)
    gold["neg_words"] = gold.text.map(neg_hits)
    gold["shared"] = gold.sent_id.isin(shared_ids)

    rng = np.random.default_rng(STREAMS["order"])
    first = gold[gold.shared].sample(frac=1.0, random_state=rng)
    rest = gold[~gold.shared].sample(frac=1.0, random_state=rng)
    gold = pd.concat([first, rest], ignore_index=True)
    gold["annotation_order"] = range(1, len(gold) + 1)
    gold["item_id"] = [f"G{i:03d}" for i in gold.annotation_order]
    gold["brand_name"] = gold.spl_id.map(brand)
    gold["before"] = gold.before.map(lambda t: clip(t, keep_end=True))
    gold["after"] = gold.after.map(lambda t: clip(t, keep_end=False))
    gold["prefix_len"] = PREFIX_LEN

    assert gold.sent_id.is_unique and len(gold) == len(GROUPS) * PER_GROUP + sum(SUPPLEMENT.values())

    keep = ["item_id", "annotation_order", "sample_group", "shared", "draw_rank", "sent_id",
            "spl_id", "set_id", "version", "effective_time", "is_plr", "is_combination",
            "ingredient_rxcuis", "ingredient_names", "brand_name", "section", "section_group",
            "subsection_num", "subsection_title", "char_start", "char_end", "prefix_len", "text",
            "before", "after", "n_tokens", "neg_words", "opening_labels", "boilerplate", "xref_starts", "xref_ends",
            "source", "source_date", "source_ref"]
    gold = gold[keep]
    gold.to_parquet(OUT / "gold_manifest.parquet", index=False)
    flat = gold.copy()
    for c in ["ingredient_rxcuis", "ingredient_names", "neg_words", "xref_starts", "xref_ends"]:
        flat[c] = flat[c].map(lambda v: "; ".join(map(str, v)))
    TRACKED.mkdir(parents=True, exist_ok=True)
    flat.to_csv(TRACKED / "gold_manifest.csv", index=False, encoding="utf-8")
    exc = pd.concat(excluded)
    exc.assign(neg_words=exc.neg_words.map("; ".join))[
        ["section_group", "sent_id", "spl_id", "set_id", "opening", "opening_labels", "neg_words",
         "text"]].sort_values(["section_group", "opening", "sent_id"]).to_csv(
        TRACKED / "negation_boilerplate_excluded.csv", index=False, encoding="utf-8")
    pool.assign(neg_words=pool.neg_words.map("; ".join))[
        ["section_group", "draw_rank", "sent_id", "spl_id", "text", "neg_words"]
    ].to_parquet(OUT / "negation_pool.parquet", index=False)
    (TRACKED / "negation_words.json").write_text(json.dumps(
        {"frozen": "2026-12-23", "match": "case-insensitive, whole words", "words": NEGATION_WORDS,
         "boilerplate_rule": {"opening_words": BOILER_WORDS, "min_distinct_labels": BOILER_MIN_LABELS,
                              "normalisation": "lower-case; keep a-z and spaces only",
                              "counted_over": "eligible sentences, all six section groups",
                              "applies_to": "negation_supplement pool only"},
         "seeds": {k: v for k, v in STREAMS.items()}}, indent=2), encoding="utf-8")

    tasks = [task(r) for r in gold.itertuples()]
    (OUT / "ls_tasks_all.json").write_text(json.dumps(tasks, ensure_ascii=False, indent=1),
                                           encoding="utf-8")
    shared = [t for t, s in zip(tasks, gold.shared) if s]
    (OUT / "ls_tasks_shared.json").write_text(json.dumps(shared, ensure_ascii=False, indent=1),
                                              encoding="utf-8")

    log.info("gold sample: %d sentences from %d labels; by group %s",
             len(gold), gold.spl_id.nunique(), gold.sample_group.value_counts().to_dict())
    log.info("stratified by section group: %s",
             gold[gold.sample_group == "stratified"].section_group.value_counts().to_dict())
    log.info("stratified by section: %s",
             gold[gold.sample_group == "stratified"].section.value_counts().to_dict())
    log.info("shared (second annotator): %d, by group %s", gold.shared.sum(),
             gold[gold.shared].section_group.value_counts().to_dict())
    st = gold[gold.sample_group == "stratified"]
    log.info("stratified sentences containing a negation word: %d / %d", st.neg_words.map(bool).sum(),
             len(st))
    log.info("PLR-format labels: stratified %d / %d, supplement %d / %d",
             st.is_plr.sum(), len(st), gold[gold.sample_group != "stratified"].is_plr.sum(),
             (gold.sample_group != "stratified").sum())
    log.info("tokens: median %d, max %d", gold.n_tokens.median(), gold.n_tokens.max())
    log.info("wrote %d tasks (all) and %d (shared) to %s", len(tasks), len(shared), OUT)


if __name__ == "__main__":
    main()
