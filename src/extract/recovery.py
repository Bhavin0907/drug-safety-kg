"""Phase 2, step 2.3c: what the RxNorm names outside the Prescribable subset add (ablation).

The dictionary pass of step 2.3 is run twice over the same units with the same matcher and the same
false-positive rules: once with the full drug dictionary ("with") and once without the entries marked
outside_prescribable ("without", the dictionary as it would be from the Prescribable files and the
labels alone). Because outside entries only fill gaps (dictionaries.apply_precedence), removing them
leaves every other dictionary unchanged, so the difference between the two runs is exactly what these
names contribute. Nothing is read from earlier runs, so every figure can be regenerated.

Reported (all units, and clean sentences: outside highlights, tables and repeats):
  recovered     unsuppressed DRUG spans in "with" whose drug identifiers come only from outside entries
                (outside_prescribable), split into spans that no dictionary span covered in "without"
                (new coverage) and spans that replace or extend a "without" span ("grapefruit" ->
                "grapefruit juice")
  NER-only      scispaCy CHEMICAL spans that overlap no compatible dictionary span in "without" (so they
                were NER-only) and do overlap a recovered span in "with"
  lost          unsuppressed dictionary spans of "without" that no unsuppressed span of the same type
                covers in "with" (a longer outside name that is then suppressed hides a shorter one)
Check: the "with" run must reproduce the unsuppressed dictionary rows of label_mentions exactly.

Outputs (data/processed/): recovery_nonprescribable.csv (recovered strings with counts, new-coverage
and NER-only counts, and an example). Log: logs/recovery.log.
"""
from __future__ import annotations

import pandas as pd

from src.extract.dictionaries import load_all
from src.extract.mentions import COMPAT, Matcher, apply_rules, overlap
from src.ingest.common import PROCESSED, get_logger, start_logging

log = get_logger("recovery")
KEY = ["sent_id", "span_start", "span_end"]


def run(m: Matcher, u: pd.DataFrame, name: str) -> pd.DataFrame:
    rows = []
    for i, r in enumerate(u.itertuples(index=False), 1):
        for s, e, ents in m.find(r.text):
            for t in sorted({x["entity_type"] for x in ents}):
                same = [x for x in ents if x["entity_type"] == t]
                rows.append({"sent_id": r.sent_id, "span_start": s, "span_end": e, "text": r.text[s:e],
                             "entity_type": t,
                             "outside_prescribable": all(x["outside_prescribable"] for x in same)})
        if i % 20000 == 0 or i == len(u):
            log.info("  %s: %d / %d units; %d rows", name, i, len(u), len(rows))
    M = pd.DataFrame(rows)
    return apply_rules(M, u.set_index("sent_id").text)


def covered(a: pd.DataFrame, b: pd.DataFrame, same_type: bool = False) -> pd.Series:
    """For each row of a: does some row of b in the same unit overlap it (and share its type)?"""
    j = a.reset_index().merge(b[KEY + ["entity_type"]], on="sent_id", suffixes=("", "_b"))
    ok = (j.span_start_b < j.span_end) & (j.span_end_b > j.span_start)
    if same_type:
        ok &= j.entity_type_b == j.entity_type
    return a.index.isin(j[ok]["index"])


def main() -> None:
    start_logging(log)
    full = load_all()
    base = dict(full, drugs=full["drugs"][~full["drugs"].outside_prescribable].reset_index(drop=True))
    log.info("drug entries: with %d, without %d (outside the Prescribable subset: %d)", len(full["drugs"]),
             len(base["drugs"]), int(full["drugs"].outside_prescribable.sum()))

    u = pd.read_parquet(PROCESSED / "label_sentences.parquet")
    u = u[u.kind.isin(["sentence", "heading"])].reset_index(drop=True)
    clean_ids = set(u[~u.is_highlights & ~u.in_table & ~u.table_like & u.dup_of.isna()
                      & (u.kind == "sentence")].sent_id)
    W = run(Matcher(full), u, "with")
    B = run(Matcher(base), u, "without")
    Wk, Bk = W[~W.suppressed], B[~B.suppressed]

    # check against step 2.3 output
    L = pd.read_parquet(PROCESSED / "label_mentions.parquet",
                        columns=KEY + ["entity_type", "detected_by", "suppressed"])
    L = L[(L.detected_by != "ner") & ~L.suppressed]
    same = (len(L) == len(Wk)) and L[KEY + ["entity_type"]].sort_values(KEY + ["entity_type"]).reset_index(
        drop=True).equals(Wk[KEY + ["entity_type"]].sort_values(KEY + ["entity_type"]).reset_index(drop=True))
    log.info("check: 'with' run reproduces label_mentions dictionary rows (%d): %s", len(L), same)
    if not same:
        raise SystemExit("the 'with' run does not match label_mentions; rerun step 2.3 first")

    R = Wk[(Wk.entity_type == "DRUG") & Wk.outside_prescribable].copy()
    R["new"] = ~covered(R, B[~B.suppressed])
    ner = pd.read_parquet(PROCESSED / "ner_spans.parquet", columns=KEY + ["ner_label"])
    ner = ner[ner.ner_label == "CHEMICAL"].assign(entity_type="DRUG")
    comp = Bk[Bk.entity_type.isin(COMPAT["CHEMICAL"])].assign(entity_type="DRUG")
    ner_only_before = ner[~covered(ner, comp)]
    R["was_ner_only"] = covered(R, ner_only_before)
    lost = Bk[~covered(Bk, Wk, same_type=True)]

    for scope, part, lp in [("all units", R, lost), ("clean sentences", R[R.sent_id.isin(clean_ids)],
                                                      lost[lost.sent_id.isin(clean_ids)])]:
        log.info("%s: recovered DRUG spans %d (%d strings); new coverage %d, of which NER-only before %d; "
                 "replacing or extending a span of 'without' %d; lost spans %d %s", scope, len(part),
                 part.text.str.lower().nunique(), int(part.new.sum()), int((part.new & part.was_ner_only).sum()),
                 int((~part.new).sum()), len(lp), lp.entity_type.value_counts().to_dict())
    log.info("most frequent lost strings: %s", lost.text.str.lower().value_counts().head(10).to_dict())
    log.info("NER-only CHEMICAL spans: without %d, of which covered by a recovered span %d",
             len(ner_only_before), int(covered(ner_only_before.assign(entity_type="DRUG"), R).sum()))

    out = (R.assign(string=R.text.str.lower()).groupby("string")
           .agg(mentions=("text", "size"), new_coverage=("new", "sum"), was_ner_only=("was_ner_only", "sum"),
                example=("text", "first"))
           .sort_values(["mentions", "string"], ascending=[False, True]).reset_index())
    out.to_csv(PROCESSED / "recovery_nonprescribable.csv", index=False, encoding="utf-8")
    log.info("most frequent recovered strings: %s", dict(zip(out.string.head(15), out.mentions.head(15))))
    log.info("wrote recovery_nonprescribable.csv (%d strings)", len(out))


if __name__ == "__main__":
    main()
