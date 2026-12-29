"""Phase 2 step 2.8: why gold relations are missed (relation recall versus mention recall).

For every gold relation that step 2.7 scored as missed (data/processed/eval/gold_score_<split>.json), each
end that is not the label drug is looked up among the mentions of its sentence, by character overlap:
  available       a step 2.5 mention (label_context: deterministic identifiers) overlaps it, so the
                  relation rules could have used it
  ner_only        only a scispaCy-only mention overlaps it; these have no accepted identifier until the
                  fuzzy and SapBERT cut-offs of step 2.4b, so steps 2.5-2.6 do not see them
  suppressed      only mentions removed by a step 2.3 false-positive rule overlap it
  undetected      no mention overlaps it
The miss is attributed to its weakest end (undetected > suppressed > ner_only > available). A miss with
both ends available is a relation-rule miss; TREATS is a gold type that step 2.6 does not extract.

Reference: the frozen first annotation, i.e. agreement with accepted LLM output (phase-2.md).
Output: data/processed/eval/gold_miss_causes_<split>.json; log: logs/gold_miss_causes.log.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter

import pandas as pd

from src.extract.gold_score import gold_relations
from src.ingest.common import PROCESSED, get_logger, start_logging

log = get_logger("gold_miss_causes")
EVAL = PROCESSED / "eval"
GOLD = PROCESSED / "annotation" / "gold_first_annotation.json"
ORDER = ["undetected", "suppressed", "ner_only", "available"]


def spans(df: pd.DataFrame) -> dict[str, list[tuple[int, int]]]:
    return {s: list(zip(g.span_start.astype(int), g.span_end.astype(int))) for s, g in df.groupby("sent_id")}


def hit(sp: list[tuple[int, int]], a: tuple[int, int]) -> bool:
    return any(s < a[1] and a[0] < e for s, e in sp)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--split", choices=["calibration", "test"], required=True)
    args = ap.parse_args()
    start_logging(log)
    gold = json.loads(GOLD.read_text(encoding="utf-8"))
    items = [it for it in (gold["items"] if isinstance(gold, dict) else gold) if it["split"] == args.split]
    sents = {it["sent_id"] for it in items}
    ctx = pd.read_parquet(PROCESSED / "label_context.parquet", columns=["sent_id", "span_start", "span_end"])
    men = pd.read_parquet(PROCESSED / "label_mentions.parquet",
                          columns=["sent_id", "span_start", "span_end", "detected_by", "suppressed"])
    ctx, men = ctx[ctx.sent_id.isin(sents)], men[men.sent_id.isin(sents)]
    avail = spans(ctx)
    ner = spans(men[(men.detected_by == "ner") & ~men.suppressed])
    supp = spans(men[men.suppressed])
    score = json.loads((EVAL / f"gold_score_{args.split}.json").read_text(encoding="utf-8"))
    missed = Counter((e["item"], e["type"], e["rel"]) for e in score["all"]["errors"] if e["kind"] == "missed")

    def state(sent, end):
        if end == "LABEL":
            return "available"
        if hit(avail.get(sent, []), end):
            return "available"
        if hit(ner.get(sent, []), end):
            return "ner_only"
        if hit(supp.get(sent, []), end):
            return "suppressed"
        return "undetected"

    rows = []
    for it in items:
        left = Counter({k: v for k, v in missed.items() if k[0] == it["item_id"]})
        for g in gold_relations(it):
            k = (it["item_id"], g["type"], g["text"])
            if left[k] <= 0:
                continue
            left[k] -= 1
            ends = [state(it["sent_id"], g["A"]), state(it["sent_id"], g["B"])]
            worst = min(ends, key=ORDER.index)
            cause = ("type_not_extracted" if g["type"] == "TREATS"
                     else "relation_rule" if worst == "available" else f"mention_{worst}")
            rows.append({"item": it["item_id"], "type": g["type"], "rel": g["text"], "ends": ends, "cause": cause})
    n_missed = sum(missed.values())
    if len(rows) != n_missed:
        raise SystemExit(f"matched {len(rows)} of {n_missed} missed relations")
    causes = Counter(r["cause"] for r in rows)
    out = {"split": args.split, "reference": "first annotation (agreement with accepted LLM output)",
           "gold_sha256": score.get("gold_sha256"), "n_gold": score["all"]["overall"]["gold"],
           "n_missed": n_missed, "causes": dict(sorted(causes.items())), "misses": rows}
    (EVAL / f"gold_miss_causes_{args.split}.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    log.info("%s: %d gold relations, %d missed; causes %s", args.split, out["n_gold"], n_missed, dict(causes))
    for r in rows:
        log.info("  %-5s %-18s %-24s %s %s", r["item"], r["type"], r["cause"], r["ends"], r["rel"])


if __name__ == "__main__":
    main()
