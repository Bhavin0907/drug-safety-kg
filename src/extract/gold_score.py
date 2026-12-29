"""Phase 2, step 2.7: score context attributes (2.5) and relations (2.6) against the gold set.

The reference is the frozen first annotation (gold_export.py). For G006-G050 it is the accepted
LLM pre-annotation, so every figure here is agreement with accepted LLM output, not measured
correctness; G001-G005 are reported separately, and five sentences estimate nothing.

  python -m src.extract.gold_score --split calibration|test [--write]

Rule tuning looks at the calibration split only; reported scores come from the test split.
--write saves data/processed/eval/gold_score_<split>.json.

Relations are compared per sentence as (type, A, B):
  CAUSES, CONTRAINDICATED_IN, INHIBITS, INDUCES, METABOLIZED_BY: A = subject, B = object;
  INTERACTS_WITH: A = the label-drug end (or the earlier span), B = the other end;
  OUTCOME_OF: A = the partner drug, B = the reaction.
A subject that is the label drug (the [LABEL DRUG] marker, or a drug mention whose identifier is
a label ingredient) is LABEL; other ends are character spans, matched by overlap. Matching is one
to one, greedy, in text order. Identifiers are not compared, so normalisation errors do not count
against relations. Attributes are compared on matched relations: polarity and certainty for all,
ddi_type and significance for INTERACTS_WITH.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict

import pandas as pd

from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging

GOLD = PROCESSED / "annotation" / "gold_first_annotation.json"
EVAL = PROCESSED / "eval"
LABELISH = ("LABEL",)

log = get_logger("gold_score")


def wilson(k, n, z=1.96):
    if n == 0:
        return [None, None]
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [round(c - h, 3), round(c + h, 3)]


def overlap(a, b):
    return a is not None and b is not None and a[0] < b[1] and b[0] < a[1]


def end_match(a, b):
    if a == "LABEL" or b == "LABEL":
        return a == b
    return overlap(a, b)


def gold_relations(item):
    ms = {m["id"]: m for m in item["mentions"]}
    label = {f"rxcui:{x}" for x in item["ingredient_rxcuis"]}

    def end(m):
        if m["type"] == "LABEL_DRUG" or (m["type"] == "DRUG" and m.get("norm_id") in label):
            return "LABEL"
        return (m["start"], m["end"])

    out = []
    for r in item["relations"]:
        f, t = ms.get(r["from"]), ms.get(r["to"])
        if f is None or t is None:
            continue
        typ, a, b = r["type"], end(f), end(t)
        if typ == "OUTCOME_OF":  # gold: reaction -> partner
            a, b = end(t), end(f)
        elif typ == "INTERACTS_WITH":
            if b == "LABEL" or (a != "LABEL" and b != "LABEL" and b < a):
                a, b = b, a
        out.append({"type": typ, "A": a, "B": b, "attrs": r["attributes"], "text": f"{f['text']} -> {t['text']}"})
    return out


def pred_relations(ev: pd.DataFrame):
    out = []
    for r in ev.itertuples():
        b = (int(r.object_start), int(r.object_end))
        if r.subject_kind == "label_drug":
            a = "LABEL"
        else:
            a = (int(r.subject_start), int(r.subject_end)) if not pd.isna(r.subject_start) else None
        typ = r.rel_type
        if typ == "INTERACTS_WITH" and a != "LABEL" and a is not None and b < a:
            a, b = b, a
        out.append({"type": typ, "A": a, "B": b, "attrs": {"polarity": r.polarity, "certainty": r.certainty,
                                                           "ddi_type": r.ddi_type, "significance": r.significance},
                    "text": f"{r.subject_text or '[label drug]'} -> {r.object_text}", "rule": r.rule_id})
    return out


def match(gold, pred):
    used, pairs = set(), []
    for gi, g in enumerate(gold):
        for pi, p in enumerate(pred):
            if pi in used or p["type"] != g["type"]:
                continue
            if end_match(g["A"], p["A"]) and end_match(g["B"], p["B"]):
                used.add(pi)
                pairs.append((gi, pi))
                break
    return pairs


def prf(tp, n_pred, n_gold):
    p = tp / n_pred if n_pred else None
    r = tp / n_gold if n_gold else None
    f = 2 * p * r / (p + r) if p and r else (0.0 if (p == 0 or r == 0) else None)
    return {"tp": tp, "pred": n_pred, "gold": n_gold, "precision": None if p is None else round(p, 3),
            "precision_ci": wilson(tp, n_pred), "recall": None if r is None else round(r, 3),
            "recall_ci": wilson(tp, n_gold), "f1": None if f is None else round(f, 3)}


def score(items, ev_by_sent):
    tot = Counter()
    by_type = defaultdict(Counter)
    attr = defaultdict(Counter)
    confusion = defaultdict(Counter)
    errors = []
    for it in items:
        g = gold_relations(it)
        p = pred_relations(ev_by_sent.get(it["sent_id"], pd.DataFrame(columns=EV_COLS)))
        pairs = match(g, p)
        mg, mp = {a for a, _ in pairs}, {b for _, b in pairs}
        tot.update(tp=len(pairs), pred=len(p), gold=len(g))
        for x in g:
            by_type[x["type"]]["gold"] += 1
        for x in p:
            by_type[x["type"]]["pred"] += 1
        for gi, pi in pairs:
            by_type[g[gi]["type"]]["tp"] += 1
            keys = ["polarity", "certainty"] + (["ddi_type", "significance"] if g[gi]["type"] == "INTERACTS_WITH" else [])
            for k in keys:
                gv, pv = g[gi]["attrs"].get(k), p[pi]["attrs"].get(k)
                if gv is None:
                    continue
                attr[k]["n"] += 1
                attr[k]["agree"] += gv == pv
                confusion[k][f"{gv}->{pv}"] += 1
        for gi, x in enumerate(g):
            if gi not in mg:
                errors.append({"item": it["item_id"], "kind": "missed", "type": x["type"], "rel": x["text"]})
        for pi, x in enumerate(p):
            if pi not in mp:
                errors.append({"item": it["item_id"], "kind": "spurious", "type": x["type"], "rel": x["text"],
                               "rule": x["rule"]})
    return {"overall": prf(tot["tp"], tot["pred"], tot["gold"]),
            "by_type": {t: prf(c["tp"], c["pred"], c["gold"]) for t, c in sorted(by_type.items())},
            "attributes": {k: {"n": c["n"], "agree": c["agree"],
                               "rate": round(c["agree"] / c["n"], 3) if c["n"] else None,
                               "ci": wilson(c["agree"], c["n"]), "confusion": dict(confusion[k])}
                           for k, c in attr.items()},
            "gold_polarity": dict(Counter(r["attrs"].get("polarity") for it in items for r in gold_relations(it))),
            "errors": errors}


EV_COLS = ["rel_type", "subject_kind", "subject_start", "subject_end", "subject_text", "object_start", "object_end",
           "object_text", "polarity", "certainty", "ddi_type", "significance", "rule_id"]


def main() -> None:
    start_logging(log)
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", choices=["calibration", "test"], required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    gold = json.loads(GOLD.read_text(encoding="utf-8"))
    items = [i for i in gold["items"] if i["split"] == a.split]
    ev = pd.read_parquet(PROCESSED / "label_relation_evidence.parquet")
    ev = ev[ev.sent_id.isin({i["sent_id"] for i in items})]
    sents = pd.read_parquet(PROCESSED / "label_sentences.parquet", columns=["sent_id", "text"])
    stored = dict(zip(sents.sent_id, sents.text))
    for i in items:
        if stored.get(i["sent_id"]) != i["text"]:
            raise SystemExit(f"{i['item_id']}: gold text differs from the stored sentence")
    by_sent = {k: g for k, g in ev.groupby("sent_id")}
    res = {"reference": "first annotation; agreement with accepted LLM output, not measured correctness",
           "gold_sha256": gold["sha256"], "split": a.split, "n_sentences": len(items),
           "all": score(items, by_sent),
           "G001_G005": score([i for i in items if i["item_id"] <= "G005"], by_sent),
           "G006_G050": score([i for i in items if i["item_id"] > "G005"], by_sent)}
    o = res["all"]["overall"]
    log.info("%s (%d sentences): relations P %s %s, R %s %s, F1 %s (tp %d, pred %d, gold %d)", a.split, len(items),
             o["precision"], o["precision_ci"], o["recall"], o["recall_ci"], o["f1"], o["tp"], o["pred"], o["gold"])
    for t, v in res["all"]["by_type"].items():
        log.info("  %-20s P %s R %s F1 %s (tp %d pred %d gold %d)", t, v["precision"], v["recall"], v["f1"],
                 v["tp"], v["pred"], v["gold"])
    for k, v in res["all"]["attributes"].items():
        log.info("  attribute %-12s %s/%s = %s %s  %s", k, v["agree"], v["n"], v["rate"], v["ci"], v["confusion"])
    log.info("  gold polarity of relations: %s", res["all"]["gold_polarity"])
    for k in ("G001_G005", "G006_G050"):
        v = res[k]["overall"]
        log.info("  %s: tp %d pred %d gold %d", k, v["tp"], v["pred"], v["gold"])
    if a.split == "calibration":
        for e in res["all"]["errors"]:
            log.info("  %s %-8s %-18s %s %s", e["item"], e["kind"], e["type"], e["rel"], e.get("rule", ""))
    if a.write:
        EVAL.mkdir(parents=True, exist_ok=True)
        (EVAL / f"gold_score_{a.split}.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
