"""Phase 2, step 2.7: the two DDIExtraction 2013 subtasks that resemble ours (plan §2).

Unlike the gold set, DDIExtraction 2013 is an independent human-annotated reference, so these are
measured scores. It covers drugs and interactions only (no reactions, conditions or identifiers).

  python -m src.extract.ddi2013_score
  (needs data/processed/ddi2013_ner_spans.parquet: .venv-ner\\Scripts\\python -m src.extract.ner_spans --ddi)

Subtask 1, drug mention detection, NER test set (split test_ner). Systems: the step 2.3 dictionary
matcher with its false-positive rules (DRUG and DRUG_CLASS spans), scispaCy CHEMICAL spans, and the
two combined (dictionary spans plus scispaCy spans overlapping none of them), as in the label
pipeline. Gold types drug and brand count as drug mentions, group is our DRUG_CLASS, and drug_n is
scored for detection only (plan §2). Gold offsets are converted from end-inclusive to
end-exclusive. Spans are matched one to one, exactly and by overlap,
regardless of type; recall is also given per gold type, and group recall by DRUG_CLASS spans alone.

Subtask 2, interaction detection and typing with the gold entities given (split test). The step
2.6 interaction rule, applied to each annotated pair:
  positive  both entities in the same clause (step 2.5 terminators), the sentence has interaction
            wording (a ddi_type cue or an interaction cue, config/relations.yaml), and neither
            entity is in the scope of a step 2.5 negation trigger;
  type      the step 2.6 sentence cues, advise > effect > mechanism > int.
Pairs of the same drug name are negative. Detection ignores type; classification needs the type
too (micro-averaged over the four types, as in the shared task). DrugBank and MedLine are reported
separately. Negation is scored indirectly (plan §4): the false positives on negative pairs with
and without the negation condition.

Writes data/processed/eval/ddi2013_score.json.
"""
from __future__ import annotations

import json
import re

import pandas as pd
import yaml

from src.extract.context import CONFIG as CONTEXT_CONFIG
from src.extract.context import Rules, clause_of, clauses, find, nearest
from src.extract.dictionaries import load_all
from src.extract.mentions import Matcher, apply_rules
from src.extract.relations import CONFIG as REL_CONFIG
from src.extract.relations import RelRules
from src.ingest.common import PROCESSED, get_logger, start_logging

EVAL = PROCESSED / "eval"
DDI_TYPES = ["advise", "effect", "mechanism", "int"]

log = get_logger("ddi2013_score")


def prf(tp, pred, gold):
    p = tp / pred if pred else 0.0
    r = tp / gold if gold else 0.0
    return {"tp": tp, "pred": pred, "gold": gold, "precision": round(p, 3), "recall": round(r, 3),
            "f1": round(2 * p * r / (p + r), 3) if p + r else 0.0}


def match(gold, pred, exact):
    """One-to-one greedy match of (start, end) spans; returns matched gold indices."""
    used, hit = set(), set()
    for gi, (gs, ge) in enumerate(gold):
        for pi, (ps, pe) in enumerate(pred):
            if pi in used:
                continue
            if (ps == gs and pe == ge) if exact else (ps < ge and gs < pe):
                used.add(pi)
                hit.add(gi)
                break
    return hit


def detection(sents: pd.DataFrame, ents: pd.DataFrame, ner: pd.DataFrame) -> dict:
    m = Matcher(load_all())
    rows = []
    for r in sents.itertuples(index=False):
        for s, e, es in m.find(r.text):
            for t in sorted({x["entity_type"] for x in es}):
                rows.append({"sent_id": r.sentence_id, "span_start": s, "span_end": e, "text": r.text[s:e],
                             "entity_type": t})
    d = apply_rules(pd.DataFrame(rows), sents.set_index("sentence_id").text.rename_axis("sent_id"))
    d = d[~d.suppressed & d.entity_type.isin(["DRUG", "DRUG_CLASS"])]
    chem = ner[ner.ner_label == "CHEMICAL"]
    systems = {}
    for sid in sents.sentence_id:
        dd = d[d.sent_id == sid]
        dict_spans = sorted({(a, b) for a, b in zip(dd.span_start, dd.span_end)})
        cls_spans = sorted({(a, b) for a, b, t in zip(dd.span_start, dd.span_end, dd.entity_type) if t == "DRUG_CLASS"})
        cc = chem[chem.sentence_id == sid]
        ner_spans = sorted(zip(cc.span_start, cc.span_end))
        comb = dict_spans + [x for x in ner_spans if not any(x[0] < b and a < x[1] for a, b in dict_spans)]
        systems[sid] = {"dictionary": dict_spans, "scispacy": ner_spans, "combined": sorted(comb),
                        "dictionary_class": cls_spans}
    out = {}
    for coll in ["all", "DrugBank", "MedLine"]:
        ss = sents if coll == "all" else sents[sents.collection == coll]
        res = {}
        for sysname in ["dictionary", "scispacy", "combined"]:
            r = {}
            for mode in ["exact", "overlap"]:
                tp = pred = gold = 0
                per_type = {t: [0, 0] for t in ["drug", "brand", "group", "drug_n"]}
                for sid in ss.sentence_id:
                    g = ents[ents.sentence_id == sid]
                    gs = list(zip(g.start, g.end))
                    ps = systems[sid][sysname]
                    hit = match(gs, ps, mode == "exact")
                    tp += len(hit)
                    pred += len(ps)
                    gold += len(gs)
                    for i, t in enumerate(g.type):
                        per_type[t][1] += 1
                        per_type[t][0] += i in hit
                r[mode] = {**prf(tp, pred, gold),
                           "recall_by_gold_type": {t: {"found": a, "gold": b, "recall": round(a / b, 3) if b else None}
                                                   for t, (a, b) in per_type.items()}}
            res[sysname] = r
        gr = ents[ents.sentence_id.isin(set(ss.sentence_id)) & (ents.type == "group")]
        found = sum(len(match([(a, b)], systems[s]["dictionary_class"], False)) for s, a, b in
                    zip(gr.sentence_id, gr.start, gr.end))
        res["group_recall_by_DRUG_CLASS_overlap"] = {"found": found, "gold": len(gr),
                                                     "recall": round(found / len(gr), 3) if len(gr) else None}
        out[coll] = res
    return out


def interactions(sents, ents, pairs, cr: Rules, rr: RelRules) -> dict:
    text_of = dict(zip(sents.sentence_id, sents.text))
    span = {e: (s, t, x) for e, s, t, x in zip(ents.entity_id, ents.start, ents.end, ents.text)}
    cache = {}
    preds = []
    for r in pairs.itertuples(index=False):
        text = text_of[r.sentence_id]
        if r.sentence_id not in cache:
            starts = clauses(text, cr)
            pseudo = [(s, e) for s, e, _ in find(cr.pseudo, text)]
            neg = [(s, e, t, d) for d in ("both", "forward", "backward") for s, e, t in find(cr.neg[d], text, pseudo)]
            cue = any(p.search(text) for p in rr.icue) or any(p.search(text) for v in rr.ddi.values() for p in v)
            cache[r.sentence_id] = (starts, neg, cue, rr.ddi_type(text))
        starts, neg, cue, dtype = cache[r.sentence_id]
        (s1, e1, x1), (s2, e2, x2) = span[r.e1], span[r.e2]
        same_clause = clause_of(starts, s1) == clause_of(starts, s2)
        negated = bool(nearest(neg, s1, e1, starts) or nearest(neg, s2, e2, starts))
        same_drug = x1.lower() == x2.lower()
        base = same_clause and cue and not same_drug
        preds.append({"pair_id": r.pair_id, "collection": r.collection, "gold": bool(r.ddi),
                      "gold_type": r.type if r.ddi else None, "pred_no_negation": base,
                      "pred": base and not negated, "pred_type": dtype if base and not negated else None})
    p = pd.DataFrame(preds)
    out = {}
    for coll in ["all", "DrugBank", "MedLine"]:
        q = p if coll == "all" else p[p.collection == coll]
        det = prf(int((q.pred & q.gold).sum()), int(q.pred.sum()), int(q.gold.sum()))
        cls = prf(int((q.pred & q.gold & (q.pred_type == q.gold_type)).sum()), int(q.pred.sum()), int(q.gold.sum()))
        per = {t: prf(int((q.pred_type == t).__and__(q.gold_type == t).sum()), int((q.pred_type == t).sum()),
                      int((q.gold_type == t).sum())) for t in DDI_TYPES}
        neg_pairs = q[~q.gold]
        out[coll] = {"pairs": len(q), "positive": int(q.gold.sum()), "detection": det, "classification": cls,
                     "by_type": per,
                     "negation_indirect": {"negative_pairs": len(neg_pairs),
                                           "false_positives_without_negation_rule": int(neg_pairs.pred_no_negation.sum()),
                                           "false_positives_with_negation_rule": int(neg_pairs.pred.sum()),
                                           "true_positives_lost_to_negation_rule":
                                               int((q.gold & q.pred_no_negation & ~q.pred).sum())},
                     "detection_without_negation_rule": prf(int((q.pred_no_negation & q.gold).sum()),
                                                            int(q.pred_no_negation.sum()), int(q.gold.sum()))}
    return out


def main() -> None:
    start_logging(log)
    cr = Rules(yaml.safe_load(CONTEXT_CONFIG.read_text(encoding="utf-8")))
    rr = RelRules(yaml.safe_load(REL_CONFIG.read_text(encoding="utf-8")))
    sents = pd.read_parquet(PROCESSED / "ddi2013_sentences.parquet")
    ents = pd.read_parquet(PROCESSED / "ddi2013_entities.parquet")
    # DDIExtraction offsets are end-inclusive ("45-52" for an 8-letter name; checked on all 18,442
    # continuous entities); make them end-exclusive like every other span in the pipeline
    ents = ents.assign(end=ents.end + 1)
    txt = sents.set_index("sentence_id").text
    bad = sum(txt[r.sentence_id][r.start:r.end] != r.text for r in ents[~ents.discontinuous].itertuples())
    if bad:
        raise SystemExit(f"{bad} DDIExtraction entity offsets do not match their text")
    pairs = pd.read_parquet(PROCESSED / "ddi2013_pairs.parquet")
    ner = pd.read_parquet(PROCESSED / "ddi2013_ner_spans.parquet")
    s1 = sents[sents.split == "test_ner"]
    e1 = ents[ents.split == "test_ner"]
    log.info("subtask 1: %d sentences, %d gold entities (%s)", len(s1), len(e1), e1.type.value_counts().to_dict())
    det = detection(s1, e1, ner[ner.split == "test_ner"])
    s2 = sents[sents.split == "test"]
    p2 = pairs[pairs.split == "test"]
    log.info("subtask 2: %d sentences, %d pairs, %d positive (%s)", len(s2), len(p2), int(p2.ddi.sum()),
             p2.type.value_counts().to_dict())
    inter = interactions(s2, ents[ents.split == "test"], p2, cr, rr)
    res = {"reference": "DDIExtraction 2013 test sets (independent human annotation)",
           "context_version": cr.version, "relations_version": rr.version,
           "subtask1_detection": det, "subtask2_interactions": inter}
    EVAL.mkdir(parents=True, exist_ok=True)
    (EVAL / "ddi2013_score.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    for coll in ["all", "DrugBank", "MedLine"]:
        for sysname in ["dictionary", "scispacy", "combined"]:
            for mode in ["exact", "overlap"]:
                v = det[coll][sysname][mode]
                log.info("NER %-8s %-10s %-7s P %.3f R %.3f F1 %.3f (tp %d pred %d gold %d) recall by type %s", coll,
                         sysname, mode, v["precision"], v["recall"], v["f1"], v["tp"], v["pred"], v["gold"],
                         {t: x["recall"] for t, x in v["recall_by_gold_type"].items()})
        log.info("NER %-8s group recall by DRUG_CLASS spans: %s", coll, det[coll]["group_recall_by_DRUG_CLASS_overlap"])
    for coll in ["all", "DrugBank", "MedLine"]:
        v = inter[coll]
        log.info("DDI %-8s pairs %d (+%d): detection %s; classification %s", coll, v["pairs"], v["positive"],
                 {k: v["detection"][k] for k in ("precision", "recall", "f1")},
                 {k: v["classification"][k] for k in ("precision", "recall", "f1")})
        log.info("DDI %-8s by type %s", coll, {t: (x["precision"], x["recall"], x["f1"]) for t, x in v["by_type"].items()})
        log.info("DDI %-8s negation (indirect): %s; detection without negation rule %s", coll, v["negation_indirect"],
                 {k: v["detection_without_negation_rule"][k] for k in ("precision", "recall", "f1")})


if __name__ == "__main__":
    main()
