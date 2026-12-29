"""Freeze the first annotation of the Phase 2 gold set (Label Studio project 1) to a file.

Phase 2, step 2.7 input. Every score is computed from this file, not from the live project, so
results do not change if the project is edited later. The first annotation of G006-G050 is the
accepted LLM pre-annotation and all normalisation identifiers were assigned by an LLM, so scores
against this file are agreement with accepted LLM output, not measured correctness (phase-2.md).

  python -m src.extract.gold_export

Writes data/processed/annotation/gold_first_annotation.json: per item (G001-G050) the sentence
identifiers, the calibration/test split, the mentions (type, span relative to the stored
sentence text, text, norm_id), the relations (type, from, to) with the attributes stored on the
relation's object region (polarity, certainty, ddi_type, significance, population, flags), and a
SHA-256 of the content. Needs LABEL_STUDIO_PAT in .env and Label Studio running.
"""
from __future__ import annotations

import hashlib
import json

import pandas as pd

from src.extract.accept_predictions import ROOT, get, session
from src.ingest.common import get_logger, start_logging

OUT = ROOT / "data" / "processed" / "annotation" / "gold_first_annotation.json"
PREFIX = len("[LABEL DRUG] ")
ATTRS = ("polarity", "certainty", "ddi_type", "significance", "flags")
TEXTS = ("population", "norm_id", "note")

log = get_logger("gold_export")


def item(task, ann, man, split) -> dict:
    res = ann["result"]
    mentions, attrs = {}, {}
    for r in res:
        if r.get("type") == "labels" and r.get("from_name") == "mention":
            v = r["value"]
            lab = v["labels"][0]
            if lab == "LABEL_DRUG":
                mentions[r["id"]] = {"id": r["id"], "type": "LABEL_DRUG", "start": None, "end": None, "text": "[LABEL DRUG]"}
            else:
                mentions[r["id"]] = {"id": r["id"], "type": lab, "start": v["start"] - PREFIX,
                                     "end": v["end"] - PREFIX, "text": v["text"]}
        elif r.get("type") == "choices" and r.get("from_name") in ATTRS and "start" in r.get("value", {}):
            attrs.setdefault(r["id"], {})[r["from_name"]] = r["value"]["choices"] if r["from_name"] == "flags" \
                else r["value"]["choices"][0]
        elif r.get("type") == "textarea" and r.get("from_name") in TEXTS and "start" in r.get("value", {}):
            attrs.setdefault(r["id"], {})[r["from_name"]] = " ".join(r["value"]["text"]).strip()
    text = man["text"]
    for m in mentions.values():
        a = attrs.get(m["id"], {})
        m["norm_id"] = a.get("norm_id")
        m["attributes"] = {k: a[k] for k in ATTRS + ("population",) if k in a}
        if m["start"] is not None and text[m["start"]:m["end"]] != m["text"]:
            raise SystemExit(f"{task['data']['item_id']}: mention {m['text']!r} not at its offsets")
    rels = [{"type": r["labels"][0] if r.get("labels") else None, "from": r["from_id"], "to": r["to_id"],
             "attributes": dict(mentions[r["to_id"]]["attributes"]) if r["to_id"] in mentions else {}}
            for r in res if r.get("type") == "relation"]
    per_sent = {r["from_name"]: r["value"].get("choices", r["value"].get("text"))
                for r in res if r.get("type") in ("choices", "textarea") and "start" not in r.get("value", {})}
    return {"item_id": task["data"]["item_id"], "sent_id": man["sent_id"], "split": split,
            "section": man["section"], "section_group": man["section_group"], "set_id": man["set_id"],
            "ingredient_rxcuis": [str(x) for x in man["ingredient_rxcuis"]], "text": text,
            "annotation_id": ann["id"], "updated_at": ann.get("updated_at"),
            "mentions": list(mentions.values()), "relations": rels, "sentence_fields": per_sent}


def main() -> None:
    start_logging(log)
    s, url = session()
    man = pd.read_parquet(ROOT / "data" / "processed" / "annotation" / "gold_manifest.parquet").set_index("item_id")
    split = pd.read_csv(ROOT / "data" / "gold" / "gold_split.csv").set_index("item_id").split.to_dict()
    tasks = get(s, url, "/api/tasks/", project=1, page_size=1000)["tasks"]
    items = []
    for t in sorted(tasks, key=lambda t: t["data"]["item_id"]):
        anns = [a for a in get(s, url, f"/api/tasks/{t['id']}/annotations/") if not a.get("was_cancelled")]
        if len(anns) != 1:
            raise SystemExit(f"{t['data']['item_id']}: expected one submitted annotation, found {len(anns)}")
        iid = t["data"]["item_id"]
        items.append(item(t, anns[0], man.loc[iid], split.get(iid)))
    body = json.dumps(items, ensure_ascii=False, sort_keys=True)
    doc = {"what": "first annotation of the Phase 2 gold set (Label Studio project 1)",
           "caveat": "G006-G050 mentions, relations and attributes are the accepted LLM pre-annotation; all norm_ids "
                     "were assigned by an LLM without human verification. Scores against this file are agreement "
                     "with accepted LLM output, not measured correctness.",
           "sha256": hashlib.sha256(body.encode()).hexdigest(), "items": items}
    OUT.write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
    n_m = sum(len([m for m in i["mentions"] if m["type"] != "LABEL_DRUG"]) for i in items)
    n_r = sum(len(i["relations"]) for i in items)
    log.info("wrote %s: %d items, %d mentions, %d relations, sha256 %s", OUT.name, len(items), n_m, n_r, doc["sha256"][:16])
    by = pd.Series([i["split"] for i in items]).value_counts().to_dict()
    log.info("split: %s", by)


if __name__ == "__main__":
    main()
