"""LLM pre-annotation of the shared gold sentences, loaded as Label Studio predictions.

Phase 2, annotation support (not part of the extraction pipeline being scored).

The pre-annotations for G006-G050 are written by hand-off from an LLM into
`data/processed/annotation/llm_preannotation_spec.json`, keyed by mention text, not
character offsets. This script turns them into Label Studio prediction results:

  build (default)  validate the spec against the guidelines' structural rules, compute
                   offsets, and write
                     ls_tasks_shared_llm.json      the 50 tasks with a second predictions
                                                   entry (model_version llm_preannotation)
                                                   on G006-G050
                     llm_preannotation_review.csv  one row per sentence, review-first rows
                                                   on top
  --push           add the predictions to the existing tasks of a running Label Studio
                   project through its API (re-importing the file would duplicate the
                   tasks), replacing earlier llm_preannotation predictions, and set the
                   project's model_version so these predictions pre-fill new annotations.
                   Needs LABEL_STUDIO_PAT (a personal access token) in .env.

ls_tasks_shared.json is never modified: the second annotator imports it and must see no
LLM output (guidelines 10). G001-G005, annotated from scratch, get no LLM prediction.
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ANN = ROOT / "data" / "processed" / "annotation"
SPEC = ANN / "llm_preannotation_spec.json"
TASKS_IN = ANN / "ls_tasks_shared.json"
TASKS_OUT = ANN / "ls_tasks_shared_llm.json"
REVIEW_OUT = ANN / "llm_preannotation_review.csv"

MODEL_VERSION = "llm_preannotation"
FIRST_ITEM, LAST_ITEM = 6, 50          # G006..G050; G001-G005 are the annotator's own
SCORE = {"clear": 1.0, "review": 0.5}  # shown in the Data Manager "prediction score" column

TYPES = {"DRUG", "DRUG_CLASS", "TARGET", "REACTION", "CONDITION"}
RELATIONS = {  # relation -> (allowed source types, allowed target types), guidelines 5.1
    "CAUSES": ({"DRUG", "LABEL"}, {"REACTION"}),
    "CONTRAINDICATED_IN": ({"DRUG", "LABEL"}, {"CONDITION"}),
    "INTERACTS_WITH": ({"DRUG", "DRUG_CLASS", "LABEL"}, {"DRUG", "DRUG_CLASS"}),
    "METABOLIZED_BY": ({"DRUG", "LABEL"}, {"TARGET"}),
    "INHIBITS": ({"DRUG", "LABEL"}, {"TARGET"}),
    "INDUCES": ({"DRUG", "LABEL"}, {"TARGET"}),
    "TREATS": ({"DRUG", "LABEL"}, {"CONDITION"}),
    "OUTCOME_OF": ({"REACTION"}, {"DRUG", "DRUG_CLASS"}),
}
CHOICES = {
    "polarity": {"affirmed", "negated"},
    "certainty": {"definite", "possible", "unknown"},
    "ddi_type": {"advise", "effect", "mechanism", "int"},
    "significance": {"significant", "not_significant", "unspecified"},
}
FLAGS = {"uncertain", "attribute_conflict"}
LABEL_ID, LABEL_SPAN = "label_drug", (0, 12)

log = logging.getLogger("llm_preannotation")


def find_span(text: str, needle: str, occ: int) -> tuple[int, int]:
    """Start and end of the occ-th whole-word occurrence of needle (case-sensitive)."""
    pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(needle) + r"(?![A-Za-z0-9])")
    hits = [m.span() for m in pat.finditer(text)]
    if len(hits) < occ:
        raise ValueError(f"'{needle}' occurrence {occ} not found ({len(hits)} found)")
    return hits[occ - 1]


def build_result(item: str, text: str, s: dict) -> tuple[list[dict], dict]:
    """Label Studio result list for one sentence, plus counts for the review sheet."""
    err = lambda msg: ValueError(f"{item}: {msg}")  # noqa: E731
    if not text.startswith("[LABEL DRUG] "):
        raise err("text does not start with the [LABEL DRUG] marker")
    out = [{"id": LABEL_ID, "from_name": "mention", "to_name": "text", "type": "labels",
            "value": {"start": 0, "end": 12, "text": "[LABEL DRUG]", "labels": ["LABEL_DRUG"]}}]
    spans, types = {"L": LABEL_SPAN}, {"L": "LABEL"}
    ids = {"L": LABEL_ID}

    for k, m in s["mentions"].items():
        if m["type"] not in TYPES:
            raise err(f"{k}: unknown type {m['type']}")
        a, b = find_span(text, m["text"], m.get("occ", 1))
        for k2, (a2, b2) in spans.items():
            if a < b2 and a2 < b:
                raise err(f"{k} '{m['text']}' overlaps {k2} (spans do not nest, 4)")
        spans[k], types[k], ids[k] = (a, b), m["type"], f"{item}_{k}"
        region = {"start": a, "end": b, "text": text[a:b]}
        out.append({"id": ids[k], "from_name": "mention", "to_name": "text", "type": "labels",
                    "value": {**region, "labels": [m["type"]]}})
        for field, allowed in CHOICES.items():
            if field in m:
                if m[field] not in allowed:
                    raise err(f"{k}: {field}={m[field]}")
                out.append({"id": ids[k], "from_name": field, "to_name": "text", "type": "choices",
                            "value": {**region, "choices": [m[field]]}})
        if m.get("flags"):
            if not set(m["flags"]) <= FLAGS or not m.get("note"):
                raise err(f"{k}: bad flags or flag without a note (3.5)")
            out.append({"id": ids[k], "from_name": "flags", "to_name": "text", "type": "choices",
                        "value": {**region, "choices": m["flags"]}})
        for field in ("population", "note"):
            if m.get(field):
                out.append({"id": ids[k], "from_name": field, "to_name": "text", "type": "textarea",
                            "value": {**region, "text": [m[field]]}})

    objects: dict[str, set[str]] = {}
    for src, rel, dst in s["relations"]:
        if rel not in RELATIONS or src not in types or dst not in types:
            raise err(f"bad relation {src} {rel} {dst}")
        ok_src, ok_dst = RELATIONS[rel]
        if types[src] not in ok_src or types[dst] not in ok_dst:
            raise err(f"{rel} from {types[src]} to {types[dst]} not allowed (5.1)")
        objects.setdefault(dst, set()).add(rel)
        out.append({"from_id": ids[src], "to_id": ids[dst], "type": "relation",
                    "direction": "right", "labels": [rel]})

    # Attribute placement (6, 11): on every relation object; ddi_type/significance only
    # on INTERACTS_WITH objects; REACTION/CONDITION mentions always carry polarity and certainty.
    for k, m in s["mentions"].items():
        needs_pc = k in objects or m["type"] in {"REACTION", "CONDITION"}
        if needs_pc and not ("polarity" in m and "certainty" in m):
            raise err(f"{k}: missing polarity/certainty")
        is_ddi = "INTERACTS_WITH" in objects.get(k, set())
        if is_ddi != ("ddi_type" in m and "significance" in m) or (not is_ddi and ("ddi_type" in m or "significance" in m)):
            raise err(f"{k}: ddi_type/significance must be set exactly on INTERACTS_WITH objects")
        if not needs_pc and ("polarity" in m or "certainty" in m):
            raise err(f"{k}: attributes on a mention that is not a relation object")

    if s["qa_seed"] not in {"yes", "no"}:
        raise err("qa_seed")
    out.append({"id": f"{item}_qa", "from_name": "qa_seed", "to_name": "text", "type": "choices",
                "value": {"choices": [s["qa_seed"]]}})
    if s["qa_seed"] == "yes":
        if s.get("hop") not in {"single-hop", "multi-hop"}:
            raise err("qa_seed yes needs hop")
        out.append({"id": f"{item}_hop", "from_name": "hop", "to_name": "text", "type": "choices",
                    "value": {"choices": [s["hop"]]}})
        if s.get("question"):
            out.append({"id": f"{item}_q", "from_name": "draft_question", "to_name": "text",
                        "type": "textarea", "value": {"text": [s["question"]]}})
    if s["confidence"] not in SCORE or (s["confidence"] == "review") != bool(s["reason"]):
        raise err("confidence must be clear (no reason) or review (with a reason)")

    counts = {"mentions": len(s["mentions"]), "relations": len(s["relations"]),
              "flagged_mentions": sum(bool(m.get("flags")) for m in s["mentions"].values())}
    return out, counts


def build() -> tuple[list[dict], dict[str, dict]]:
    spec = json.loads(SPEC.read_text(encoding="utf-8"))
    tasks = json.loads(TASKS_IN.read_text(encoding="utf-8"))
    wanted = {f"G{i:03d}" for i in range(FIRST_ITEM, LAST_ITEM + 1)}
    items = {k for k in spec if not k.startswith("_")}
    if items != wanted:
        raise SystemExit(f"spec items differ from G006-G050: missing {sorted(wanted - items)}, "
                         f"extra {sorted(items - wanted)}")

    preds, rows = {}, []
    for t in tasks:
        item = t["data"]["item_id"]
        if item not in wanted:
            continue
        s = spec[item]
        result, counts = build_result(item, t["data"]["text"], s)
        preds[item] = {"model_version": MODEL_VERSION, "score": SCORE[s["confidence"]], "result": result}
        t["predictions"] = [p for p in t["predictions"] if p.get("model_version") != MODEL_VERSION]
        t["predictions"].append(preds[item])
        rows.append({"item_id": item, "confidence": s["confidence"], **counts,
                     "qa_seed": s["qa_seed"], "reason": s["reason"]})
    if len(preds) != len(wanted):
        raise SystemExit(f"{len(preds)} of {len(wanted)} spec items found in {TASKS_IN.name}")

    TASKS_OUT.write_text(json.dumps(tasks, ensure_ascii=False, indent=1), encoding="utf-8")
    rows.sort(key=lambda r: (r["confidence"] != "review", r["item_id"]))
    with REVIEW_OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    n_rev = sum(r["confidence"] == "review" for r in rows)
    log.info("validated %d sentences: %d review first, %d clear", len(rows), n_rev, len(rows) - n_rev)
    log.info("mentions %d, relations %d, flagged mentions %d, qa_seed yes %d",
             sum(r["mentions"] for r in rows), sum(r["relations"] for r in rows),
             sum(r["flagged_mentions"] for r in rows), sum(r["qa_seed"] == "yes" for r in rows))
    log.info("wrote %s and %s (%s unchanged)", TASKS_OUT.name, REVIEW_OUT.name, TASKS_IN.name)
    return tasks, preds


def push(preds: dict[str, dict], project: int) -> None:
    import requests
    from dotenv import load_dotenv

    load_dotenv(ROOT / ".env")
    url = os.environ.get("LABEL_STUDIO_URL", "http://localhost:8080").rstrip("/")
    pat = os.environ.get("LABEL_STUDIO_PAT")
    if not pat:
        raise SystemExit("LABEL_STUDIO_PAT is not set in .env (Label Studio > Account & Settings "
                         "> Personal Access Token)")
    s = requests.Session()
    r = s.post(f"{url}/api/token/refresh/", json={"refresh": pat}, timeout=30)
    r.raise_for_status()
    s.headers["Authorization"] = f"Bearer {r.json()['access']}"

    r = s.get(f"{url}/api/tasks/", params={"project": project, "page_size": 1000, "fields": "all"}, timeout=60)
    r.raise_for_status()
    tasks = r.json()["tasks"] if isinstance(r.json(), dict) else r.json()
    by_item = {t["data"]["item_id"]: t for t in tasks}
    missing = sorted(set(preds) - set(by_item))
    if missing:
        raise SystemExit(f"project {project} has no task for {missing}")
    log.info("project %d: %d tasks", project, len(tasks))

    for i, (item, pred) in enumerate(sorted(preds.items()), 1):
        t = by_item[item]
        if t.get("total_annotations"):
            log.warning("%s already has %d annotation(s); the prediction is added but will not "
                        "pre-fill them", item, t["total_annotations"])
        r = s.get(f"{url}/api/predictions/", params={"task": t["id"]}, timeout=30)
        r.raise_for_status()
        for old in r.json():
            if old.get("model_version") == MODEL_VERSION:
                s.delete(f"{url}/api/predictions/{old['id']}/", timeout=30).raise_for_status()
        r = s.post(f"{url}/api/predictions/", json={"task": t["id"], **pred}, timeout=30)
        if r.status_code >= 400:
            raise SystemExit(f"{item}: {r.status_code} {r.text[:300]}")
        if i % 10 == 0 or i == len(preds):
            log.info("pushed %d/%d", i, len(preds))

    r = s.patch(f"{url}/api/projects/{project}/", json={"model_version": MODEL_VERSION}, timeout=30)
    if r.status_code >= 400:
        raise SystemExit(f"setting model_version: {r.status_code} {r.text[:300]}")
    log.info("project %d model_version = %s (pre-fills new annotations; existing annotations "
             "on G001-G005 are untouched)", project, r.json().get("model_version"))


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--push", action="store_true", help="add predictions to a running Label Studio project")
    ap.add_argument("--project", type=int, default=1, help="Label Studio project id (default 1)")
    args = ap.parse_args()
    _, preds = build()
    if args.push:
        push(preds, args.project)


if __name__ == "__main__":
    main()
