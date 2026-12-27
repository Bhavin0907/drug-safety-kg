"""Submit reviewed LLM pre-annotations as annotations, unchanged, and report gold-set totals.

Phase 2, annotation support. The first annotator reviewed the llm_preannotation
predictions of G006-G050 and accepted them as they stand (decided 2026-12-27). This script
submits each one as an annotation under the account that owns LABEL_STUDIO_PAT, with the
prediction's result copied exactly and parent_prediction pointing at the prediction, so the
origin of every gold annotation stays recorded in Label Studio.

Re-runnable: a task that already has a submitted annotation is left alone (and reported as
identical to or different from its prediction). Before anything is written, every target
task is checked, and its predictions, annotations and drafts are saved to
data/processed/annotation/backups/. Drafts are never touched. Use --dry-run to check only,
and --report-only to print the totals without converting.
"""
from __future__ import annotations

import argparse
import json
import logging
import os
from collections import Counter
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BACKUPS = ROOT / "data" / "processed" / "annotation" / "backups"
MODEL_VERSION = "llm_preannotation"
ITEMS = [f"G{i:03d}" for i in range(6, 51)]

log = logging.getLogger("accept_predictions")


def session():
    import requests
    from dotenv import load_dotenv

    load_dotenv(ROOT / ".env")
    url = os.environ.get("LABEL_STUDIO_URL", "http://localhost:8080").rstrip("/")
    pat = os.environ.get("LABEL_STUDIO_PAT")
    if not pat:
        raise SystemExit("LABEL_STUDIO_PAT is not set in .env")
    s = requests.Session()
    r = s.post(f"{url}/api/token/refresh/", json={"refresh": pat}, timeout=30)
    r.raise_for_status()
    s.headers["Authorization"] = f"Bearer {r.json()['access']}"
    return s, url


def get(s, url, path, **params):
    r = s.get(f"{url}{path}", params=params, timeout=60)
    r.raise_for_status()
    return r.json()


def strip_origin(result):
    """Result without the 'origin' key the front end adds, for comparing with a prediction."""
    return [{k: v for k, v in r.items() if k != "origin"} for r in result]


def report(s, url, tasks) -> None:
    mentions, relations, qa, hop = Counter(), Counter(), Counter(), Counter()
    per_item = {}
    for item in sorted(tasks):
        anns = [a for a in get(s, url, f"/api/tasks/{tasks[item]['id']}/annotations/") if not a.get("was_cancelled")]
        per_item[item] = len(anns)
        if len(anns) != 1:
            continue
        for r in anns[0]["result"]:
            if r.get("type") == "labels":
                mentions[r["value"]["labels"][0]] += 1
            elif r.get("type") == "relation":
                relations[(r.get("labels") or ["(untyped)"])[0]] += 1
            elif r.get("from_name") == "qa_seed":
                qa[r["value"]["choices"][0]] += 1
            elif r.get("from_name") == "hop":
                hop[r["value"]["choices"][0]] += 1
    missing = [i for i, n in per_item.items() if n == 0]
    multiple = [i for i, n in per_item.items() if n > 1]
    log.info("tasks with exactly one submitted annotation: %d of %d; none: %s; several: %s",
             sum(n == 1 for n in per_item.values()), len(per_item), missing or "-", multiple or "-")
    label_drug = mentions.pop("LABEL_DRUG", 0)
    log.info("mentions %d (excluding %d [LABEL DRUG] markers): %s", sum(mentions.values()), label_drug,
             ", ".join(f"{k} {v}" for k, v in mentions.most_common()))
    log.info("relations %d: %s", sum(relations.values()), ", ".join(f"{k} {v}" for k, v in relations.most_common()))
    log.info("qa_seed: %s; hop (qa_seed yes): %s; sentences without qa_seed: %d",
             dict(qa), dict(hop), len(per_item) - sum(qa.values()))


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--project", type=int, default=1)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args()

    s, url = session()
    tasks = {t["data"]["item_id"]: t for t in get(s, url, "/api/tasks/", project=args.project, page_size=1000)["tasks"]}
    if args.report_only:
        report(s, url, tasks)
        return

    plans, state = [], {}
    for item in ITEMS:
        if item not in tasks:
            raise SystemExit(f"project {args.project} has no task {item}")
        tid = tasks[item]["id"]
        preds = [p for p in get(s, url, "/api/predictions/", task=tid) if p.get("model_version") == MODEL_VERSION]
        anns = [a for a in get(s, url, f"/api/tasks/{tid}/annotations/") if not a.get("was_cancelled")]
        drafts = get(s, url, f"/api/tasks/{tid}/drafts")
        if len(preds) != 1:
            raise SystemExit(f"{item}: expected one {MODEL_VERSION} prediction, found {len(preds)}; nothing written")
        state[item] = {"task_id": tid, "predictions": preds, "annotations": anns, "drafts": drafts}
        if anns:
            same = any(strip_origin(a["result"]) == preds[0]["result"] for a in anns)
            log.info("%s: already has %d submitted annotation(s) (%s prediction); left alone",
                     item, len(anns), "identical to" if same else "different from")
            continue
        if drafts:
            log.warning("%s: has %d unsubmitted draft(s); the draft is left untouched", item, len(drafts))
        plans.append((item, tid, preds[0]))

    log.info("%d of %d tasks to convert", len(plans), len(ITEMS))
    if args.dry_run or not plans:
        if args.dry_run:
            log.info("dry run: nothing written")
        report(s, url, tasks)
        return

    BACKUPS.mkdir(parents=True, exist_ok=True)
    backup = BACKUPS / f"accept_predictions_{datetime.now().strftime('%Y%m%dT%H%M%S')}.json"
    backup.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
    log.info("backed up predictions, annotations and drafts of %d tasks to %s", len(state), backup.relative_to(ROOT))

    for i, (item, tid, pred) in enumerate(plans, 1):
        body = {"result": pred["result"], "was_cancelled": False, "ground_truth": False,
                "parent_prediction": pred["id"]}
        r = s.post(f"{url}/api/tasks/{tid}/annotations/", json=body, timeout=30)
        if r.status_code >= 400:
            raise SystemExit(f"{item}: {r.status_code} {r.text[:300]}")
        made = r.json()
        if strip_origin(made["result"]) != pred["result"]:
            raise SystemExit(f"{item}: stored annotation {made['id']} differs from its prediction")
        if i % 10 == 0 or i == len(plans):
            log.info("converted %d/%d (last: %s, annotation %d, parent_prediction %s)",
                     i, len(plans), item, made["id"], made.get("parent_prediction"))
    report(s, url, tasks)


if __name__ == "__main__":
    main()
