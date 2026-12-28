"""Remove the LLM's review markers from submitted gold annotations.

Phase 2, annotation support. The accepted pre-annotations of G006-G050 carried the model's
'uncertain' flags and per-mention notes beginning "LLM:". The first annotator accepted those
sentences (decided 2026-12-28), so the markers are removed: every result entry from the
'flags' control, and every 'note' whose text begins "LLM:". Nothing else is changed; notes
written by the annotator are kept.

Re-runnable (an annotation without markers is left alone). Before writing, the affected
annotations are saved to data/processed/annotation/backups/. Use --dry-run to list only.
Needs LABEL_STUDIO_PAT in .env.
"""
from __future__ import annotations

import argparse
import json
import logging
from datetime import datetime

from src.extract.accept_predictions import BACKUPS, ROOT, get, session

log = logging.getLogger("strip_llm_markers")


def is_marker(r: dict) -> bool:
    if r.get("from_name") == "flags":
        return True
    if r.get("from_name") == "note":
        text = r.get("value", {}).get("text") or [""]
        return str(text[0]).startswith("LLM:")
    return False


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--project", type=int, default=1)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    s, url = session()
    tasks = get(s, url, "/api/tasks/", project=args.project, page_size=1000)["tasks"]
    plans = []
    for t in sorted(tasks, key=lambda t: t["data"]["item_id"]):
        item = t["data"]["item_id"]
        for a in get(s, url, f"/api/tasks/{t['id']}/annotations/"):
            if a.get("was_cancelled"):
                continue
            regions = {r["id"]: r["value"].get("text") for r in a["result"] if r.get("type") == "labels"}
            hits = [r for r in a["result"] if is_marker(r)]
            for r in hits:
                what = r["value"]["choices"] if r["from_name"] == "flags" else r["value"]["text"][0]
                log.info("%s: %s on %r: %s", item, r["from_name"], regions.get(r["id"]), what)
            if hits:
                plans.append((item, a, [r for r in a["result"] if not is_marker(r)], len(hits)))

    n_flags = sum(1 for _, a, _, _ in plans for r in a["result"] if r.get("from_name") == "flags")
    log.info("%d marker(s) (%d flags, %d notes) in %d annotation(s)",
             sum(n for *_, n in plans), n_flags, sum(n for *_, n in plans) - n_flags, len(plans))
    if args.dry_run or not plans:
        log.info("dry run: nothing written" if args.dry_run else "nothing to do")
        return

    BACKUPS.mkdir(parents=True, exist_ok=True)
    backup = BACKUPS / f"strip_llm_markers_{datetime.now().strftime('%Y%m%dT%H%M%S')}.json"
    backup.write_text(json.dumps({item: a for item, a, _, _ in plans}, ensure_ascii=False, indent=1),
                      encoding="utf-8")
    log.info("backed up %d annotation(s) to %s", len(plans), backup.relative_to(ROOT))
    for item, a, new, n in plans:
        r = s.patch(f"{url}/api/annotations/{a['id']}/", json={"result": new}, timeout=30)
        if r.status_code >= 400:
            raise SystemExit(f"{item}: {r.status_code} {r.text[:300]} (backup {backup.name})")
        if any(is_marker(x) for x in r.json()["result"]) or len(r.json()["result"]) != len(new):
            raise SystemExit(f"{item}: stored result is not the expected one")
        log.info("%s: removed %d marker(s) from annotation %d", item, n, a["id"])


if __name__ == "__main__":
    main()
