"""Apply recorded corrections to saved gold annotations through the Label Studio API.

Phase 2, annotation support. G001-G005 were annotated from scratch by the first annotator
and then corrected against the guidelines with LLM assistance (decided 2026-12-27). The
corrections are declared below, keyed by character offsets and checked against the stored
text, so each change is auditable and the script can be re-run: an operation that is
already applied is skipped, and an annotation that is in neither the expected nor the
corrected state stops the run before anything is written.

Before an annotation is changed, its stored result is saved to
data/processed/annotation/backups/. Use --dry-run to see the changes without writing.

Needs LABEL_STUDIO_PAT (a personal access token) in .env; LABEL_STUDIO_URL defaults to
http://localhost:8080.
"""
from __future__ import annotations

import argparse
import copy
import json
import logging
import os
import secrets
import string
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BACKUPS = ROOT / "data" / "processed" / "annotation" / "backups"
LABEL = (0, 12)

# Spans are (start, end) into the task text, which begins with "[LABEL DRUG] ".
CORRECTIONS: dict[str, list[tuple]] = {
    "G001": [
        ("trim", (35, 47), (35, 46)),                                     # "salicylates " -> "salicylates"
        ("delete_relation", LABEL, (147, 166)),                           # [LABEL DRUG] -> salicylate toxicity (5.3)
        ("relation_label", LABEL, (35, 46), "INTERACTS_WITH"),
        ("relation_label", LABEL, (120, 131), "INTERACTS_WITH"),
        ("reverse_relation", (35, 46), (147, 166), "OUTCOME_OF"),         # toxicity -> salicylates (5.1, 5.3)
        ("choice", (35, 46), "ddi_type", "effect"),                       # effect before mechanism (5.3)
        ("choice", (120, 131), "ddi_type", "effect"),
        ("add_mention", "torsemide", 1, "DRUG"),                          # label drug's own name (4.1)
        ("add_mention", "torsemide", 2, "DRUG"),
    ],
    "G002": [
        ("shrink", (88, 104), "ACE"),                                     # "catalyzed by ACE" -> "ACE"
    ],
    "G004": [
        ("trim", (13, 23), (13, 22)),                                     # "Phenytoin " -> "Phenytoin"
        ("relation_label", LABEL, (13, 22), "INTERACTS_WITH"),
        ("relation_label", LABEL, (76, 85), "INTERACTS_WITH"),
        ("choice", (13, 22), "ddi_type", "mechanism"),                    # exposure change (5.3)
        ("choice", (76, 85), "ddi_type", "mechanism"),
    ],
}

log = logging.getLogger("annotation_corrections")


class Stop(Exception):
    pass


def _new_id() -> str:
    alphabet = string.ascii_letters + string.digits
    return "".join(secrets.choice(alphabet) for _ in range(10))


def _regions(result: list[dict]) -> dict[tuple[int, int], str]:
    out = {}
    for r in result:
        if r.get("type") == "labels":
            out[(r["value"]["start"], r["value"]["end"])] = r["id"]
    return out


def _move(result: list[dict], rid: str, start: int, end: int, text: str) -> None:
    for r in result:
        if r.get("id") == rid and "start" in r.get("value", {}):
            r["value"].update(start=start, end=end, text=text[start:end])


def apply(item: str, text: str, result: list[dict]) -> tuple[list[dict], list[str]]:
    """Return the corrected result and a description of each change made."""
    res, done = copy.deepcopy(result), []

    def region(span, what):
        rid = _regions(res).get(span)
        if rid is None:
            raise Stop(f"{item} {what}: no region at {span} ({text[span[0]:span[1]]!r})")
        return rid

    def relation(a, b):
        return next((r for r in res if r.get("type") == "relation" and r["from_id"] == a and r["to_id"] == b), None)

    for op in CORRECTIONS[item]:
        kind = op[0]
        if kind == "trim":
            old, new = op[1], op[2]
            regs = _regions(res)
            if new in regs and old not in regs:
                continue
            if text[new[0]:new[1]] != text[old[0]:old[1]].strip():
                raise Stop(f"{item} trim: {text[old[0]:old[1]]!r} does not trim to {text[new[0]:new[1]]!r}")
            _move(res, region(old, "trim"), *new, text)
            done.append(f"trim {text[old[0]:old[1]]!r} {old} -> {new}")
        elif kind == "shrink":
            old, word = op[1], op[2]
            inner = text[old[0]:old[1]]
            regs = _regions(res)
            if old not in regs:
                if any(text[s:e] == word and old[0] <= s and e <= old[1] for s, e in regs):
                    continue
                raise Stop(f"{item} shrink: no region at {old}")
            if inner.count(word) != 1:
                raise Stop(f"{item} shrink: {word!r} occurs {inner.count(word)} times in {inner!r}")
            s = old[0] + inner.index(word)
            _move(res, regs[old], s, s + len(word), text)
            done.append(f"shrink {inner!r} {old} -> {word!r} {(s, s + len(word))}")
        elif kind == "delete_relation":
            a, b = region(op[1], "delete"), region(op[2], "delete")
            rel = relation(a, b)
            if rel is not None:
                res.remove(rel)
                done.append(f"delete relation {text[op[1][0]:op[1][1]]!r} -> {text[op[2][0]:op[2][1]]!r}")
        elif kind == "relation_label":
            a, b = region(op[1], "label"), region(op[2], "label")
            rel = relation(a, b)
            if rel is None:
                raise Stop(f"{item}: no relation {op[1]} -> {op[2]}")
            if rel.get("labels") != [op[3]]:
                rel["labels"] = [op[3]]
                done.append(f"type {text[op[1][0]:op[1][1]]!r} -> {text[op[2][0]:op[2][1]]!r} = {op[3]}")
        elif kind == "reverse_relation":
            a, b = region(op[1], "reverse"), region(op[2], "reverse")
            fwd, back = relation(a, b), relation(b, a)
            if fwd is None and back is None:
                raise Stop(f"{item}: no relation between {op[1]} and {op[2]}")
            if fwd is not None:
                fwd["from_id"], fwd["to_id"] = b, a
                back = fwd
                done.append(f"reverse {text[op[1][0]:op[1][1]]!r} -> {text[op[2][0]:op[2][1]]!r}")
            if back.get("labels") != [op[3]]:
                back["labels"] = [op[3]]
                done.append(f"type {text[op[2][0]:op[2][1]]!r} -> {text[op[1][0]:op[1][1]]!r} = {op[3]}")
        elif kind == "choice":
            span, field, value = op[1], op[2], op[3]
            rid = region(span, field)
            hit = next((r for r in res if r.get("id") == rid and r.get("from_name") == field), None)
            if hit is None:
                res.append({"id": rid, "from_name": field, "to_name": "text", "type": "choices", "origin": "manual",
                            "value": {"start": span[0], "end": span[1], "text": text[span[0]:span[1]], "choices": [value]}})
                done.append(f"{field} {text[span[0]:span[1]]!r} = {value} (added)")
            elif hit["value"].get("choices") != [value]:
                done.append(f"{field} {text[span[0]:span[1]]!r} {hit['value'].get('choices')} -> {value}")
                hit["value"]["choices"] = [value]
        elif kind == "add_mention":
            word, occ, label = op[1], op[2], op[3]
            starts, i = [], text.find(word)
            while i != -1:
                starts.append(i)
                i = text.find(word, i + 1)
            if len(starts) < occ:
                raise Stop(f"{item}: {word!r} occurrence {occ} not found")
            s, e = starts[occ - 1], starts[occ - 1] + len(word)
            regs = _regions(res)
            if (s, e) in regs:
                continue
            if any(a < e and s < b for a, b in regs):
                raise Stop(f"{item}: {word!r} at {(s, e)} overlaps an existing region")
            res.append({"id": _new_id(), "from_name": "mention", "to_name": "text", "type": "labels", "origin": "manual",
                        "value": {"start": s, "end": e, "text": word, "labels": [label]}})
            done.append(f"add {label} {word!r} {(s, e)}")
        else:
            raise Stop(f"unknown operation {kind}")

    for r in res:  # every stored span must still match the text
        v = r.get("value", {})
        if "start" in v and isinstance(v.get("text"), str) and text[v["start"]:v["end"]] != v["text"]:
            raise Stop(f"{item}: span {v['start']}-{v['end']} does not match its text")
    return res, done


def main() -> None:
    import requests
    from dotenv import load_dotenv

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--project", type=int, default=1)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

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

    r = s.get(f"{url}/api/tasks/", params={"project": args.project, "page_size": 1000}, timeout=60)
    r.raise_for_status()
    by_item = {t["data"]["item_id"]: t for t in r.json()["tasks"]}

    # Read and check everything first; write only if every item can be corrected.
    plans = []
    for item in CORRECTIONS:
        task = by_item.get(item)
        if task is None:
            raise SystemExit(f"project {args.project} has no task {item}")
        r = s.get(f"{url}/api/tasks/{task['id']}/annotations/", timeout=30)
        r.raise_for_status()
        anns = [a for a in r.json() if not a.get("was_cancelled")]
        if len(anns) != 1:
            raise SystemExit(f"{item}: expected one saved annotation, found {len(anns)}")
        try:
            new, done = apply(item, task["data"]["text"], anns[0]["result"])
        except Stop as e:
            raise SystemExit(f"stopped, nothing written: {e}")
        plans.append((item, anns[0], new, done))

    BACKUPS.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%dT%H%M%S")
    for item, ann, new, done in plans:
        if not done:
            log.info("%s (annotation %d): already corrected, nothing to do", item, ann["id"])
            continue
        for d in done:
            log.info("%s: %s", item, d)
        if args.dry_run:
            continue
        backup = BACKUPS / f"{item}_annotation{ann['id']}_{stamp}.json"
        backup.write_text(json.dumps(ann, ensure_ascii=False, indent=1), encoding="utf-8")
        r = s.patch(f"{url}/api/annotations/{ann['id']}/", json={"result": new}, timeout=30)
        if r.status_code >= 400:
            raise SystemExit(f"{item}: {r.status_code} {r.text[:300]} (backup {backup.name})")
        log.info("%s: %d change(s) saved; original in %s", item, len(done), backup.relative_to(ROOT))
    if args.dry_run:
        log.info("dry run: nothing written")


if __name__ == "__main__":
    main()
