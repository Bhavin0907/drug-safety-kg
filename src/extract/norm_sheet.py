"""Normalisation pass for the gold set (guidelines 7): a sheet out of Label Studio and back in.

Phase 2, annotation support. The second pass assigns every gold mention an identifier. It is
done in a spreadsheet rather than in Label Studio's per-mention text box, then written back,
so that the Label Studio export remains the single gold record.

  python -m src.extract.norm_sheet export
      reads the submitted annotations of the project and writes
      data/processed/annotation/norm_sheet.csv: one row per mention (the [LABEL DRUG]
      markers excluded), sorted by type and mention text so that repeated strings sit
      together. Columns to fill: norm_id, and norm_note (required when norm_id is NONE: the
      closest candidate). export fills no identifier. For the 50-sentence gold set the
      identifiers were then assigned by an LLM, without human verification
      (src/extract/norm_prefill.py, 2026-12-29; see phase-2.md).
      Identifiers already in the annotations are shown. Refuses to overwrite an existing
      sheet unless --force.

  python -m src.extract.norm_sheet import [--dry-run]
      checks every filled row (identifier format, type compatibility, identifier present in
      the lookup vocabularies, a note for NONE, the mention still at the same offsets in the
      annotation) and, only if every row passes, writes norm_id (and the note, as
      "norm: ...", appended to any existing note) into the annotations. Rows left blank
      are skipped, so the pass can be done in parts. Annotations are backed up first, and
      re-importing the same sheet changes nothing.

  python -m src.extract.norm_sheet fill
      copies each filled identifier (and its note) to the empty rows of the same mention
      text and type (case ignored), and records the source row in filled_from, so that each
      distinct string is looked up once. A row already filled is never overwritten; if the
      filled rows of one string disagree, its empty rows are left empty and listed. Close
      the sheet in Excel first. import applies the same fill in memory before its checks.

Several identifiers for one shared-words span (guidelines 4.7) are separated by "; ".
For a TARGET, the human entry is expected (guidelines 7): import warns, without stopping,
when a TARGET identifier has no Homo sapiens entry in the lookup sheet.
Save the sheet from Excel as "CSV UTF-8". Needs LABEL_STUDIO_PAT in .env.
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import re
from collections import Counter
from datetime import datetime
from pathlib import Path

from src.extract.accept_predictions import BACKUPS, ROOT, get, session

SHEET = ROOT / "data" / "processed" / "annotation" / "norm_sheet.csv"
PREFIX = len("[LABEL DRUG] ")
COLUMNS = ["item_id", "type", "mention", "norm_id", "norm_note", "filled_from", "lookup_command",
           "section", "sentence", "start", "end", "region_id", "annotation_id"]
ALLOWED = {  # mention type -> identifier prefixes (guidelines 7)
    "DRUG": ("rxcui:",),
    "DRUG_CLASS": ("dc_class:", "dc_ddiclass:"),
    "TARGET": ("dc_target:",),
    "REACTION": ("pt:",),
    "CONDITION": ("dc_concept:", "pt:"),
}
NORM_NOTE = re.compile(r"\s*\|?\s*norm: .*$", re.S)

log = logging.getLogger("norm_sheet")


def annotations(s, url, project):
    tasks = get(s, url, "/api/tasks/", project=project, page_size=1000)["tasks"]
    for t in sorted(tasks, key=lambda t: t["data"]["item_id"]):
        anns = [a for a in get(s, url, f"/api/tasks/{t['id']}/annotations/") if not a.get("was_cancelled")]
        if len(anns) != 1:
            raise SystemExit(f"{t['data']['item_id']}: expected one submitted annotation, found {len(anns)}")
        yield t, anns[0]


def per_region(result, field):
    return {r["id"]: r["value"]["text"][0] for r in result
            if r.get("from_name") == field and r.get("value", {}).get("text")}


def export(s, url, project, force):
    if SHEET.exists() and not force:
        raise SystemExit(f"{SHEET.name} exists; it may hold your work. Use --force to overwrite.")
    rows = []
    for t, a in annotations(s, url, project):
        text, norm, note = t["data"]["text"], per_region(a["result"], "norm_id"), per_region(a["result"], "note")
        for r in a["result"]:
            if r.get("type") != "labels" or r["value"]["labels"][0] == "LABEL_DRUG":
                continue
            v, typ = r["value"], r["value"]["labels"][0]
            old_note = note.get(r["id"], "")
            rows.append({
                "item_id": t["data"]["item_id"], "type": typ, "mention": v["text"],
                "norm_id": norm.get(r["id"], ""),
                "norm_note": old_note.split("norm: ", 1)[1] if "norm: " in old_note else "",
                "filled_from": "",
                "lookup_command": f'python -m src.extract.annotation_lookup search {typ} "{v["text"]}"',
                "section": t["data"]["header"], "sentence": text[PREFIX:],
                "start": v["start"], "end": v["end"], "region_id": r["id"], "annotation_id": a["id"]})
    rows.sort(key=lambda r: (r["type"], r["mention"].lower(), r["item_id"], r["start"]))
    SHEET.parent.mkdir(parents=True, exist_ok=True)
    with SHEET.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %s: %d mentions (%s); %d distinct (type, text); %d already normalised",
             SHEET, len(rows), dict(Counter(r["type"] for r in rows)),
             len({(r["type"], r["mention"].lower()) for r in rows}), sum(bool(r["norm_id"]) for r in rows))


def vocabularies():
    from src.extract.annotation_lookup import reactions, sheet

    sh = sheet()
    known = {k: set(v) for k, v in sh.groupby("type").norm_id}
    tg = sh[sh.type == "TARGET"]
    known["HUMAN_TARGET"] = set(tg[tg.detail.astype(str).str.contains("Homo sapiens")].norm_id)
    pts = {n.lower(): n for n in reactions().preferred_name}
    return known, pts


def propagate(rows: list[dict]) -> tuple[int, list[str]]:
    """Fill empty rows from filled rows with the same (type, mention text), case ignored.

    Never overwrites a filled row. Returns the number of rows filled and the strings left
    unfilled because their filled rows disagree."""
    groups: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        groups.setdefault((r["type"], r["mention"].strip().lower()), []).append(r)
    n, conflicts = 0, []
    for (typ, text), grp in groups.items():
        done = [r for r in grp if r["norm_id"].strip()]
        empty = [r for r in grp if not r["norm_id"].strip()]
        if not done or not empty:
            continue
        values = {(r["norm_id"].strip(), r["norm_note"].strip()) for r in done}
        if len(values) > 1:
            conflicts.append(f"{typ} {grp[0]['mention']!r}: filled rows disagree "
                             f"({' | '.join(sorted(v[0] + (f' [note: {v[1]}]' if v[1] else '') for v in values))}), "
                             f"{len(empty)} empty row(s) left")
            continue
        src = done[0]
        for r in empty:
            r["norm_id"], r["norm_note"] = src["norm_id"].strip(), src["norm_note"].strip()
            r["filled_from"] = f"{src['item_id']}:{src['start']}"
            n += 1
    return n, conflicts


def read_sheet() -> list[dict]:
    if not SHEET.exists():
        raise SystemExit(f"{SHEET.name} not found; run export first")
    try:
        rows = list(csv.DictReader(SHEET.open(encoding="utf-8-sig")))
    except UnicodeDecodeError:
        raise SystemExit("the sheet is not UTF-8; save it from Excel as 'CSV UTF-8'")
    for r in rows:
        r.setdefault("filled_from", "")
        r["filled_from"] = r["filled_from"] or ""
    return rows


def fill() -> None:
    rows = read_sheet()
    n, conflicts = propagate(rows)
    for c in conflicts:
        log.warning(c)
    fields = list(rows[0].keys()) if rows else COLUMNS
    try:
        with SHEET.open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
    except PermissionError:
        raise SystemExit(f"cannot write {SHEET.name}: close it in Excel and run fill again")
    log.info("filled %d repeat row(s); %d of %d rows now have norm_id",
             n, sum(bool(r["norm_id"].strip()) for r in rows), len(rows))


def check_row(row, known, pts) -> tuple[list[str], list[str]]:
    """Problems with one filled row, and the identifiers in their stored form."""
    typ, raw = row["type"], row["norm_id"].strip()
    ids = [x.strip() for x in raw.split(";") if x.strip()]
    errs, out = [], []
    if ids == ["NONE"]:
        if not row["norm_note"].strip():
            errs.append("NONE needs the closest candidate in norm_note (guidelines 7)")
        return errs, ids
    for x in ids:
        if x == "NONE":
            errs.append("NONE cannot be combined with identifiers")
        elif not x.startswith(ALLOWED[typ]):
            errs.append(f"{x}: a {typ} takes {' or '.join(ALLOWED[typ])}")
        elif x.startswith("pt:"):
            term = pts.get(x[3:].strip().lower())
            if term is None:
                errs.append(f"{x}: not a FAERS/SIDER preferred term")
            else:
                out.append("pt:" + term)
                continue
        else:
            vocab = "DRUG" if x.startswith("rxcui:") else typ
            if x not in known.get(vocab, set()):
                errs.append(f"{x}: not in the lookup vocabulary for {vocab}")
        out.append(x)
    return errs, out


def import_(s, url, project, dry_run):
    rows = read_sheet()
    n_rep, conflicts = propagate(rows)
    for c in conflicts:
        log.warning(c)
    if n_rep:
        log.info("%d empty repeat row(s) take the identifier of the same string (as `fill` would)", n_rep)
    known, pts = vocabularies()
    filled = [r for r in rows if r["norm_id"].strip()]
    for r in filled:
        for x in r["norm_id"].split(";"):
            x = x.strip()
            if x.startswith("dc_target:") and x in known.get("TARGET", set()) and x not in known["HUMAN_TARGET"]:
                log.warning("%s TARGET %r: %s has no Homo sapiens entry; use the human target unless the "
                            "sentence is about a non-human one (guidelines 7)", r["item_id"], r["mention"], x)
    errors, plan = [], {}
    for r in filled:
        errs, ids = check_row(r, known, pts)
        errors += [f"{r['item_id']} {r['type']} {r['mention']!r}: {e}" for e in errs]
        plan.setdefault(r["item_id"], []).append((r, "; ".join(ids)))
    if errors:
        for e in errors:
            log.error(e)
        raise SystemExit(f"{len(errors)} problem(s); nothing written")

    changes, backups = [], {}
    for t, a in annotations(s, url, project):
        item = t["data"]["item_id"]
        if item not in plan:
            continue
        res = [dict(r) for r in a["result"]]
        regions = {r["id"]: r["value"] for r in res if r.get("type") == "labels"}
        changed = False
        for row, norm in plan[item]:
            v = regions.get(row["region_id"])
            if v is None or (v["start"], v["end"], v["text"]) != (int(row["start"]), int(row["end"]), row["mention"]):
                raise SystemExit(f"{item} {row['mention']!r}: the mention changed since export; "
                                 "re-export (with --force after saving your identifiers elsewhere)")
            span = {"start": v["start"], "end": v["end"], "text": v["text"]}
            for field, value in (("norm_id", norm), ("note", None)):
                cur = next((r for r in res if r.get("id") == row["region_id"] and r.get("from_name") == field), None)
                if field == "note":
                    old = NORM_NOTE.sub("", cur["value"]["text"][0]) if cur else ""
                    extra = row["norm_note"].strip()
                    value = (f"{old} | norm: {extra}" if old else f"norm: {extra}") if extra else old
                    if not value and cur is None:
                        continue
                if cur is None:
                    res.append({"id": row["region_id"], "from_name": field, "to_name": "text",
                                "type": "textarea", "origin": "manual", "value": {**span, "text": [value]}})
                    changed = True
                elif cur["value"].get("text") != [value]:
                    cur["value"] = {**span, "text": [value]}
                    changed = True
        if changed:
            backups[item] = a
            changes.append((item, a["id"], res, len(plan[item])))

    log.info("sheet: %d mentions, %d filled (%s); %d annotation(s) to update",
             len(rows), len(filled), dict(Counter(r["type"] for r in filled)), len(changes))
    if dry_run or not changes:
        log.info("dry run: nothing written" if dry_run else "nothing to do")
        return
    BACKUPS.mkdir(parents=True, exist_ok=True)
    backup = BACKUPS / f"norm_import_{datetime.now().strftime('%Y%m%dT%H%M%S')}.json"
    backup.write_text(json.dumps(backups, ensure_ascii=False, indent=1), encoding="utf-8")
    log.info("backed up %d annotation(s) to %s", len(backups), backup.relative_to(ROOT))
    for item, aid, res, n in changes:
        r = s.patch(f"{url}/api/annotations/{aid}/", json={"result": res}, timeout=30)
        if r.status_code >= 400:
            raise SystemExit(f"{item}: {r.status_code} {r.text[:300]} (backup {backup.name})")
        log.info("%s: norm_id written for %d mention(s)", item, n)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("command", choices=["export", "fill", "import"])
    ap.add_argument("--project", type=int, default=1)
    ap.add_argument("--force", action="store_true", help="export: overwrite an existing sheet")
    ap.add_argument("--dry-run", action="store_true", help="import: check only")
    ap.add_argument("--sheet", help="use another sheet path (for testing)")
    args = ap.parse_args()
    if args.sheet:
        global SHEET
        SHEET = Path(args.sheet).resolve()
    if args.command == "fill":
        fill()
        return
    s, url = session()
    if args.command == "export":
        export(s, url, args.project, args.force)
    else:
        import_(s, url, args.project, args.dry_run)


if __name__ == "__main__":
    main()
