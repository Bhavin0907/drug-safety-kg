"""LLM assignment of the gold normalisation identifiers, without human verification.

Phase 2, annotation support (gold-set normalisation, guidelines 7). Every distinct
(type, mention) string of norm_sheet.csv gets a *suggested* identifier, chosen by an LLM
(Claude) with the annotation_lookup tool and stored in data/processed/annotation/
norm_decisions.json. The suggestions go into separate columns; norm_id is untouched until a
promote copies them in.

  python -m src.extract.norm_prefill suggest
      resolves each decision against annotation_lookup.search: for every chosen identifier
      the lookup rank, score and match kind, and the wording that produced it (the mention
      itself first, then the decision's alternative queries). Adds the flag 'close' where
      the two top candidates of that lookup have different names and scores within
      CLOSE points. Writes norm_suggestions.json and the columns norm_id_suggested,
      suggested_rank, suggested_score, suggested_query, suggested_flag, suggested_note to
      the sheet (backed up first). Every suggestion must pass norm_sheet.check_row.

  python -m src.extract.norm_prefill promote
      copies every suggestion into norm_id and norm_note (filled_from = llm_prefill),
      never overwriting a filled norm_id. Then run norm_sheet import.

No human verification of the suggestions was performed. A blind 30-string human check was
planned (2026-12-29) but abandoned before any string was filled, so the identifiers have no
measured accuracy and no independent reference (phase-2.md).
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import shutil
from datetime import datetime

from src.extract.accept_predictions import BACKUPS, ROOT
from src.extract.norm_sheet import SHEET, check_row, read_sheet, vocabularies

ANN = ROOT / "data" / "processed" / "annotation"
DECISIONS = ANN / "norm_decisions.json"
SUGGESTIONS = ANN / "norm_suggestions.json"
CLOSE = 3  # score points between the two top candidates that count as close
K = 30  # lookup depth searched for a chosen identifier
SUGGESTED = ["norm_id_suggested", "suggested_rank", "suggested_score", "suggested_query",
             "suggested_flag", "suggested_note"]

log = logging.getLogger("norm_prefill")


def key(typ: str, mention: str) -> str:
    return f"{typ}|{mention.strip().lower()}"


def strings(rows: list[dict]) -> dict[str, dict]:
    """First sheet row of each distinct (type, mention) string, in sheet order."""
    out: dict[str, dict] = {}
    for r in rows:
        out.setdefault(key(r["type"], r["mention"]), r)
    return out


def write_csv(path, rows, fields):
    try:
        with path.open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    except PermissionError:
        raise SystemExit(f"cannot write {path.name}: close it in Excel and run again")


def backup_sheet(tag: str) -> None:
    BACKUPS.mkdir(parents=True, exist_ok=True)
    dest = BACKUPS / f"norm_sheet_{tag}_{datetime.now():%Y%m%d_%H%M%S}.csv"
    shutil.copy2(SHEET, dest)
    log.info("backed up the sheet to %s", dest.relative_to(ROOT))


def canonical(typ: str, raw: str, note: str, known, pts) -> tuple[tuple[str, ...], list[str]]:
    errs, ids = check_row({"type": typ, "norm_id": raw, "norm_note": note}, known, pts)
    return tuple(sorted(x.lower() for x in ids)), errs


def resolve(kind: str, mention: str, nid: str, queries: list[str]):
    from src.extract.annotation_lookup import search

    for q in [mention, *queries]:
        res = search(kind, q, k=K).reset_index(drop=True)
        hit = res.index[res.norm_id.str.lower() == nid.lower()]
        if len(hit):
            i = int(hit[0])
            top = res.head(2)
            close = (len(top) == 2 and abs(float(top.score[0]) - float(top.score[1])) <= CLOSE
                     and str(top.preferred_name[0]).lower() != str(top.preferred_name[1]).lower())
            return {"norm_id": res.norm_id[i], "rank": i + 1, "score": int(res.score[i]),
                    "how": res.how[i], "query": q, "close": bool(close)}
    raise SystemExit(f"{kind} {mention!r}: {nid} not in the top {K} of any of its queries")


def suggest() -> None:
    from src.extract.annotation_lookup import search

    rows = read_sheet()
    by_key = strings(rows)
    decisions = {k: v for k, v in json.loads(DECISIONS.read_text(encoding="utf-8")).items()
                 if not k.startswith("_")}
    missing, extra = set(by_key) - set(decisions), set(decisions) - set(by_key)
    if missing or extra:
        raise SystemExit(f"decisions do not match the sheet: missing {sorted(missing)}, "
                         f"extra {sorted(extra)}")
    known, pts = vocabularies()
    out = {}
    for k, r in by_key.items():
        d, typ, mention = decisions[k], r["type"], r["mention"]
        flags = [d["flag"]] if d.get("flag") else []
        if d["ids"] == ["NONE"]:
            top = search(typ, mention, k=2).reset_index(drop=True)
            parts, rank, score, query = [], "", int(top.score[0]) if len(top) else "", mention
            ids = ["NONE"]
        else:
            parts = [resolve(typ, mention, nid, d.get("queries", [])) for nid in d["ids"]]
            ids = [p["norm_id"] for p in parts]
            rank = "; ".join(str(p["rank"]) for p in parts)
            score = "; ".join(str(p["score"]) for p in parts)
            query = "; ".join(p["query"] for p in parts)
            if any(p["close"] for p in parts):
                flags.append("close")
        raw = "; ".join(("pt:" + x[3:]) if x.startswith("pt:") else x for x in ids)
        _, errs = canonical(typ, raw, d.get("note", ""), known, pts)
        if errs:
            raise SystemExit(f"{typ} {mention!r}: suggestion {raw} fails the sheet checks: {errs}")
        out[k] = {"type": typ, "mention": mention, "norm_id_suggested": raw,
                  "suggested_rank": rank, "suggested_score": score, "suggested_query": query,
                  "suggested_flag": ", ".join(flags), "suggested_note": d.get("note", ""),
                  "lookups": parts}
    SUGGESTIONS.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    backup_sheet("before_suggest")
    for r in rows:
        r.update({c: out[key(r["type"], r["mention"])][c] for c in SUGGESTED})
    fields = [c for c in rows[0] if c not in SUGGESTED]
    fields = fields[:fields.index("norm_note") + 1] + SUGGESTED + fields[fields.index("norm_note") + 1:]
    write_csv(SHEET, rows, fields)
    v = list(out.values())
    log.info("suggested %d strings (%d rows): %d NONE, %d flagged (%d close, %d unsure), "
             "%d at lookup rank 1 of the mention itself",
             len(v), len(rows), sum(x["norm_id_suggested"] == "NONE" for x in v),
             sum(bool(x["suggested_flag"]) for x in v),
             sum("close" in x["suggested_flag"] for x in v),
             sum("unsure" in x["suggested_flag"] for x in v),
             sum(bool(x["lookups"]) and all(p["rank"] == 1 and p["query"] == x["mention"]
                                            for p in x["lookups"]) for x in v))


def promote() -> None:
    sugg = json.loads(SUGGESTIONS.read_text(encoding="utf-8"))
    rows = read_sheet()
    backup_sheet("before_promote")
    n = {"llm_prefill": 0, "kept": 0}
    for r in rows:
        k = key(r["type"], r["mention"])
        if r["norm_id"].strip() and r["filled_from"] != "llm_prefill_unverified":
            n["kept"] += 1
            continue
        r["norm_id"], r["norm_note"] = sugg[k]["norm_id_suggested"], sugg[k]["suggested_note"]
        r["filled_from"] = "llm_prefill"
        n["llm_prefill"] += 1
    write_csv(SHEET, rows, list(rows[0].keys()))
    log.info("promoted %d strings: %s rows", len({key(r["type"], r["mention"]) for r in rows}), n)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("suggest")
    sub.add_parser("promote")
    a = ap.parse_args()
    if a.cmd == "suggest":
        suggest()
    else:
        promote()

if __name__ == "__main__":
    main()
