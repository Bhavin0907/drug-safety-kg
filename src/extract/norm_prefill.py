"""LLM pre-fill of the gold normalisation sheet, checked against a blind human sample.

Phase 2, annotation support (gold-set normalisation, guidelines 7). Every distinct
(type, mention) string of norm_sheet.csv gets a *suggested* identifier, chosen by an LLM
(Claude) with the annotation_lookup tool and stored in data/processed/annotation/
norm_decisions.json. The suggestions go into separate columns; norm_id is untouched until a
human-filled random sample has measured how often they are wrong.

  python -m src.extract.norm_prefill suggest
      resolves each decision against annotation_lookup.search: for every chosen identifier
      the lookup rank, score and match kind, and the wording that produced it (the mention
      itself first, then the decision's alternative queries). Adds the flag 'close' where
      the two top candidates of that lookup have different names and scores within
      CLOSE points. Writes norm_suggestions.json and the columns norm_id_suggested,
      suggested_rank, suggested_score, suggested_query, suggested_flag, suggested_note to
      the sheet (backed up first). Every suggestion must pass norm_sheet.check_row.

  python -m src.extract.norm_prefill sample [--n 30] [--seed 13] [--force]
      draws n distinct strings at random (drawn from the sorted list of strings, so the
      draw does not depend on the suggestions) and writes norm_check.csv for the human:
      mention, type, sentence and lookup command, with empty norm_id and norm_note. The
      suggestions are not in it.

  python -m src.extract.norm_prefill compare
      once norm_check.csv is filled: agreement between human and suggestion per string
      (identifier sets compared without regard to order; PT case ignored), with a Wilson
      95% interval, split by flagged and unflagged, and the disagreements. Writes
      norm_compare.json.

  python -m src.extract.norm_prefill promote
      only if the number of agreeing strings reaches the cut-off registered in
      norm_check_draw.json before compare was run (min_agree of min_agree_of: 27 of 30,
      set 2026-12-29). The cut-off is not a command-line option, so it cannot be moved
      after the result is seen. Writes
      norm_id and norm_note into the sheet, from the human answer for sampled strings and
      from the suggestion for the rest, with filled_from = human_check or llm_prefill.
      Never overwrites a filled norm_id. Then run norm_sheet import.
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import math
import random
import shutil
from datetime import datetime

from src.extract.accept_predictions import BACKUPS, ROOT
from src.extract.norm_sheet import SHEET, check_row, read_sheet, vocabularies

ANN = ROOT / "data" / "processed" / "annotation"
DECISIONS = ANN / "norm_decisions.json"
SUGGESTIONS = ANN / "norm_suggestions.json"
CHECK = ANN / "norm_check.csv"
COMPARE = ANN / "norm_compare.json"
CLOSE = 3  # score points between the two top candidates that count as close
K = 30  # lookup depth searched for a chosen identifier
SUGGESTED = ["norm_id_suggested", "suggested_rank", "suggested_score", "suggested_query",
             "suggested_flag", "suggested_note"]
CHECK_COLUMNS = ["check_id", "type", "mention", "norm_id", "norm_note", "lookup_command",
                 "item_id", "section", "sentence"]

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


def sample(n: int, seed: int, force: bool) -> None:
    if CHECK.exists() and not force:
        raise SystemExit(f"{CHECK.name} exists; it may hold the human answers. Use --force to redraw")
    by_key = strings(read_sheet())
    keys = sorted(by_key)
    picked = sorted(random.Random(seed).sample(keys, n))
    out = []
    for i, k in enumerate(picked, 1):
        r = by_key[k]
        out.append({"check_id": f"C{i:02d}", "type": r["type"], "mention": r["mention"],
                    "norm_id": "", "norm_note": "", "lookup_command": r["lookup_command"],
                    "item_id": r["item_id"], "section": r["section"], "sentence": r["sentence"]})
    write_csv(CHECK, out, CHECK_COLUMNS)
    old = ANN / "norm_check_draw.json"
    if old.exists() and "min_agree" in json.loads(old.read_text(encoding="utf-8")):
        raise SystemExit("a cut-off is registered for the current draw; redrawing would void it")
    meta = {"n": n, "seed": seed, "population": len(keys), "unit": "distinct (type, mention) string",
            "drawn_at": datetime.now().isoformat(timespec="seconds"), "keys": picked}
    (ANN / "norm_check_draw.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1),
                                              encoding="utf-8")
    log.info("wrote %s: %d of %d strings (seed %d); by type %s", CHECK.name, n, len(keys), seed,
             {t: sum(k.startswith(t + "|") for k in picked)
              for t in sorted({k.split("|")[0] for k in picked})})


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (round(c - h, 3), round(c + h, 3))


def compare() -> None:
    sugg = json.loads(SUGGESTIONS.read_text(encoding="utf-8"))
    check = list(csv.DictReader(CHECK.open(encoding="utf-8-sig")))
    known, pts = vocabularies()
    problems, recs = [], []
    for r in check:
        k = key(r["type"], r["mention"])
        if not r["norm_id"].strip():
            problems.append(f"{r['check_id']} {r['mention']!r}: norm_id is empty")
            continue
        human, errs = canonical(r["type"], r["norm_id"], r["norm_note"], known, pts)
        problems += [f"{r['check_id']} {r['mention']!r}: {e}" for e in errs]
        s = sugg[k]
        llm, _ = canonical(r["type"], s["norm_id_suggested"], s["suggested_note"], known, pts)
        recs.append({"check_id": r["check_id"], "type": r["type"], "mention": r["mention"],
                     "human": r["norm_id"].strip(), "human_note": r["norm_note"].strip(),
                     "suggested": s["norm_id_suggested"], "suggested_note": s["suggested_note"],
                     "flag": s["suggested_flag"], "agree": human == llm})
    if problems:
        for p in problems:
            log.error(p)
        raise SystemExit("fix the check sheet first; nothing compared")

    def summary(sub):
        k = sum(x["agree"] for x in sub)
        return {"n": len(sub), "agree": k, "rate": round(k / len(sub), 3) if sub else None,
                "wilson95": wilson(k, len(sub))}

    res = {"overall": summary(recs),
           "flagged": summary([x for x in recs if x["flag"]]),
           "unflagged": summary([x for x in recs if not x["flag"]]),
           "by_type": {t: summary([x for x in recs if x["type"] == t])
                       for t in sorted({x["type"] for x in recs})},
           "disagreements": [x for x in recs if not x["agree"]], "records": recs}
    COMPARE.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    o = res["overall"]
    log.info("agreement %d/%d = %.3f (Wilson 95%% %s); flagged %s, unflagged %s",
             o["agree"], o["n"], o["rate"], o["wilson95"], res["flagged"], res["unflagged"])
    for x in res["disagreements"]:
        log.info("  %s %s %r: human %s | suggested %s", x["check_id"], x["type"], x["mention"],
                 x["human"], x["suggested"])


def promote() -> None:
    draw = json.loads((ANN / "norm_check_draw.json").read_text(encoding="utf-8"))
    if "min_agree" not in draw:
        raise SystemExit("no cut-off registered in norm_check_draw.json")
    res = json.loads(COMPARE.read_text(encoding="utf-8"))
    o, need = res["overall"], draw["min_agree"]
    if o["n"] != draw["min_agree_of"]:
        raise SystemExit(f"compared {o['n']} strings, but the cut-off is for {draw['min_agree_of']}")
    if o["agree"] < need:
        raise SystemExit(f"agreement {o['agree']}/{o['n']} is below the registered cut-off "
                         f"{need}/{draw['min_agree_of']}: normalise all strings by hand")
    sugg = json.loads(SUGGESTIONS.read_text(encoding="utf-8"))
    human = {key(r["type"], r["mention"]): r
             for r in csv.DictReader(CHECK.open(encoding="utf-8-sig"))}
    rows = read_sheet()
    backup_sheet("before_promote")
    n = {"human_check": 0, "llm_prefill": 0, "kept": 0}
    for r in rows:
        if r["norm_id"].strip():
            n["kept"] += 1
            continue
        k = key(r["type"], r["mention"])
        if k in human:
            r["norm_id"], r["norm_note"] = human[k]["norm_id"].strip(), human[k]["norm_note"].strip()
            r["filled_from"] = "human_check"
        else:
            r["norm_id"], r["norm_note"] = sugg[k]["norm_id_suggested"], sugg[k]["suggested_note"]
            r["filled_from"] = "llm_prefill"
        n[r["filled_from"]] += 1
    write_csv(SHEET, rows, list(rows[0].keys()))
    log.info("promoted (agreement %d/%d, cut-off %d): %s rows", o["agree"], o["n"], need, n)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("suggest")
    sp = sub.add_parser("sample")
    sp.add_argument("--n", type=int, default=30)
    sp.add_argument("--seed", type=int, default=13)
    sp.add_argument("--force", action="store_true")
    sub.add_parser("compare")
    sub.add_parser("promote")
    a = ap.parse_args()
    if a.cmd == "suggest":
        suggest()
    elif a.cmd == "sample":
        sample(a.n, a.seed, a.force)
    elif a.cmd == "compare":
        compare()
    else:
        promote()


if __name__ == "__main__":
    main()
