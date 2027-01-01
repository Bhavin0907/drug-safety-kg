"""Phase 6, step 6.2: tools for writing the gold questions (docs/eval/question_guidelines.md).

  python -m src.eval.gold_tool status
      accepted / skipped / open rows per pool against the targets and section quotas
  python -m src.eval.gold_tool members "<phrase>" --qid <qid>
      candidate member drugs for a multi-step question: single-ingredient label drugs whose own label
      sentences contain the phrase (case-insensitive), in a seeded order fixed by the question id
      (config/eval.yaml gold.streams.member_order). The row's label drugs are left out. Every call is
      appended to data/processed/eval/member_calls.jsonl, and validate checks member_rank against it.
  python -m src.eval.gold_tool validate
      checks every decided row of every sheet; exits non-zero if anything must be fixed

Nothing here reads the graph: candidates come from label text, identifiers from the Phase 2 lookup
vocabularies (src.extract.annotation_lookup). Log: logs/eval_gold_tool.log.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import zlib
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging

log = get_logger("eval_gold_tool")
CONFIG = REPO_ROOT / "config" / "eval.yaml"
SHEETS = PROCESSED / "eval" / "gold_sheets"
CALLS = PROCESSED / "eval" / "member_calls.jsonl"
POOLS = ["seeds", "label_single", "label_multi", "ddi_single", "ddi_multi"]
TARGET_OF = {"label_single": "label_single", "label_multi": "label_multi", "ddi_single": "ddi_single",
             "ddi_multi": "ddi_multi"}
FAMILIES = {"interaction", "adverse_reaction", "contraindication", "mechanism"}
SKIPS = {"no_fact", "out_of_scope", "list_only", "unclear", "no_member", "quota"}
ID_RE = re.compile(r"^(rxcui:\d+|pt:.+|dc_concept:\d+|dc_target:\d+|dc_class:.+|dc_ddiclass:\d+|NONE)$")
OBJECT_KIND = {"interaction": ("rxcui:",), "adverse_reaction": ("pt:",), "contraindication": ("dc_concept:", "pt:"),
               "mechanism": ("dc_target:",)}
SECTION_ORDER = ["drug_interactions", "mechanism_of_action", "contraindications", "boxed_warning", "warnings",
                 "adverse_reactions"]


def cfg() -> dict:
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8"))


def sheet(pool: str) -> pd.DataFrame:
    return pd.read_csv(SHEETS / f"{pool}.csv", dtype=str, keep_default_na=False, encoding="utf-8-sig")


def norm(s: str) -> str:
    return re.sub(r"\s+", " ", s.strip().lower())


# ------------------------------------------------------------------------------------------- members
EXAMPLE_RE = re.compile(r"\b(?:e\.g\.|such as|including|for example|for instance)|\b(?:is|are) (?:a|an)\b", re.I)


def member_candidates(phrase: str, qid: str, exclude_rxcuis: set[str], exclude_label: str, k: int) -> list[dict]:
    """Label sentences from other labels that contain the phrase, in a seeded order fixed by the question id.
    Sentences with an example list ("e.g.", "such as", "including") or a description ("is a") come first,
    because they are the ones that name a member; the writer applies the rule in the guidelines, section 4."""
    p = pd.read_parquet(PROCESSED / "retrieval" / "passages.parquet",
                        columns=["passage_id", "spl_id", "section_group", "text", "ingredient_rxcuis",
                                 "ingredient_names"]).rename(columns={"passage_id": "sent_id"})
    hit = p[p.text.str.lower().str.replace(r"\s+", " ", regex=True).str.contains(re.escape(norm(phrase)))].copy()
    hit = hit[hit.spl_id != exclude_label]
    hit = hit[~hit.ingredient_rxcuis.map(lambda v: bool(set(map(str, v)) & exclude_rxcuis))]
    hit = hit.sort_values("sent_id").reset_index(drop=True)
    hit["names_member"] = hit.text.str.contains(EXAMPLE_RE)
    c = cfg()
    rng = np.random.default_rng(list(c["gold"]["streams"]["member_order"]) + [zlib.crc32(qid.encode())])
    hit["draw"] = rng.permutation(len(hit))
    hit = hit.sort_values(["names_member", "draw"], ascending=[False, True]).head(k)
    return [{"sent_id": r.sent_id, "label_drugs": "; ".join(map(str, r.ingredient_names)),
             "section_group": r.section_group, "text": r.text, "names_member": bool(r.names_member)}
            for r in hit.itertuples()]


def row_of(qid: str) -> pd.Series | None:
    for pool in POOLS:
        df = sheet(pool)
        m = df[df.qid == qid]
        if len(m):
            return m.iloc[0]
    return None


def cmd_members(phrase: str, qid: str) -> None:
    r = row_of(qid)
    if r is None:
        raise SystemExit(f"unknown qid {qid}")
    exclude = {x.strip() for x in r.get("label_rxcuis", "").split(";") if x.strip()}
    own_label = r.get("sent_id", "").split(":")[0]
    k = cfg()["gold"]["member_rule"]["max_candidates"]
    cands = member_candidates(phrase, qid, exclude, own_label, k)
    CALLS.parent.mkdir(parents=True, exist_ok=True)
    with CALLS.open("a", encoding="utf-8") as f:
        f.write(json.dumps({"qid": qid, "phrase": phrase, "at": datetime.now(timezone.utc).isoformat(),
                            "excluded_rxcuis": sorted(exclude), "excluded_label": own_label,
                            "candidates": [{"rank": i + 1, "sent_id": c["sent_id"]} for i, c in enumerate(cands)]})
                + "\n")
    print(f'{qid}: "{phrase}" - {len(cands)} sentence(s) from other labels '
          f'(the row\'s own label and label drugs excluded)')
    if not cands:
        print("  no other label sentence contains this phrase; try a shorter or more common wording")
    for i, c in enumerate(cands, 1):
        flag = "names a member?" if c["names_member"] else ""
        print(f"\n[{i}] {c['sent_id']}  [{c['section_group']}]  label: {c['label_drugs']}  {flag}\n    {c['text'][:500]}")
    print("\nGo down the list. At the FIRST sentence that names a member having the property (an example list:"
          "\ntake the first listed single drug not named in the source sentence; a description: the drug described),"
          "\nrecord member_rank (the [number]), member_text, member_id and second_sent_id (that sentence's id).")


# ------------------------------------------------------------------------------------------- validate
def vocab() -> set[str]:
    from src.extract import annotation_lookup as L
    return set(L.sheet().norm_id) | set(L.reactions().norm_id)


def last_calls() -> dict[tuple[str, str], dict]:
    out = {}
    if CALLS.exists():
        for line in CALLS.read_text(encoding="utf-8").splitlines():
            c = json.loads(line)
            out[(c["qid"], norm(c["phrase"]))] = c
    return out


def check_pool(pool: str, df: pd.DataFrame, c: dict, ids: set[str], calls: dict, sent_ids: set[str]) -> list[str]:
    errs = []
    g = c["gold"]
    dec = df.decision.str.strip().str.lower()
    # order rule: rows are taken in sheet order, so no undecided row may precede a decided one
    decided = dec != ""
    if decided.any():
        last = int(np.flatnonzero(decided.values)[-1])
        gaps = df.qid[: last + 1][~decided[: last + 1]].tolist()
        if gaps:
            errs.append(f"{pool}: undecided rows before the last decided row (take rows in order): {gaps[:10]}")
    bad = df[~dec.isin(["", "accept", "skip"])]
    errs += [f"{r.qid}: decision must be accept or skip, not {r.decision!r}" for r in bad.itertuples()]
    for r in df[dec == "skip"].itertuples():
        if r.skip_reason.strip() not in SKIPS:
            errs.append(f"{r.qid}: skip_reason must be one of {sorted(SKIPS)}")
    acc = df[dec == "accept"]
    for r in acc.itertuples():
        e = []
        step = r.step.strip().lower() or {"label_single": "single", "ddi_single": "single", "label_multi": "multi",
                                          "ddi_multi": "multi"}.get(pool, "")
        if pool in ("label_single", "ddi_single") and step != "single":
            e.append("step must be single in this pool")
        if pool in ("label_multi", "ddi_multi") and step != "multi":
            e.append("step must be multi in this pool")
        if step not in ("single", "multi"):
            e.append("step must be single or multi")
        if len(r.question.strip()) < 10 or not r.question.strip().endswith("?"):
            e.append("question missing or not ending in '?'")
        fam = r.family.strip()
        if fam not in FAMILIES:
            e.append(f"family must be one of {sorted(FAMILIES)}")
        for col in ("subject_id", "object_id"):
            v = getattr(r, col).strip()
            if not ID_RE.match(v):
                e.append(f"{col} {v!r}: bad format")
            elif v != "NONE" and v not in ids:
                e.append(f"{col} {v!r}: not in the lookup vocabularies")
        if not r.subject_id.startswith("rxcui:"):
            e.append("subject_id must be a drug (rxcui:)")
        if fam in OBJECT_KIND and r.object_id.strip() not in ("", "NONE") and \
                not r.object_id.strip().startswith(OBJECT_KIND[fam]):
            e.append(f"object_id of a {fam} question should start with {OBJECT_KIND[fam]}")
        if "NONE" in (r.subject_id.strip(), r.object_id.strip()) and not r.notes.strip():
            e.append("NONE needs the closest candidate in notes")
        if r.polarity.strip() not in ("affirmed", "negated"):
            e.append("polarity must be affirmed or negated")
        if step == "multi":
            call = calls.get((r.qid, norm(r.member_phrase)))
            if call is None:
                e.append("no members call logged for this qid and member_phrase")
            else:
                try:
                    rank = int(r.member_rank)
                    cand = call["candidates"][rank - 1]
                    if r.second_sent_id.strip() != cand["sent_id"]:
                        e.append(f"second_sent_id must be sentence [{rank}] of the logged call ({cand['sent_id']})")
                except (ValueError, IndexError):
                    e.append("member_rank must be a sentence number from the logged call")
            if r.second_sent_id.strip() not in sent_ids:
                e.append("second_sent_id is not a label passage id")
            if not r.member_id.strip().startswith("rxcui:"):
                e.append("member_id must be a drug (rxcui:)")
            if r.member_id.strip() not in (r.subject_id.strip(), r.object_id.strip()):
                e.append("the member must be the subject or the object of the question")
        errs += [f"{r.qid}: {x}" for x in e]
    # quotas
    gp = g.get(pool, {})
    if "per_group_quota" in gp:
        over = acc.section_group.value_counts()
        over = over[over > gp["per_group_quota"]]
        errs += [f"{pool}: {k} has {v} accepted, quota {gp['per_group_quota']}" for k, v in over.items()]
    qs = acc.question.str.strip().str.lower()
    errs += [f"{pool}: duplicate question {q!r}" for q in qs[qs.duplicated()].unique()]
    return errs


def cmd_validate() -> int:
    c = cfg()
    ids = vocab()
    calls = last_calls()
    # passage ids are the Phase 2 sentence ids (one passage per label sentence)
    sent_ids = set(pd.read_parquet(PROCESSED / "retrieval" / "passages.parquet", columns=["passage_id"]).passage_id)
    errs, warns = [], []
    allq = []
    for pool in POOLS:
        df = sheet(pool)
        errs += check_pool(pool, df, c, ids, calls, sent_ids)
        acc = df[df.decision.str.strip().str.lower() == "accept"]
        allq += acc.question.str.strip().str.lower().tolist()
        for r in acc.itertuples():   # copying warning: most question words taken from the sentence
            qw = set(re.findall(r"[a-z]{4,}", r.question.lower()))
            sw = set(re.findall(r"[a-z]{4,}", r.text.lower()))
            if qw and len(qw & sw) / len(qw) > 0.8:
                warns.append(f"{r.qid}: most question words come from the sentence; rephrase in your own words?")
    dup = pd.Series(allq)
    errs += [f"duplicate question across pools {q!r}" for q in dup[dup.duplicated()].unique()]
    for w in warns:
        print("warn ", w)
    for e in errs:
        print("ERROR", e)
    print(f"\n{len(errs)} error(s), {len(warns)} warning(s)")
    log.info("validate: %d errors, %d warnings", len(errs), len(warns))
    return 1 if errs else 0


def cmd_status() -> None:
    c = cfg()
    t = c["gold"]["targets"]
    acc_by_step = {"single": 0, "multi": 0}
    for pool in POOLS:
        df = sheet(pool)
        dec = df.decision.str.strip().str.lower()
        a, s = int((dec == "accept").sum()), int((dec == "skip").sum())
        tgt = f" / target {t[TARGET_OF[pool]]}" if pool in TARGET_OF else ""
        print(f"{pool:13s} accepted {a}{tgt}; skipped {s}; open {int((dec == '').sum())} of {len(df)}")
        if "section_group" in df and pool != "seeds":
            q = c["gold"][pool].get("per_group_quota")
            vc = df[dec == "accept"].section_group.value_counts().to_dict()
            if q:
                print("              by section (quota %d): %s" % (q, vc))
        if pool == "seeds":
            st = df[dec == "accept"].step.str.strip().str.lower().value_counts().to_dict()
            print(f"              seed questions by step: {st} (count toward label_single / label_multi)")
    sd = sheet("seeds")
    sdec = sd.decision.str.strip().str.lower() == "accept"
    st = sd[sdec].step.str.strip().str.lower()
    for pool, step in (("label_single", "single"), ("label_multi", "multi")):
        df = sheet(pool)
        n = int((df.decision.str.strip().str.lower() == "accept").sum()) + int((st == step).sum())
        print(f"label {step}-step total (with seeds): {n} / target {t[pool]}"
              + ("  -> target met: stop this pool" if n >= t[pool] else ""))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    sub.add_parser("validate")
    m = sub.add_parser("members")
    m.add_argument("phrase")
    m.add_argument("--qid", required=True)
    a = ap.parse_args()
    start_logging(log)
    if a.cmd == "members":
        cmd_members(a.phrase, a.qid)
    elif a.cmd == "validate":
        sys.exit(cmd_validate())
    else:
        cmd_status()


if __name__ == "__main__":
    main()
