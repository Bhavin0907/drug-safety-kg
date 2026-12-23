"""Phase 2, step 2.3b: mention detection in label units (dictionary longest match + scispaCy spans).

Dictionary pass. Each unit (sentences and subsection headings from label_sentences; section titles
skipped) is cut into tokens: runs of letters/digits, and single punctuation characters, so a match
always starts and ends on a word boundary ("ALT" never matches inside "ALTERNATIVE") while
punctuated names still match ("P-gp", "5-lipoxygenase"). Trademark signs are not tokens. A
candidate's key is built from its tokens exactly as norm_key() builds dictionary keys (lower case,
dashes and quotes unified, any whitespace -> one space, ® ™ © dropped), so candidate and dictionary
keys compare directly. Scanning left to right, the longest candidate whose key is in any of the six
dictionaries (dictionaries.load_all(), precedence rule applied) is taken, and scanning resumes after
it; a prefix set stops extending a candidate as soon as no dictionary key starts with it. An entry's
case rule must hold for the text as written: "capitalised" entries (brand names) need at least one
upper-case letter, "exact" entries (gene symbols, transporter aliases) need the exact spelling. A span
found in several dictionaries gives one row per entity type (e.g. CONDITION and REACTION for
"hypertension"); the type is settled from section and context in later steps.

NER pass. src/extract/ner_spans.py (run in .venv-ner) wrote scispaCy BC5CDR spans to ner_spans.parquet.
CHEMICAL is compatible with DRUG, DRUG_CLASS and TARGET; DISEASE with REACTION and CONDITION. A
dictionary span overlapping a compatible NER span in the same unit gets detected_by = "both" (ner_*
columns describe the NER span; exact_boundary says whether the spans coincide), otherwise
"dictionary". NER spans overlapping no compatible dictionary span become rows with detected_by = "ner",
no identifier and entity_type empty (normalised in step 2.4).

Every row carries the label provenance (set_id, spl_id, version, effective_time = source_date, label
ingredients, PLR and combination flags), the location (section, subsection, unit flags for highlights,
tables and repeats, char_start/char_end into the stored section text, span_start/span_end into the
unit, in_xref for spans inside a cross-reference), the match (entity_type, norm_ids, norm_name,
dict_sources, variant_rules, match_case, n_types_for_span) and extractor_version (git commit).

Outputs (data/processed/): label_mentions; ner_only_review.csv (NER-only strings by frequency, with one
example each, for reviewing what the dictionaries miss). Log: logs/mentions.log (progress every 100
labels; per-type counts; dictionary/NER agreement; NER-only samples).
"""
from __future__ import annotations

import re
import subprocess
import unicodedata
from collections import defaultdict

import pandas as pd

from src.extract.dictionaries import load_all
from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging

log = get_logger("mentions")
SEED = 42
TOKEN = re.compile(r"[^\W_]+|[^\w\s®™©]|_")
_DASH = re.compile(r"[‐‑‒–—―−]")
_QUOTE = re.compile(r"[‘’′`^]")
COMPAT = {"CHEMICAL": {"DRUG", "DRUG_CLASS", "TARGET"}, "DISEASE": {"REACTION", "CONDITION"}}
TYPE_OF = {"drugs": "DRUG", "classes": "DRUG_CLASS", "targets": "TARGET", "conditions": "CONDITION",
           "condition_pts": "CONDITION", "reactions": "REACTION"}


def tok_norm(t: str) -> str:
    return _QUOTE.sub("'", _DASH.sub("-", unicodedata.normalize("NFKC", t))).lower()


def tokens(text: str) -> list[tuple[int, int, str]]:
    return [(m.start(), m.end(), tok_norm(m.group())) for m in TOKEN.finditer(text)]


def joiner(gap: str) -> str:
    return " " if any(c.isspace() for c in gap) else ""


class Matcher:
    def __init__(self, dicts: dict[str, pd.DataFrame]):
        self.entries: dict[str, list[dict]] = defaultdict(list)
        for name, d in dicts.items():
            for r in d.itertuples(index=False):
                self.entries[r.key].append({
                    "entity_type": TYPE_OF[name], "norm_ids": list(r.norm_ids), "norm_name": r.norm_name,
                    "dict_sources": list(r.sources), "variant_rules": list(r.variant_rules),
                    "match_case": r.match_case, "surface": r.surface, "dictionary": name})
        self.prefixes: set[str] = set()
        for k in self.entries:
            toks = tokens(k)
            cur = ""
            for i, (s, e, t) in enumerate(toks):
                cur += (joiner(k[toks[i - 1][1]:s]) if i else "") + t
                self.prefixes.add(cur)

    @staticmethod
    def case_ok(entry: dict, written: str) -> bool:
        if entry["match_case"] == "capitalised":
            return written != written.lower()
        if entry["match_case"] == "exact":
            return written == entry["surface"]
        return True

    def find(self, text: str) -> list[tuple[int, int, list[dict]]]:
        toks = tokens(text)
        out, i = [], 0
        while i < len(toks):
            best, cur, j = None, "", i
            while j < len(toks):
                cur += (joiner(text[toks[j - 1][1]:toks[j][0]]) if j > i else "") + toks[j][2]
                if cur not in self.prefixes:
                    break
                if cur in self.entries:
                    s, e = toks[i][0], toks[j][1]
                    written = re.sub(r"\s+", " ", re.sub(r"[®™©]", "", text[s:e]))
                    ok = [x for x in self.entries[cur] if self.case_ok(x, written)]
                    if ok:
                        best = (s, e, ok, j)
                j += 1
            if best:
                out.append(best[:3])
                i = best[3] + 1
            else:
                i += 1
        return out


def git_version() -> str:
    def run(*a):
        return subprocess.run(["git", *a], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    v = run("rev-parse", "--short", "HEAD")
    return v + ("-dirty" if run("status", "--porcelain", "--", "src") else "")


def overlap(a0, a1, b0, b1) -> bool:
    return a0 < b1 and b0 < a1


def main() -> None:
    start_logging(log)
    version = git_version()
    dicts = load_all()
    m = Matcher(dicts)
    log.info("matcher: %d keys, %d prefixes; extractor_version %s", len(m.entries), len(m.prefixes), version)

    u = pd.read_parquet(PROCESSED / "label_sentences.parquet")
    u = u[u.kind.isin(["sentence", "heading"])].reset_index(drop=True)
    ner = pd.read_parquet(PROCESSED / "ner_spans.parquet")
    ner_by = {k: g for k, g in ner.groupby("sent_id")}
    meta = ["sent_id", "spl_id", "set_id", "version", "effective_time", "is_plr", "is_combination",
            "ingredient_rxcuis", "ingredient_names", "section", "section_group", "kind", "subsection_num",
            "subsection_title", "is_highlights", "in_table", "table_like", "dup_of"]
    labels = u.spl_id.nunique()
    rows = []
    for li, (spl, g) in enumerate(u.groupby("spl_id", sort=True), 1):
        for r in g.itertuples(index=False):
            xr = list(zip(r.xref_starts, r.xref_ends))
            dspans = m.find(r.text)
            nsp = ner_by.get(r.sent_id)
            nsp = [] if nsp is None else list(nsp[["span_start", "span_end", "text", "ner_label"]]
                                               .itertuples(index=False, name=None))
            base = {c: getattr(r, c) for c in meta}
            used = set()
            for s, e, ents in dspans:
                types = sorted({x["entity_type"] for x in ents})
                for t in types:
                    hit = [(k, n) for k, n in enumerate(nsp) if overlap(s, e, n[0], n[1])
                           and t in COMPAT[n[3]]]
                    for k, _ in hit:
                        used.add(k)
                    n = hit[0][1] if hit else None
                    first = next(x for x in ents if x["entity_type"] == t)
                    same = [x for x in ents if x["entity_type"] == t]
                    rows.append({**base, "span_start": s, "span_end": e, "char_start": r.char_start + s,
                                 "char_end": r.char_start + e, "text": r.text[s:e], "entity_type": t,
                                 "norm_ids": sorted({i for x in same for i in x["norm_ids"]}),
                                 "norm_name": first["norm_name"],
                                 "dict_sources": sorted({i for x in same for i in x["dict_sources"]}),
                                 "variant_rules": sorted({i for x in same for i in x["variant_rules"]}),
                                 "match_case": first["match_case"], "n_types_for_span": len(types),
                                 "detected_by": "both" if n else "dictionary",
                                 "ner_label": n[3] if n else None, "ner_start": n[0] if n else None,
                                 "ner_end": n[1] if n else None, "ner_text": n[2] if n else None,
                                 "exact_boundary": bool(n and n[0] == s and n[1] == e),
                                 "in_xref": any(overlap(s, e, a, b) for a, b in xr)})
            for k, (s, e, txt, lab) in enumerate(nsp):
                if k in used:
                    continue
                other = any(overlap(s, e, a, b) for a, b, _ in dspans)
                rows.append({**base, "span_start": s, "span_end": e, "char_start": r.char_start + s,
                             "char_end": r.char_start + e, "text": txt, "entity_type": None, "norm_ids": [],
                             "norm_name": None, "dict_sources": [], "variant_rules": [], "match_case": None,
                             "n_types_for_span": 0, "detected_by": "ner", "ner_label": lab, "ner_start": s,
                             "ner_end": e, "ner_text": txt, "exact_boundary": False,
                             "overlaps_other_type": other,
                             "in_xref": any(overlap(s, e, a, b) for a, b in xr)})
        if li % 100 == 0 or li == labels:
            log.info("labels: %d / %d processed; %d mention rows so far", li, labels, len(rows))

    M = pd.DataFrame(rows)
    M["overlaps_other_type"] = M.overlaps_other_type.fillna(False).astype(bool)
    M = M.assign(source="FDA label (openFDA)", source_date=M.effective_time, source_ref=M.set_id,
                 extractor_version=version)
    M.insert(0, "mention_id", M.sent_id + ":" + M.span_start.astype(str) + "-" + M.span_end.astype(str)
             + ":" + M.entity_type.fillna(M.ner_label))
    if not M.mention_id.is_unique:
        raise SystemExit("duplicate mention ids")
    chk = M.merge(u[["sent_id", "text"]].rename(columns={"text": "unit"}), on="sent_id")
    bad = sum(t != s[a:b] for t, s, a, b in zip(chk.text, chk.unit, chk.span_start, chk.span_end))
    if bad:
        raise SystemExit(f"{bad} mention spans do not match their unit text")
    M.to_parquet(PROCESSED / "label_mentions.parquet", index=False)
    log.info("wrote label_mentions: %d rows; offsets checked, 0 mismatches", len(M))
    report(M, u)


def report(M: pd.DataFrame, u: pd.DataFrame) -> None:
    clean = ~M.is_highlights & ~M.in_table & ~M.table_like & M.dup_of.isna() & (M.kind == "sentence")
    log.info("units scanned: %d (%s); rows by detected_by: %s", len(u), u.kind.value_counts().to_dict(),
             M.detected_by.value_counts().to_dict())
    d = M[M.detected_by != "ner"]
    for name, part in [("all units", d), ("clean sentences", d[clean[d.index]])]:
        log.info("dictionary mentions (%s) by type: %s", name, part.entity_type.value_counts().to_dict())
    spans = d.drop_duplicates(["sent_id", "span_start", "span_end"])
    log.info("dictionary spans: %d; with several types %d (%s)", len(spans), int((spans.n_types_for_span > 1).sum()),
             d[d.n_types_for_span > 1].groupby("sent_id").entity_type.agg(lambda s: "+".join(sorted(set(s))))
             .value_counts().head(5).to_dict())
    for t, part in d.groupby("entity_type"):
        ids = part.norm_ids.explode()
        log.info("  %s: %d mentions, %d distinct strings, %d identifiers; several identifiers %d; "
                 "in cross-references %d; top strings %s", t, len(part), part.text.str.lower().nunique(),
                 ids.nunique(), int((part.norm_ids.map(len) > 1).sum()), int(part.in_xref.sum()),
                 part.text.str.lower().value_counts().head(12).to_dict())
    log.info("dictionary mentions by section and type (clean sentences): %s",
             d[clean[d.index]].groupby(["section_group", "entity_type"]).size().unstack(fill_value=0)
             .to_dict("index"))

    # agreement, on clean sentences, at span level within each compatible group
    C = M[clean]
    for lab, types in COMPAT.items():
        dict_spans = C[C.entity_type.isin(types)].drop_duplicates(["sent_id", "span_start", "span_end"])
        both = dict_spans[dict_spans.detected_by == "both"]
        ner_all = C[(C.ner_label == lab)].drop_duplicates(["sent_id", "ner_start", "ner_end"])
        ner_only = ner_all[ner_all.detected_by == "ner"]
        n_ner = len(ner_all)
        log.info("agreement %s vs %s (clean sentences): dictionary spans %d, of which found by NER %d (%.1f%%; "
                 "same boundaries %d); NER spans %d, of which overlapping a dictionary span %d (%.1f%%); "
                 "NER-only %d (overlapping a dictionary span of another type %d); both / union %.1f%%",
                 lab, "/".join(sorted(types)), len(dict_spans), len(both), 100 * len(both) / max(len(dict_spans), 1),
                 int(both.exact_boundary.sum()), n_ner, n_ner - len(ner_only),
                 100 * (n_ner - len(ner_only)) / max(n_ner, 1), len(ner_only), int(ner_only.overlaps_other_type.sum()),
                 100 * len(both) / max(len(dict_spans) + len(ner_only), 1))

    # what the dictionaries miss
    N = M[(M.detected_by == "ner") & clean]
    rev = (N.assign(key=N.text.str.lower()).groupby(["ner_label", "key"])
           .agg(n=("key", "size"), labels=("spl_id", "nunique"), example_sent=("sent_id", "first"))
           .reset_index().sort_values(["ner_label", "n"], ascending=[True, False]))
    ex = u.set_index("sent_id").text
    rev["example"] = rev.example_sent.map(ex)
    rev.to_csv(PROCESSED / "ner_only_review.csv", index=False, encoding="utf-8")
    for lab, part in rev.groupby("ner_label"):
        log.info("NER-only %s (clean sentences): %d spans, %d distinct strings; most frequent: %s", lab,
                 int(part.n.sum()), len(part), dict(zip(part.key.head(25), part.n.head(25))))
        smp = N[N.ner_label == lab].sample(min(20, (N.ner_label == lab).sum()), random_state=SEED)
        for r in smp.itertuples():
            ctx = ex[r.sent_id]
            a, b = max(0, r.span_start - 60), min(len(ctx), r.span_end + 60)
            log.info("  sample %s [%s] ...%s[[%s]]%s...", lab, r.section, ctx[a:r.span_start], r.text,
                     ctx[r.span_end:b])


if __name__ == "__main__":
    main()
