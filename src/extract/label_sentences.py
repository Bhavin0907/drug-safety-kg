"""Phase 2, step 1: FDA label sections -> sentences and tables, with exact character offsets.

Input: data/processed/fda_labels.parquet (section text, one row per ingredient) and the raw openFDA
responses cached in data/raw/fda_labels/ (for the HTML tables, which fda_labels does not keep).
Labels are processed once per SPL document (spl_id); zinc and zinc chloride share one label.

Each section string is cut into units: headings (the section title, numbered subsection headings
such as "7.1 Warfarin or Coumarin Derivatives", and the standard subsection headings of older
labels such as "Information for Patients") and sentences. Every unit records char_start/char_end
into the unmodified section string, so section[char_start:char_end] == text holds for every row.
Nothing is deleted or rewritten; cross-references ("[see Clinical Pharmacology (12.3)]",
"( 7.1 )") are kept in the text and their spans recorded (xref_starts/xref_ends) so that later
steps can skip them.

Rules (deterministic, no model):
- Sentence ends: . ! ? (plus closing quotes/brackets) followed by whitespace and an upper-case
  letter, digit, bullet or opening bracket, unless the word before is an abbreviation (e.g., i.e.,
  vs., U.S., single initials). A highlights reference right after the stop ("... bradycardia. ( 6 )")
  stays with its sentence. Bullets (•) start a new sentence. A highlights reference that ends a
  clause and is followed by a capital ("... drugs ( 5.1 ) Cyclobenzaprine is") also ends a sentence.
- Numbered subsection headings run straight into the first sentence in openFDA text. The heading is
  the run of title-like words after the number; the sentence starts at the capitalised word reached
  by stepping back from the first ordinary lower-case word over lower-case title words (of, and, with)
  and over acronyms that follow such a word ("Prolongation of PT and elevation" -> sentence starts at
  "Prolongation"). A word ending in ":" or "." closes the heading. heading_ok = False when no
  lower-case word is found within 25 words; the run is then left inside the sentence.
- Highlights: in labels in the current (PLR) format, sentences ending with a bare reference "( 5.1 )"
  outside square brackets, and the "To report SUSPECTED ADVERSE REACTIONS" notice; in boxed warnings,
  the highlights box ("See full prescribing information for complete boxed warning") up to the next
  "WARNING:" title.
- Sections holding their own text twice (some openFDA fields repeat the whole section, once run
  together and once with line breaks): the second copy gets dup_of = "self".
- Tables: each HTML table is parsed into rows (label_tables) and located in the flattened section text
  by matching its cells in order; sentences overlapping a located table get in_table = True.
- Repeated sections: older labels repeat the Drug Interactions text inside Precautions. Sentences of
  the containing section that fall inside the repeated span get dup_of = <the other section>.

Outputs (data/processed/): label_sentences (headings and sentences), label_tables (table rows).
Logs: logs/label_sentences.log; logs/label_headings_sample.txt (fixed-seed sample of heading splits
for manual checking).
"""
from __future__ import annotations

import glob
import json
import random
import re

import pandas as pd
from lxml import html

from src.ingest.common import LOGS, PROCESSED, RAW, get_logger, start_logging

log = get_logger("label_sentences")
SEED = 42

# section column -> (sampling group, PLR section number or None)
SECTIONS = {
    "boxed_warning": ("boxed_warning", None),
    "contraindications": ("contraindications", "4"),
    "warnings_and_cautions": ("warnings", "5"),
    "warnings": ("warnings", None),
    "precautions": ("warnings", None),
    "drug_interactions": ("drug_interactions", "7"),
    "adverse_reactions": ("adverse_reactions", "6"),
    "mechanism_of_action": ("mechanism_of_action", "12"),
}
# (containing section, repeated section): text of the second that may be repeated inside the first
REPEATS = [("precautions", "drug_interactions"), ("warnings_and_cautions", "drug_interactions"),
           ("warnings", "precautions")]

TITLE = re.compile(
    r"\s*(?:\d{1,2}(?:\.\d{1,2})?\.?\s+)?(?:BOXED\s+WARNING\s*)?"
    r"(?:CONTRAINDICATIONS|WARNINGS\s+AND\s+PRECAUTIONS|WARNINGS|PRECAUTIONS|DRUG\s+INTERACTIONS|"
    r"ADVERSE\s+REACTIONS|MECHANISM\s+OF\s+ACTION)\b\s*:?", re.I)
# Standard subsection headings of older-format labels (21 CFR 201.57 layout), longest first.
OLD_HEADINGS = sorted("""
General|Information for Patients|Information for the Patient|Laboratory Tests|Drug Interactions|
Drug/Laboratory Test Interactions|Drug-Laboratory Test Interactions|
Carcinogenesis, Mutagenesis, Impairment of Fertility|Carcinogenesis, Mutagenesis, and Impairment of Fertility|
Carcinogenesis|Mutagenesis|Impairment of Fertility|Pregnancy|Teratogenic Effects|Nonteratogenic Effects|
Non-teratogenic Effects|Labor and Delivery|Nursing Mothers|Lactation|Pediatric Use|Geriatric Use|
Clinical Trials Experience|Clinical Trials|Postmarketing Experience|Post-marketing Experience|
Postmarketing Reports|Drug Abuse and Dependence|Usage in Pregnancy|Use in Pregnancy|Hepatic Impairment|
Renal Impairment
""".replace("\n", "").split("|"), key=len, reverse=True)
OLD_HEAD = re.compile(r"(?i:" + "|".join(re.escape(h) for h in OLD_HEADINGS) +
                      r")(?:\s*:|\s*\.)?(?=\s+[A-Z(\[•])")

SMALL = {"and", "or", "of", "with", "in", "the", "to", "for", "on", "a", "an", "by", "from", "at", "vs",
         "vs.", "as", "into", "during", "after", "before", "than", "without", "due", "per", "via", "including"}
# Capitalised words that often open a sentence just before an acronym ("Strong CYP3A4 inhibitors ...").
STARTERS = {"strong", "moderate", "weak", "potent", "concomitant", "other", "certain", "some", "all", "most",
            "many", "no", "use", "avoid", "when", "if", "coadministration", "co-administration", "both", "these",
            "this", "each", "any", "several", "because", "although", "while", "since"}
ABBREV = {"e.g", "i.e", "vs", "approx", "dr", "no", "nos", "fig", "figs", "ref", "inc", "ltd", "co", "st",
          "al", "etc", "ca", "max", "min", "mr", "ms", "jr", "sr", "dept", "univ", "ph", "u.s", "e.g.,"}
PAREN_REF = r"\(\s*\d{1,2}(?:\.\d{1,2})*(?:\s*,\s*\d{1,2}(?:\.\d{1,2})*)*\s*\)"
XREF = re.compile(r"\[\s*see\b[^\]]*\]|\(\s*see\b[^)]*\)|" + PAREN_REF, re.I)
SENT_END = re.compile(r"[.!?][\"')\]”’]*(?=\s+[A-Z0-9•(\[•])")
REF_AFTER = re.compile(r"\s*" + PAREN_REF)
REF_BOUNDARY = re.compile(PAREN_REF + r"(?=\s+[A-Z•])")
BULLET = re.compile(r"[••]")
TOKEN = re.compile(r"\S+")
HL_BOILER = re.compile(r"To report SUSPECTED ADVERSE REACTIONS", re.I)


def is_acronym(tok: str) -> bool:
    core = re.sub(r"[^A-Za-z]", "", tok)
    return sum(c.isupper() for c in core) >= 2


def heading_like(text: str, at: int) -> bool:
    """The words at text[at:] look like a title: two capitalised words, a title word between
    capitalised words, or a capitalised word followed by the next subsection number."""
    w = text[at:at + 120].split()[:3]
    if not w or not w[0][:1].isupper():
        return False
    if len(w) == 1 or w[1][:1].isupper() or w[1][:1].isdigit():
        return True
    return w[1] in SMALL and len(w) > 2 and w[2][:1].isupper()


def table_like(seg: str) -> bool:
    """Flattened table text: at least 30 tokens, over 30% of them numbers, percentages or signs."""
    toks = seg.split()
    num = sum(bool(re.fullmatch(r"[<>≤≥=±~]?\(?\d+(?:[.,]\d+)?%?\)?\*?|[<>≤≥%]|N=\d+", x)) for x in toks)
    return len(toks) >= 30 and num / len(toks) > 0.3


def split_heading(text: str, start: int, end: int) -> tuple[int, int, bool]:
    """Heading at text[start:end] that runs into a sentence. Returns (heading_end, sentence_start,
    heading_ok). heading_end == start means there is no heading."""
    toks = [(m.start(), m.end(), m.group()) for m in TOKEN.finditer(text, start, end)][:25]
    stop = None
    for i, (s, e, t) in enumerate(toks):
        first = t.lstrip("(\"'[")[:1]
        if first.islower() and t.lower().strip(",;.:") not in SMALL:
            stop = i
            break
        if i > 0 and (t[-1] == ":" or (t[-1] == "." and not t[:-1].replace(".", "").isdigit())):
            return e, (toks[i + 1][0] if i + 1 < len(toks) else e), True
    if stop is None:
        if toks and len(toks) < 25:  # the range ended (next subsection) with no sentence: heading only
            return toks[-1][1], end, True
        return start, start, False
    j = stop - 1
    while j >= 0:
        t = toks[j][2]
        prev = toks[j - 1][2] if j > 0 else ""
        if t[:1].islower() and t.lower().strip(",;") in SMALL:
            j -= 1
            continue
        if is_acronym(t) and (prev[:1].islower() and prev.lower().strip(",;") in SMALL
                              or prev.lower().strip(",;") in STARTERS | SMALL):
            j -= 1
            continue
        break
    if j <= 0:  # the sentence starts at the first word: no heading
        return start, start, True
    return toks[j - 1][1], toks[j][0], True


def sentence_bounds(text: str, a: int, b: int, protected: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Sentence spans inside text[a:b]."""
    cuts = set()
    inside = lambda p: any(s < p < e for s, e in protected)
    for m in SENT_END.finditer(text, a, b):
        p = m.end()
        tok = text[text.rfind(" ", a, m.start()) + 1:m.start()].lower()
        if tok.strip("(\"'") in ABBREV or re.fullmatch(r"[a-z]", tok) or re.fullmatch(r"(?:[a-z]\.)+[a-z]", tok):
            continue
        if inside(m.start()):
            continue
        r = REF_AFTER.match(text, p)
        cuts.add(r.end() if r and r.end() <= b else p)
    for m in REF_BOUNDARY.finditer(text, a, b):
        if not inside(m.start()):
            cuts.add(m.end())
    for s, e in protected:  # "• Seizures [see W&P (5.12) ] Most common ..." : no stop before the capital
        if a < e < b and re.match(r"\s+[A-Z•]", text[e:e + 3]):
            cuts.add(e)
    for m in BULLET.finditer(text, a, b):
        cuts.add(m.start())
        cuts.add(m.end())
    spans, prev = [], a
    for c in sorted(cuts) + [b]:
        s, e = prev, c
        seg = text[s:e]
        lead = len(seg) - len(seg.lstrip())
        trail = len(seg) - len(seg.rstrip())
        s, e = s + lead, e - trail
        if e > s and not BULLET.fullmatch(text[s:e]):
            spans.append((s, e))
        prev = c
    return spans


def units_for_section(text: str, number: str | None) -> list[dict]:
    """Headings and sentences of one section string."""
    units, first_head = [], None
    m = TITLE.match(text)
    pos = m.end() if m else 0
    if m:
        units.append(dict(kind="title", s=m.start() + len(m.group()) - len(m.group().lstrip()),
                          e=m.start() + len(m.group().rstrip())))
    # Boxed warnings: "WARNING: CAPITALISED TITLE Sub Heading Sentence ..." -> split the heading off.
    if text[pos:].strip()[:1].isupper():
        he, ss, ok = split_heading(text, pos, len(text))
        if he > pos:
            hs = pos + len(text[pos:he]) - len(text[pos:he].lstrip())
            units.append(dict(kind="heading", s=hs, e=he, heading_ok=ok))
            first_head = text[hs:he].strip(" :.")
            pos = ss
    # numbered subsections
    protected = [(x.start(), x.end()) for x in re.finditer(r"\[\s*see\b[^\]]*\]", text, re.I)]
    markers, last_minor = [], 0
    if number and number != "12":  # 12.1 is the mechanism section's own title
        for mm in re.finditer(rf"(?:(?<=\s)|^)({number}\.(\d{{1,2}}))\.?\s+(?=[A-Z])", text[pos:]):
            minor, ms = int(mm.group(2)), pos + mm.start()
            # numbers in running text ("pH 5.5 Sodium") are rejected: subsections increase by 1 to 3
            before = text[:ms].rstrip()[-1:]
            if ms == pos or before in ".:;)]\"'\u201d\u2019":  # follows a sentence end
                step_ok = last_minor < minor <= last_minor + 5
            else:  # follows a number, word or comma: table cells ("6.6 6.3 Urinary") or "pH 5.5 Sodium"
                step_ok = minor == last_minor + 1 and heading_like(text, pos + mm.end())
            if step_ok and not any(s < ms < e for s, e in protected):
                markers.append((ms, pos + mm.end(), mm.group(1)))
                last_minor = minor
    blocks, prev, prev_num, prev_head = [], pos, None, first_head
    for k, (ms, me, num) in enumerate(markers):
        blocks.append((prev, ms, prev_num, prev_head))
        he, ss, ok = split_heading(text, me, markers[k + 1][0] if k + 1 < len(markers) else len(text))
        units.append(dict(kind="heading", s=ms, e=he if he > me else me, heading_ok=ok, num=num))
        prev, prev_num, prev_head = (ss if he > me else me), num, (text[me:he].strip() if he > me else None)
    blocks.append((prev, len(text), prev_num, prev_head))
    first_marker = markers[0][0] if markers else None
    for a, b, num, head in blocks:
        sub_head = head
        for s, e in sentence_bounds(text, a, b, protected):
            oh = OLD_HEAD.match(text, s, e)
            if oh and not num:
                units.append(dict(kind="heading", s=s, e=oh.end(), heading_ok=True, num=None))
                sub_head = text[s:oh.end()].strip(" :.")
                s = oh.end() + (len(text[oh.end():e]) - len(text[oh.end():e].lstrip()))
                if s >= e:
                    continue
            units.append(dict(kind="sentence", s=s, e=e, num=num, sub=sub_head,
                              pre_marker=first_marker is not None and s < first_marker))
    return sorted(units, key=lambda u: u["s"])


def locate_table(text: str, cells: list[str], start: int) -> tuple[int, int, float] | None:
    """Span of a flattened table in text, found by matching its non-empty cells in order: each cell
    must occur within 600 characters of the previous match. Up to 20 occurrences of the first cell
    are tried as anchors and the anchor matching the most cells is kept."""
    rxs = [re.compile(r"\s*".join(re.escape(w) for w in c.split())) for c in cells if c.split()]
    if not rxs:
        return None
    best = []
    for k, anchor in enumerate(rxs[0].finditer(text, start)):
        if k == 20:
            break
        found, cur = [(anchor.start(), anchor.end())], anchor.end()
        for rx in rxs[1:]:
            m = rx.search(text, cur, min(len(text), cur + 600))
            if m:
                found.append((m.start(), m.end()))
                cur = m.end()
        if len(found) > len(best):
            best = found
    if len(best) / len(rxs) < 0.6:
        return None
    return best[0][0], best[-1][1], len(best) / len(rxs)


def parse_tables(raw_tables: list[str]) -> list[dict]:
    out = []
    for ti, t in enumerate(raw_tables):
        try:
            root = html.fromstring(t)
        except Exception:  # noqa: BLE001 - malformed HTML is logged as an empty table
            out.append(dict(table_idx=ti, caption=None, rows=[]))
            continue
        cap = root.find(".//caption")
        rows = []
        for ri, tr in enumerate(root.iter("tr")):
            cells = [" ".join(c.text_content().split()) for c in tr if c.tag in ("td", "th")]
            is_head = tr.getparent() is not None and tr.getparent().tag == "thead" or all(
                c.tag == "th" for c in tr if c.tag in ("td", "th"))
            rows.append(dict(row_idx=ri, cells=cells, is_header=bool(is_head)))
        out.append(dict(table_idx=ti, caption=" ".join(cap.text_content().split()) if cap is not None else None,
                        rows=rows))
    return out


def repeated_span(container: str, repeated: str) -> tuple[int, int] | None:
    """Span in container holding the body of repeated (matched on its first and last 150 characters)."""
    m = TITLE.match(repeated)
    body = repeated[m.end():] if m else repeated
    body = re.sub(r"^\s*Drug Interactions\s*:?", "", body).strip()
    if len(body) < 40:
        return None
    to_rx = lambda s: re.compile(r"\s*".join(re.escape(w) for w in s.split()))
    head = body[:150].rsplit(" ", 1)[0]
    tail = body[-150:].split(" ", 1)[-1]
    a = to_rx(head).search(container)
    if not a:
        return None
    z = to_rx(tail).search(container, a.start())
    return (a.start(), z.end()) if z else None


def self_repeat_start(text: str) -> int | None:
    """Offset where a section starts over: some openFDA fields hold the section text twice (once run
    together, once with line breaks). The opening 150 characters of the body must occur again, and
    the text from there must match the start of the body over at least 80% of the shorter part
    (whitespace ignored)."""
    m = TITLE.match(text)
    b0 = m.end() if m else 0
    body = text[b0:].lstrip()
    b0 = len(text) - len(body)
    words = body[:150].split()[:-1]
    if len(words) < 8:
        return None
    rx = re.compile(r"\s*".join(re.escape(w) for w in words))
    first = rx.search(text, b0)
    if not first:
        return None
    second = rx.search(text, first.end())
    if not second:
        return None
    nrm = lambda s: re.sub(r"\s+", "", s)
    a, b = nrm(text[first.start():second.start()]), nrm(text[second.start():])
    k = int(0.8 * min(len(a), len(b)))
    return second.start() if k > 100 and a[:k] == b[:k] else None


def raw_index(spl_ids: set[str]) -> dict[str, dict]:
    found = {}
    for f in sorted(glob.glob(str(RAW / "fda_labels" / "*.json"))):
        with open(f, encoding="utf-8") as fh:
            body = json.load(fh)["response"]
        for r in body.get("results") or []:
            if r.get("id") in spl_ids and r["id"] not in found:
                found[r["id"]] = r
    return found


def main() -> None:
    lab = pd.read_parquet(PROCESSED / "fda_labels.parquet")
    n_rows = len(lab)
    ing = lab.groupby("spl_id").agg(ingredient_rxcuis=("ingredient_rxcui", list),
                                    ingredient_names=("ingredient_name", list))
    lab = lab.drop_duplicates("spl_id").set_index("spl_id").join(ing).reset_index()
    log.info("labels: %d rows in fda_labels, %d distinct SPL documents", n_rows, len(lab))
    raw = raw_index(set(lab.spl_id))
    log.info("raw openFDA results found for %d / %d labels", len(raw), len(lab))

    meta_cols = ["spl_id", "set_id", "version", "effective_time", "is_plr", "is_combination", "product_type"]
    sent_rows, table_rows, head_samples = [], [], []
    stats = dict(tables=0, tables_located=0, repeated_spans=0, self_repeats=0, boxed_highlights=0)
    for li, r in enumerate(lab.itertuples(index=False), 1):
        meta = {c: getattr(r, c) for c in meta_cols}
        meta.update(ingredient_rxcuis=r.ingredient_rxcuis, ingredient_names=r.ingredient_names)
        rep = {}
        for cont, rpt in REPEATS:
            tc, tr = getattr(r, cont), getattr(r, rpt)
            if isinstance(tc, str) and isinstance(tr, str):
                span = repeated_span(tc, tr)
                if span:
                    rep.setdefault(cont, []).append((span, rpt))
                    stats["repeated_spans"] += 1
        for sec, (group, number) in SECTIONS.items():
            text = getattr(r, sec)
            if not isinstance(text, str) or not text.strip():
                continue
            units = units_for_section(text, number if r.is_plr else None)
            # tables
            tspans = []
            raw_t = (raw.get(r.spl_id) or {}).get(f"{sec}_table") or []
            cur = 0
            for t in parse_tables(raw_t):
                stats["tables"] += 1
                cells = [c for row in t["rows"] for c in row["cells"]]
                loc = locate_table(text, cells, cur)
                if loc:
                    stats["tables_located"] += 1
                    tspans.append((loc[0], loc[1], t["table_idx"]))
                    cur = loc[1]
                for row in t["rows"]:
                    table_rows.append(dict(**meta, section=sec, section_group=group, table_idx=t["table_idx"],
                                           caption=t["caption"], row_idx=row["row_idx"], is_header=row["is_header"],
                                           cells=row["cells"], table_char_start=loc[0] if loc else None,
                                           table_char_end=loc[1] if loc else None,
                                           table_cells_matched=loc[2] if loc else None))
            xrefs = [(m.start(), m.end()) for m in XREF.finditer(text)]
            # Boxed warnings: openFDA joins the highlights box ("See full prescribing information for
            # complete boxed warning") and the full box; the highlights part runs to the next title.
            box_hl = []
            if sec == "boxed_warning":
                for bm in re.finditer(r"See full prescribing information for complete boxed warning", text, re.I):
                    nxt = re.search(r"\bWARNINGS?\s*:", text[bm.end():])
                    box_hl.append((bm.start(), bm.end() + nxt.start() if nxt else len(text)))
                stats["boxed_highlights"] += bool(box_hl)
            q = self_repeat_start(text)
            if q is not None:
                stats["self_repeats"] += 1
            idx = 0
            for u in units:
                s, e = u["s"], u["e"]
                seg = text[s:e]
                in_br = any(a < s and e <= b for a, b in xrefs)
                tab = next((ti for a, b, ti in tspans if s < b and e > a), None)
                # table cells such as "186 (35)" look like references; highlights are prose
                ends_ref = (bool(re.search(PAREN_REF + r"\s*\.?$", seg)) and not in_br and tab is None
                            and not table_like(seg))
                dup = "self" if q is not None and s >= q else next(
                    (rp for (a, b), rp in rep.get(sec, []) if a <= s and e <= b), None)
                row = dict(**meta, section=sec, section_group=group, unit_idx=idx,
                           sent_id=f"{r.spl_id}:{sec}:{idx}", kind=u["kind"], char_start=s, char_end=e, text=seg,
                           subsection_num=u.get("num"), subsection_title=u.get("sub"),
                           heading_ok=u.get("heading_ok"),
                           is_highlights=bool(u["kind"] == "sentence" and (
                               any(a <= s < b for a, b in box_hl) or
                               (r.is_plr and (ends_ref or HL_BOILER.match(seg))))),
                           in_table=tab is not None, table_idx=tab, table_like=table_like(seg), dup_of=dup,
                           xref_starts=[a - s for a, b in xrefs if a >= s and b <= e],
                           xref_ends=[b - s for a, b in xrefs if a >= s and b <= e],
                           n_tokens=len(seg.split()))
                sent_rows.append(row)
                if u["kind"] == "heading" and u.get("num"):
                    nxt = text[e:e + 60].split()
                    head_samples.append(f"{r.spl_id} {sec} {u['num']} | {seg[len(u['num']):].strip()} || "
                                        f"{' '.join(nxt[:6])}")
                idx += 1
        if li % 100 == 0 or li == len(lab):
            log.info("labels: %d / %d processed; %d units so far; tables %d (%d located)", li, len(lab),
                     len(sent_rows), stats["tables"], stats["tables_located"])

    S = pd.DataFrame(sent_rows)
    T = pd.DataFrame(table_rows)
    # ---- validation: every unit is the exact substring at its offsets, units do not overlap ----
    secs = {(r.spl_id, s): getattr(r, s) for r in lab.itertuples(index=False) for s in SECTIONS}
    bad = sum(secs[(a, b)][s:e] != t for a, b, s, e, t in
              zip(S.spl_id, S.section, S.char_start, S.char_end, S.text))
    ov = S.sort_values(["spl_id", "section", "char_start"])
    overl = int(((ov.groupby(["spl_id", "section"]).char_start.shift(-1) < ov.char_end)).sum())
    log.info("offset check: %d units, %d mismatches; overlapping units: %d", len(S), bad, overl)
    if bad or overl:
        raise SystemExit("offset validation failed")
    nonspace = lambda s: len(re.sub(r"\s", "", s))
    covered = S.text.map(nonspace).sum()
    total = sum(nonspace(v) for v in secs.values() if isinstance(v, str))
    cov = covered / total
    log.info("non-space characters covered by units: %.4f", cov)

    # ---- statistics ----
    sent = S[S.kind == "sentence"]
    log.info("units by kind: %s", S.kind.value_counts().to_dict())
    log.info("sentences by section: %s", sent.section.value_counts().to_dict())
    log.info("sentences by group: %s", sent.section_group.value_counts().to_dict())
    log.info("sentences: highlights %d, in table %d, table-like outside located tables %d, repeated elsewhere "
             "(dup_of) %s", int(sent.is_highlights.sum()), int(sent.in_table.sum()),
             int((sent.table_like & ~sent.in_table).sum()), sent.dup_of.value_counts().to_dict())
    clean = sent[~sent.is_highlights & ~sent.in_table & ~sent.table_like & sent.dup_of.isna()]
    log.info("sentences outside highlights, tables and repeats: %d; by group %s", len(clean),
             clean.section_group.value_counts().to_dict())
    log.info("sentence length (tokens): median %d, p90 %d, p99 %d, max %d; sentences > 100 tokens: %d",
             int(sent.n_tokens.median()), int(sent.n_tokens.quantile(.9)), int(sent.n_tokens.quantile(.99)),
             int(sent.n_tokens.max()), int((sent.n_tokens > 100).sum()))
    h = S[(S.kind == "heading") & S.subsection_num.notna()]
    log.info("numbered subsection headings: %d; unresolved (heading_ok = False): %d", len(h),
             int((h.heading_ok == False).sum()))  # noqa: E712
    log.info("unnumbered headings (boxed-warning titles, section-opening and older-format subsection headings): %d",
             int(((S.kind == "heading") & S.subsection_num.isna()).sum()))
    log.info("repeated-section spans found: %d; sections holding their own text twice: %d; boxed warnings "
             "holding a highlights box: %d", stats["repeated_spans"], stats["self_repeats"], stats["boxed_highlights"])
    log.info("highlights sentences by section: %s", sent[sent.is_highlights].section.value_counts().to_dict())
    log.info("tables: %d parsed, %d located in text (%.1f%%); %d rows", stats["tables"], stats["tables_located"],
             100 * stats["tables_located"] / max(stats["tables"], 1), len(T))
    if len(T):
        log.info("table rows by section: %s", T.section.value_counts().to_dict())

    S["source"] = "FDA label (openFDA)"
    S["source_date"] = S.effective_time
    S["source_ref"] = S.set_id
    S.to_parquet(PROCESSED / "label_sentences.parquet", index=False)
    T.to_parquet(PROCESSED / "label_tables.parquet", index=False)
    random.seed(SEED)
    sample = random.sample(head_samples, min(60, len(head_samples)))
    (LOGS / "label_headings_sample.txt").write_text("\n".join(sample) + "\n", encoding="utf-8")
    log.info("wrote label_sentences (%d rows), label_tables (%d rows), heading sample (%d)", len(S), len(T),
             len(sample))


if __name__ == "__main__":
    start_logging(log)
    main()
