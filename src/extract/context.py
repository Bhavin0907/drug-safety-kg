"""Phase 2, step 2.5: context attributes for label mentions (ConText-style rules).

Serves Novelty 1 (each label edge records what kind of evidence its sentence is: affirmed or
negated, definite, possible or unknown) and Novelty 2 (a negated label statement is evidence of
absence that Phase 4 can use against a disproportionality-only signal).

ConText (Harkema et al. 2009) finds trigger phrases in a sentence and applies each one to the
mentions in its scope: forward, backward or both, within the trigger's clause, which ends at a
termination term such as "but". Pseudo-triggers ("not recommended", "no dose adjustment") contain
a negation word but do not deny anything, and are masked first (guidelines §6.1). The trigger
lists are in config/context.yaml.

  python -m src.extract.context

Input: data/processed/label_mentions.parquet, label_mention_norm.parquet, label_sentences.parquet.
Output: data/processed/label_context.parquet, one row per unsuppressed mention with a deterministic
identifier whose span keeps its type after type resolution, with:
  entity_type, type_rule     resolved type. A span found in both the CONDITION and REACTION
                             dictionaries is typed by section and context (plan §3): CONDITION in
                             contraindications and after a population or treatment cue, REACTION
                             otherwise. DRUG/TARGET spans are TARGET before inhibitor, substrate,
                             receptor and similar words, DRUG otherwise.
  norm_ids, norm_method      identifier from the dictionary or from the exact/variant steps of
                             the cascade. Only these mentions are kept (decision 2026-12-29):
                             scispaCy-only mentions matched by fuzzy or SapBERT wait for step 2.4b
  polarity, neg_trigger, neg_trigger_start
  certainty, cert_trigger, cert_trigger_start
  significance, sig_trigger  sentence level; meaningful for interactions only
  placebo                    the sentence mentions placebo
  ar_context                 postmarketing / clinical_trials / unspecified (adverse reactions only)
  population                 a CONDITION that scopes a relation rather than being its object
Plus the mention's provenance columns, unchanged.
"""
from __future__ import annotations

import re
import subprocess
from bisect import bisect_right

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging

CONFIG = REPO_ROOT / "config" / "context.yaml"
OUT = PROCESSED / "label_context.parquet"
TARGET_NEXT = re.compile(r"^\W{0,3}(?:inhibitors?|inducers?|substrates?|receptors?|enzymes?|isoenzymes?|isozymes?|"
                         r"activity|pathway|mediated|-mediated|blockers?|antagonists?|agonists?)\b", re.I)
TREATMENT_CUE = re.compile(r"(?:treatment|management|therapy|prevention|prophylaxis) of\s+(?:\w+\s+){0,3}$", re.I)
WORD = re.compile(r"\w+")

log = get_logger("context")


def compile_list(pats):
    return [re.compile(p, re.I) for p in pats]


class Rules:
    def __init__(self, cfg: dict):
        self.version = cfg["version"]
        self.term = compile_list(cfg["terminators"])
        self.pseudo = compile_list(cfg["pseudo"])
        self.neg = {d: compile_list(cfg["negation"].get(d, [])) for d in ("both", "forward", "backward")}
        self.unknown = compile_list(cfg["certainty"]["unknown"])
        self.possible = compile_list(cfg["certainty"]["possible"])
        self.cert_pseudo = compile_list(cfg.get("certainty_pseudo", []))
        self.not_sig = compile_list(cfg["significance"]["not_significant"])
        self.sig = compile_list(cfg["significance"]["significant"])
        self.pop = compile_list(cfg["population"]["cues"])
        self.pop_gap = cfg["population"]["max_gap_tokens"]
        self.post = compile_list(cfg["ar_context"]["postmarketing"])
        self.trials = compile_list(cfg["ar_context"]["clinical_trials"])
        self.placebo = compile_list(cfg["placebo"])


def clauses(text: str, rules: Rules) -> list[int]:
    """Sorted clause start offsets (0 first)."""
    cuts = {0}
    for p in rules.term:
        for m in p.finditer(text):
            cuts.add(m.start())
    return sorted(cuts)


def clause_of(starts: list[int], pos: int) -> int:
    return bisect_right(starts, pos) - 1


def find(pats, text, masked=None):
    """(start, end, matched text) of every match not overlapping a masked interval."""
    out = []
    for p in pats:
        for m in p.finditer(text):
            if masked and any(m.start() < e and s < m.end() for s, e in masked):
                continue
            out.append((m.start(), m.end(), m.group(0)))
    return sorted(out)


def nearest(triggers, ms, me, starts):
    """The closest trigger in the mention's clause whose direction reaches it, or None:
    forward triggers reach mentions after them, backward ones mentions before them."""
    c = clause_of(starts, ms)
    best = None
    for ts, te, tx, d in triggers:
        if clause_of(starts, ts) != c:
            continue
        if d == "forward" and ts > ms:
            continue
        if d == "backward" and ts < me:
            continue
        dist = abs(ts - ms)
        if best is None or dist < best[0]:
            best = (dist, ts, tx)
    return best


def sentence_attributes(text: str, rules: Rules):
    starts = clauses(text, rules)
    pseudo = [(s, e) for s, e, _ in find(rules.pseudo, text)]
    neg = [(s, e, t, d) for d in ("both", "forward", "backward") for s, e, t in find(rules.neg[d], text, pseudo)]
    unk = [(s, e, t, "both") for s, e, t in find(rules.unknown, text)]
    cpseudo = [(s, e) for s, e, _ in find(rules.cert_pseudo, text)]
    pos = [(s, e, t, "both") for s, e, t in find(rules.possible, text, cpseudo)]
    ns = find(rules.not_sig, text)
    sg = find(rules.sig, text)
    if ns:
        significance = ("not_significant", ns[0][2])
    elif sg:
        significance = ("significant", sg[0][2])
    else:
        significance = ("unspecified", None)
    placebo = any(p.search(text) for p in rules.placebo)
    return starts, neg, unk, pos, significance, placebo


def resolve_types(m: pd.DataFrame, text_of: dict, rules: Rules) -> pd.DataFrame:
    """One row per span: CONDITION/REACTION and DRUG/TARGET spans resolved by context."""
    m = m.copy()
    m["type_rule"] = "single_type"
    key = ["sent_id", "span_start", "span_end"]
    multi = m.duplicated(key, keep=False)
    keep = pd.Series(True, index=m.index)
    for (sid, s, e), grp in m[multi].groupby(key, sort=False):
        types = set(grp.entity_type)
        text = text_of[sid]
        before = text[max(0, s - 120):s]
        section = grp.section.iloc[0]
        if types == {"CONDITION", "REACTION"}:
            if section == "contraindications":
                choice, rule = "CONDITION", "section_contraindications"
            elif section == "adverse_reactions":
                choice, rule = "REACTION", "section_adverse_reactions"
            elif population_cue(before, rules) is not None:
                choice, rule = "CONDITION", "population_cue"
            elif TREATMENT_CUE.search(before):
                choice, rule = "CONDITION", "treatment_cue"
            else:
                choice, rule = "REACTION", "default_reaction"
        elif types == {"DRUG", "TARGET"}:
            if TARGET_NEXT.search(text[e:e + 30]):
                choice, rule = "TARGET", "target_word_follows"
            else:
                choice, rule = "DRUG", "default_drug"
        else:
            choice, rule = sorted(types)[0], "unhandled_pair_first"
        for i, t in zip(grp.index, grp.entity_type):
            keep[i] = t == choice
            m.at[i, "type_rule"] = rule
    return m[keep]


def population_cue(before: str, rules: Rules):
    """Offset (in before) of a population cue within max_gap_tokens of the end, or None."""
    for p in rules.pop:
        for mt in p.finditer(before):
            gap = len(WORD.findall(before[mt.end():]))
            if gap <= rules.pop_gap and not any(t.search(before[mt.end():]) for t in rules.term):
                return mt.start()
    return None


def ar_context(title, rules: Rules) -> str:
    if not isinstance(title, str):
        return "unspecified"
    if any(p.search(title) for p in rules.post):
        return "postmarketing"
    if any(p.search(title) for p in rules.trials):
        return "clinical_trials"
    return "unspecified"


def git_version() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                              cwd=REPO_ROOT, check=True).stdout.strip()
    except Exception:
        return "unknown"


PREFIXES = {"DRUG": ("rxcui:",), "DRUG_CLASS": ("dc_class:", "dc_ddiclass:"), "TARGET": ("dc_target:",),
            "REACTION": ("pt:",), "CONDITION": ("dc_concept:", "pt:")}


def deterministic_ids(m: pd.DataFrame) -> pd.DataFrame:
    """Dictionary mentions keep their type and identifiers. A scispaCy-only mention gets one row
    per type its exact or variant cascade match allows (mention_id + "#" + type), with the
    identifiers whose prefix fits that type; the context rule then picks the type. Other
    scispaCy-only mentions (fuzzy, SapBERT, unmapped) are left out until step 2.4b."""
    dic = m[m.detected_by != "ner"].copy()
    dic["norm_method"] = "dictionary"
    dic["deterministic"] = True
    norm = pd.read_parquet(PROCESSED / "label_mention_norm.parquet",
                           columns=["mention_id", "norm_method", "norm_status", "norm_ids", "types"])
    ok = norm[(norm.norm_status == "mapped") & norm.norm_method.isin(["exact", "variant"])]
    ner = m[m.detected_by == "ner"].drop(columns=["norm_ids"]).merge(
        ok.rename(columns={"norm_method": "ner_method"}), on="mention_id", how="inner")
    rows = []
    for r in ner.to_dict("records"):
        for t in r["types"]:
            ids = [x for x in r["norm_ids"] if x.startswith(PREFIXES[t])]
            if ids:
                rows.append({**r, "mention_id": f"{r['mention_id']}#{t}", "entity_type": t, "norm_ids": ids,
                             "norm_method": "cascade_" + r["ner_method"], "deterministic": True})
    ner = pd.DataFrame(rows).drop(columns=["types", "ner_method", "norm_status"])
    log.info("deterministic identifiers: %d dictionary mentions, %d scispaCy-only mentions (%d type rows) "
             "from the exact/variant cascade; %d scispaCy-only mentions wait for step 2.4b",
             len(dic), ner.mention_id.str.split("#").str[0].nunique(), len(ner),
             (m.detected_by == "ner").sum() - ner.mention_id.str.split("#").str[0].nunique())
    return pd.concat([dic, ner], ignore_index=True)


def apply_rules(m: pd.DataFrame, sents: pd.DataFrame, rules: Rules) -> pd.DataFrame:
    text_of = dict(zip(sents.sent_id, sents.text))
    title_of = dict(zip(sents.sent_id, sents.subsection_title))
    m = resolve_types(m, text_of, rules)
    cols = {k: [] for k in ("polarity", "neg_trigger", "neg_trigger_start", "certainty", "cert_trigger",
                            "cert_trigger_start", "significance", "sig_trigger", "placebo", "ar_context",
                            "population")}
    cache_sid, cache = None, None
    m = m.sort_values(["sent_id", "span_start"]).reset_index(drop=True)
    for i, r in enumerate(m.itertuples(index=False), 1):
        if r.sent_id != cache_sid:
            cache_sid, cache = r.sent_id, sentence_attributes(text_of[r.sent_id], rules)
        starts, neg, unk, pos, (sig, sig_t), placebo = cache
        text = text_of[r.sent_id]
        n = nearest(neg, r.span_start, r.span_end, starts)
        cols["polarity"].append("negated" if n else "affirmed")
        cols["neg_trigger"].append(n[2] if n else None)
        cols["neg_trigger_start"].append(n[1] if n else None)
        u = nearest(unk, r.span_start, r.span_end, starts)
        p = None if u else nearest(pos, r.span_start, r.span_end, starts)
        c = u or p
        cols["certainty"].append("unknown" if u else "possible" if p else "definite")
        cols["cert_trigger"].append(c[2] if c else None)
        cols["cert_trigger_start"].append(c[1] if c else None)
        cols["significance"].append(sig)
        cols["sig_trigger"].append(sig_t)
        cols["placebo"].append(placebo)
        cols["ar_context"].append(ar_context(title_of.get(r.sent_id), rules) if r.section == "adverse_reactions"
                                  else None)
        before = text[max(0, r.span_start - 120):r.span_start]
        cols["population"].append(r.entity_type == "CONDITION" and r.section != "contraindications"
                                  and population_cue(before, rules) is not None)
        if i % 50000 == 0:
            log.info("context: %d of %d mentions", i, len(m))
    for k, v in cols.items():
        m[k] = v
    return m


def main() -> None:
    start_logging(log)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    rules = Rules(cfg)
    m = pd.read_parquet(PROCESSED / "label_mentions.parquet")
    m = m[~m.suppressed].drop(columns=["suppressed"])
    sents = pd.read_parquet(PROCESSED / "label_sentences.parquet", columns=["sent_id", "text", "subsection_title"])
    log.info("context rules v%s; %d unsuppressed mentions in %d sentences", rules.version, len(m), m.sent_id.nunique())
    m = deterministic_ids(m)
    out = apply_rules(m, sents, rules)
    out["context_version"] = rules.version
    out["context_extractor_version"] = git_version()
    out.to_parquet(OUT, index=False)
    log.info("wrote %s: %d mentions", OUT.relative_to(REPO_ROOT), len(out))
    log.info("types after resolution: %s", out.entity_type.value_counts().to_dict())
    log.info("type rules (multi-type spans): %s", out[out.type_rule != "single_type"].type_rule.value_counts().to_dict())
    log.info("identifier source: %s", out.norm_method.value_counts().to_dict())
    log.info("polarity: %s", out.polarity.value_counts().to_dict())
    log.info("certainty: %s", out.certainty.value_counts().to_dict())
    di = out[out.section == "drug_interactions"]
    log.info("significance (drug_interactions mentions): %s", di.significance.value_counts().to_dict())
    log.info("placebo sentences' mentions: %d; population conditions: %d", out.placebo.sum(), out.population.sum())
    log.info("ar_context (adverse_reactions): %s", out.ar_context.value_counts().to_dict())
    log.info("top negation triggers: %s", out.neg_trigger.str.lower().value_counts().head(15).to_dict())


if __name__ == "__main__":
    main()
