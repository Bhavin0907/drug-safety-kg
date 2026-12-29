"""Phase 2, step 2.6: relations from FDA label sentences (section and sentence rules).

Serves Novelty 1: every relation is one source's claim (source = FDA label), carries its
sentence-level provenance and context attributes, and a fact repeated inside one label (PLR
highlights plus full text, or repeated sentences) is one relation with several evidence spans,
never several pieces of evidence.

  python -m src.extract.relations

Rules (config/relations.yaml; plan §1 and §5, guidelines §5). The subject of most label
sentences is the label drug, which the sentence usually does not name; a DRUG mention whose
RxCUI is one of the label's ingredients is the label drug, not a partner.
  risk sections (adverse reactions, boxed warning, warnings, precautions):
      REACTION -> CAUSES (label drug -> reaction). If the sentence names a partner drug or class
      with an interaction cue, it is an interaction statement instead: INTERACTS_WITH (label
      drug <-> partner) and OUTCOME_OF (reaction -> nearest partner).
  contraindications: CONDITION, and REACTION typed as condition -> CONTRAINDICATED_IN;
      partner drug or class -> INTERACTS_WITH with ddi_type advise (guidelines §5.1).
  drug interactions: partner -> INTERACTS_WITH, ddi_type from cues (advise > effect > mechanism
      > int); reaction -> OUTCOME_OF (nearest partner) or, with no partner in the sentence,
      CAUSES from the label drug; TARGET with a verb cue -> INHIBITS / INDUCES / METABOLIZED_BY.
  mechanism of action: TARGET with a verb cue -> INHIBITS / INDUCES / METABOLIZED_BY, subject
      the nearest DRUG or DRUG_CLASS before the cue in the clause, else the label drug.
Headings, titles and adverse-reaction table text are skipped (decision 2026-12-29: tables are an
open item), and so are mentions in cross-references, parenthetical abbreviations of the long form
just before them and boxed-warning titles (guidelines §4.7). In contraindications a partner is a
contraindicated combination only with combination wording, and never as the object of
"hypersensitivity to". Population conditions (step 2.5) scope a relation and are attached to it instead of
becoming its object. Polarity, certainty and significance come from the object's step 2.5
attributes (for INTERACTS_WITH, from the partner's).

Outputs (data/processed/):
  label_relation_evidence.parquet  one row per relation found in one sentence
  label_relations.parquet          one row per relation per label: evidence rows with the same
                                   (set_id, rel_type, subject, object identifiers, polarity) collapsed,
                                   with all evidence ids, the strongest certainty and flags
                                   is_combination, ambiguous_object (several identifiers)
"""
from __future__ import annotations

import hashlib
import re
from bisect import bisect_right

import pandas as pd
import yaml

from src.extract.context import CONFIG as CONTEXT_CONFIG
from src.extract.context import Rules, clauses, git_version
from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging

CONFIG = REPO_ROOT / "config" / "relations.yaml"
EVIDENCE = PROCESSED / "label_relation_evidence.parquet"
RELATIONS = PROCESSED / "label_relations.parquet"
CERT_RANK = {"definite": 0, "possible": 1, "unknown": 2}

log = get_logger("relations")


def compile_list(pats):
    return [re.compile(p, re.I) for p in pats]


class RelRules:
    def __init__(self, cfg):
        self.version = cfg["version"]
        self.risk = set(cfg["risk_sections"])
        self.icue = compile_list(cfg["interaction_cues"])
        self.ddi = {k: compile_list(v) for k, v in cfg["ddi_type"].items()}
        self.tcue = {k: compile_list(v) for k, v in cfg["target_cues"].items()}
        self.tprio = cfg["target_priority"]
        self.ci_cue = compile_list(cfg["contraindication_combination_cues"])
        self.allergen = re.compile(cfg["allergen_scope"], re.I)

    def ddi_type(self, text: str) -> str:
        for t in ("advise", "effect", "mechanism"):
            if any(p.search(text) for p in self.ddi[t]):
                return t
        return "int"

    def target_rel(self, clause: str):
        for rel in self.tprio:
            for p in self.tcue[rel]:
                m = p.search(clause)
                if m:
                    return rel, m.start()
        return None, None


def ids(x) -> list[str]:
    return [str(v) for v in x] if x is not None else []


def nearest_mention(target, cands):
    return min(cands, key=lambda c: abs(c["span_start"] - target["span_start"])) if cands else None


TITLE = re.compile(r"^\s*WARNINGS?\b[A-Z0-9 ,:;/()\-–'’]*")


def asserted_mentions(text: str, section: str, ms: list[dict]) -> list[dict]:
    """Mentions that can take part in a relation (guidelines §4.7): not inside a cross-reference,
    not a parenthetical abbreviation of the long form just before it, not in a boxed-warning title."""
    title_end = 0
    if section == "boxed_warning":
        m = TITLE.match(text)
        title_end = m.end() if m else 0
    out = []
    for m in ms:
        if m.get("in_xref") or m["span_end"] <= title_end:
            continue
        before, after = text[:m["span_start"]].rstrip(), text[m["span_end"]:].lstrip()
        if before.endswith("(") and after.startswith(")"):
            prev = [p for p in out if p["entity_type"] == m["entity_type"]
                    and len(before[:-1].rstrip()) - p["span_end"] <= 1
                    and set(ids(p["norm_ids"])) & set(ids(m["norm_ids"]))]
            if prev:
                continue
        out.append(m)
    return out


def sentence_relations(sent: dict, ms: list[dict], rr: RelRules, cr: Rules) -> list[dict]:
    text, section = sent["text"], sent["section"]
    ms = asserted_mentions(text, section, ms)
    label = set(ids(sent["ingredient_rxcuis"]))
    starts = clauses(text, cr)

    def clause(pos):
        i = bisect_right(starts, pos) - 1
        return i, text[starts[i]:starts[i + 1] if i + 1 < len(starts) else len(text)], starts[i]

    def is_label_drug(m):
        return m["entity_type"] == "DRUG" and bool(set(x.removeprefix("rxcui:") for x in ids(m["norm_ids"])) & label)

    partners = [m for m in ms if m["entity_type"] in ("DRUG", "DRUG_CLASS") and not is_label_drug(m)]
    label_mentions = [m for m in ms if is_label_drug(m)]
    pops = [m for m in ms if m["entity_type"] == "CONDITION" and m["population"]]
    out = []

    def rel(rtype, obj, rule, subj=None, extra=None):
        out.append({"rel_type": rtype, "rule_id": rule,
                    "subject_kind": "mention" if subj else "label_drug",
                    "subject_mention_id": subj["mention_id"] if subj else None,
                    "subject_ids": ids(subj["norm_ids"]) if subj else sorted(f"rxcui:{x}" for x in label),
                    "subject_text": subj["text"] if subj else None,
                    "subject_start": subj["span_start"] if subj else None,
                    "subject_end": subj["span_end"] if subj else None,
                    "object_mention_id": obj["mention_id"], "object_ids": ids(obj["norm_ids"]),
                    "object_type": obj["entity_type"], "object_text": obj["text"],
                    "object_start": obj["span_start"], "object_end": obj["span_end"],
                    "polarity": obj["polarity"], "neg_trigger": obj["neg_trigger"],
                    "certainty": obj["certainty"], "cert_trigger": obj["cert_trigger"],
                    "significance": obj["significance"] if rtype == "INTERACTS_WITH" else None,
                    "ddi_type": None, "placebo": obj["placebo"], "ar_context": obj["ar_context"],
                    "population_ids": sorted({i for p in pops for i in ids(p["norm_ids"])}),
                    **(extra or {})})

    def partner_subject(p):
        return {"subject_kind": "mention", "subject_mention_id": p["mention_id"], "subject_ids": ids(p["norm_ids"]),
                "subject_text": p["text"], "subject_start": p["span_start"], "subject_end": p["span_end"]}

    def target_relations(rule_prefix):
        for t in (m for m in ms if m["entity_type"] == "TARGET"):
            ci, ctext, c0 = clause(t["span_start"])
            rtype, cue = rr.target_rel(ctext)
            if not rtype:
                continue
            cue_abs = c0 + cue
            subj_c = [m for m in ms if m["entity_type"] in ("DRUG", "DRUG_CLASS") and clause(m["span_start"])[0] == ci
                      and m["span_start"] < min(cue_abs, t["span_start"])]
            subj = max(subj_c, key=lambda m: m["span_start"]) if subj_c else None
            if subj is not None and is_label_drug(subj):
                subj = None
            rel(rtype, t, f"{rule_prefix}:{rtype.lower()}", subj)

    if section in rr.risk:
        inter = bool(partners) and any(p.search(text) for p in rr.icue)
        if inter:
            dt = rr.ddi_type(text)
            for p in partners:
                rel("INTERACTS_WITH", p, "risk:interaction_partner", extra={"ddi_type": dt})
        for r in (m for m in ms if m["entity_type"] == "REACTION"):
            if inter:
                p = nearest_mention(r, partners)
                rel("OUTCOME_OF", r, "risk:interaction_outcome", None,
                    extra=partner_subject(p))
            else:
                rel("CAUSES", r, f"risk:{section}")
    elif section == "contraindications":
        for c in (m for m in ms if m["entity_type"] in ("CONDITION", "REACTION")):
            rel("CONTRAINDICATED_IN", {**c, "entity_type": "CONDITION"}, "contraindications:condition")
        combo = any(p.search(text) for p in rr.icue + rr.ci_cue)
        for p in partners:
            ci, ctext, c0 = clause(p["span_start"])
            allergen = any(a.end() + c0 <= p["span_start"] for a in rr.allergen.finditer(ctext))
            if combo and not allergen:
                rel("INTERACTS_WITH", p, "contraindications:combination", extra={"ddi_type": "advise"})
    elif section == "drug_interactions":
        dt = rr.ddi_type(text)
        for p in partners:
            rel("INTERACTS_WITH", p, "interactions:partner", extra={"ddi_type": dt})
        for r in (m for m in ms if m["entity_type"] == "REACTION"):
            p = nearest_mention(r, partners)
            if p is not None:
                rel("OUTCOME_OF", r, "interactions:outcome", None,
                    extra=partner_subject(p))
            else:
                rel("CAUSES", r, "interactions:reaction_no_partner")
        target_relations("interactions")
    elif section == "mechanism_of_action":
        target_relations("mechanism")
    for o in out:
        o["label_mention_named"] = bool(label_mentions)
    return out


def collapse(ev: pd.DataFrame) -> pd.DataFrame:
    key = ["set_id", "rel_type", "subject_key", "object_key", "polarity"]
    ev = ev.copy()
    ev["subject_key"] = ev.subject_ids.map(lambda x: "|".join(sorted(x)))
    ev["object_key"] = ev.object_ids.map(lambda x: "|".join(sorted(x)))
    ev["cert_rank"] = ev.certainty.map(CERT_RANK)
    g = ev.sort_values(["cert_rank", "evidence_id"]).groupby(key, sort=False)
    rel = g.agg(spl_id=("spl_id", "first"), version=("version", "first"), source_date=("source_date", "first"),
                is_combination=("is_combination", "first"), subject_ids=("subject_ids", "first"),
                object_ids=("object_ids", "first"), object_type=("object_type", "first"),
                object_text=("object_text", "first"), certainty=("certainty", "first"),
                ddi_type=("ddi_type", "first"), significance=("significance", "first"),
                n_evidence=("evidence_id", "size"), evidence_ids=("evidence_id", list),
                sections=("section", lambda s: sorted(set(s))), rule_ids=("rule_id", lambda s: sorted(set(s))),
                any_highlights=("is_highlights", "any"), placebo=("placebo", "any"),
                population_ids=("population_ids", lambda s: sorted({i for x in s for i in x}))).reset_index()
    rel["ambiguous_object"] = rel.object_ids.map(len) > 1
    rel["ambiguous_subject"] = rel.subject_ids.map(len) > 1
    rel["relation_id"] = [
        "FDA label:" + r.rel_type + ":" + r.set_id + ":" + hashlib.sha1(
            f"{r.subject_key}>{r.object_key}>{r.polarity}".encode()).hexdigest()[:16]
        for r in rel.itertuples()]
    return rel


def main() -> None:
    start_logging(log)
    rr = RelRules(yaml.safe_load(CONFIG.read_text(encoding="utf-8")))
    cr = Rules(yaml.safe_load(CONTEXT_CONFIG.read_text(encoding="utf-8")))
    ctx = pd.read_parquet(PROCESSED / "label_context.parquet")
    sents = pd.read_parquet(PROCESSED / "label_sentences.parquet")
    keep = (sents.kind == "sentence") & ~((sents.section == "adverse_reactions") & (sents.in_table | sents.table_like))
    log.info("relation rules v%s; %d of %d units are sentences outside adverse-reaction tables",
             rr.version, keep.sum(), len(sents))
    sents = sents[keep]
    by_sent = {k: g.to_dict("records") for k, g in ctx[ctx.sent_id.isin(set(sents.sent_id))]
               .sort_values("span_start").groupby("sent_id")}
    rows = []
    for i, s in enumerate(sents.to_dict("records"), 1):
        ms = by_sent.get(s["sent_id"])
        if ms:
            for j, r in enumerate(sentence_relations(s, ms, rr, cr)):
                rows.append({"evidence_id": f"{s['sent_id']}:{j}", "sent_id": s["sent_id"], "spl_id": s["spl_id"],
                             "set_id": s["set_id"], "version": s["version"], "source_date": s["source_date"],
                             "section": s["section"], "subsection_title": s["subsection_title"],
                             "is_highlights": bool(s["is_highlights"]), "dup_of": s["dup_of"],
                             "is_combination": bool(s["is_combination"]), "in_table": bool(s["in_table"]), **r})
        if i % 20000 == 0:
            log.info("relations: %d of %d sentences, %d evidence rows", i, len(sents), len(rows))
    ev = pd.DataFrame(rows)
    ev["source"] = "FDA label"
    ev["relations_version"] = rr.version
    ev["extractor_version"] = git_version()
    ev.to_parquet(EVIDENCE, index=False)
    rel = collapse(ev)
    rel["source"] = "FDA label"
    rel["evidence_strength"] = "regulatory_label"
    rel["relations_version"] = rr.version
    rel["extractor_version"] = git_version()
    rel.to_parquet(RELATIONS, index=False)
    log.info("wrote %s: %d evidence rows; %s: %d relations (%d labels)", EVIDENCE.name, len(ev), RELATIONS.name,
             len(rel), rel.set_id.nunique())
    tab = rel.pivot_table(index="rel_type", columns="polarity", values="relation_id", aggfunc="count", fill_value=0)
    log.info("relations by type and polarity:\n%s", tab.to_string())
    log.info("evidence rows by type and polarity:\n%s",
             ev.pivot_table(index="rel_type", columns="polarity", values="evidence_id", aggfunc="count",
                            fill_value=0).to_string())
    log.info("certainty: %s", rel.certainty.value_counts().to_dict())
    log.info("ddi_type (INTERACTS_WITH): %s", rel[rel.rel_type == "INTERACTS_WITH"].ddi_type.value_counts().to_dict())
    log.info("significance (INTERACTS_WITH): %s",
             rel[rel.rel_type == "INTERACTS_WITH"].significance.value_counts().to_dict())
    log.info("combination-label relations: %d; ambiguous object: %d; ambiguous subject: %d; collapsed from >1 "
             "evidence row: %d", rel.is_combination.sum(), rel.ambiguous_object.sum(), rel.ambiguous_subject.sum(),
             (rel.n_evidence > 1).sum())
    log.info("rules: %s", ev.rule_id.value_counts().to_dict())


if __name__ == "__main__":
    main()
