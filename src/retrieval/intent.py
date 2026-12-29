"""Phase 5 step 5.4: query intent distribution and hop estimate (Novelty 3, inputs to alpha(q)).

Intent is the kind of drug safety fact a question asks for: interaction, adverse_reaction,
contraindication or mechanism. It is estimated by rules (config/retrieval.yaml, `intent`), because no
labelled questions exist to learn from that would not leak the Phase 6 gold set:

  cue votes   each cue pattern of an intent that matches the question adds `cue_weight` to that intent
  type votes  each linked object entity (not a drug or class) adds `type_weight`, by its type:
              reaction only -> adverse_reaction; condition only -> contraindication; a span read both
              as a reaction and as a condition (e.g. "asthma") splits its vote; target -> mechanism
  p(i|q)      the votes normalised to sum to 1; uniform, flagged no_signal, when nothing votes

Two-drug rule (ruling of 2026-12-29). A question naming two drug-side entities (drugs or drug classes) is
an interaction question, even when it also names a reaction term: reduced efficacy or a shared reaction
is an outcome of the interaction, not an adverse reaction of either drug alone. All probability goes to
interaction; the votes it overrides are kept in the result, and the object entities become qualifiers.

Hop estimate h_hat, in EDGES, from the question's shape and the path shapes enabled in Phase 4:
  drug-drug 1, drug-class 2, class-class 1 (interaction); drug-object 1, class-object 2; one entity 1.
With more than two drug-side entities, the largest pairwise value is used. A reaction named in an
interaction question adds no hop: interaction edges do not reach Reaction nodes, and drug -> reaction <-
drug routes are excluded as interaction evidence (config/paths.yaml), so such a qualifier can be matched
only in text. The edge count of the evidence actually found (h_g) is measured by the graph retriever.

Entities are the linked spans of step 5.3, with overlapping spans merged (e.g. "raise blood pressure"
and "blood pressure" are one reaction entity). A drug outside the graph still counts as a drug.

CLI:  python -m src.retrieval.intent "Does fluconazole increase warfarin levels?"
      python -m src.retrieval.intent --check   (config/dev_queries.yaml; logs/retrieval_intent.log,
                                                data/processed/retrieval/intent_check.json)
"""
from __future__ import annotations

import argparse
import json
import re
from dataclasses import asdict, dataclass, field
from itertools import combinations

import yaml

from src.ingest.common import get_logger, start_logging
from src.retrieval.common import RETRIEVAL, load_config
from src.retrieval.link import DEV_QUERIES, Linker, LinkedQuery

log = get_logger("retrieval_intent")


@dataclass
class Entity:
    start: int
    end: int
    text: str
    labels: list[str]            # node labels of its links (Drug, DrugClass, Reaction, Condition, Target)
    kind: str                    # drug | class | reaction | condition | reaction_or_condition | target
    methods: list[str]
    in_graph: bool


@dataclass
class IntentEstimate:
    probs: dict[str, float]
    top: str | None
    votes: dict[str, float]               # before the two-drug rule
    cues: dict[str, list[str]]            # matched cue patterns per intent
    type_votes: list[tuple[str, str]]     # (entity text, vote kind)
    rule: str | None                      # two_drug_rule | no_signal | None
    hops: int | None
    hop_basis: str | None
    entities: list[Entity] = field(default_factory=list)
    qualifiers: list[str] = field(default_factory=list)   # object entities of an interaction question
    config_version: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


def entities(lq: LinkedQuery) -> list[Entity]:
    """Merge overlapping link spans into entities."""
    spans = sorted(lq.links, key=lambda l: (l.start, -l.end))
    groups: list[list] = []
    for l in spans:
        if groups and l.start < max(x.end for x in groups[-1]):
            groups[-1].append(l)
        else:
            groups.append([l])
    out = []
    for g in groups:
        labels = sorted({l.node_label for l in g})
        s, e = min(l.start for l in g), max(l.end for l in g)
        if "Drug" in labels:
            kind = "drug"
        elif "DrugClass" in labels:
            kind = "class"
        elif "Reaction" in labels and "Condition" in labels:
            kind = "reaction_or_condition"
        elif "Reaction" in labels:
            kind = "reaction"
        elif "Condition" in labels:
            kind = "condition"
        else:
            kind = "target"
        out.append(Entity(s, e, lq.query[s:e], labels, kind, sorted({l.method for l in g}),
                          any(l.in_graph for l in g)))
    return out


def hop_estimate(ents: list[Entity], hops: dict) -> tuple[int | None, str | None]:
    side = [e for e in ents if e.kind in ("drug", "class")]
    objs = [e for e in ents if e.kind not in ("drug", "class")]
    if len(side) >= 2:
        best = (0, None)
        for a, b in combinations(side, 2):
            k = {("drug", "drug"): "drug_drug", ("class", "class"): "class_class"}.get((a.kind, b.kind), "drug_class")
            if hops[k] > best[0]:
                best = (hops[k], k)
        return best
    if len(side) == 1 and objs:
        k = "drug_object" if side[0].kind == "drug" else "class_object"
        return hops[k], k
    if side or objs:
        return hops["single"], "single"
    return None, None


def estimate(query: str, lq: LinkedQuery, cfg: dict | None = None) -> IntentEstimate:
    cfg = cfg or load_config()
    ic = cfg["intent"]
    names = ic["intents"]
    votes = {i: 0.0 for i in names}
    cues = {i: [] for i in names}
    for i in names:
        for pat in ic["cues"][i]:
            if re.search(pat, query, flags=re.I):
                cues[i].append(pat)
                votes[i] += ic["cue_weight"]
    ents = entities(lq)
    tv = []
    kind_vote = {"reaction": "reaction_only", "condition": "condition_only",
                 "reaction_or_condition": "reaction_or_condition", "target": "target"}
    for e in ents:
        if e.kind in kind_vote:
            v = kind_vote[e.kind]
            tv.append((e.text, v))
            for i, w in ic["type_votes"][v].items():
                votes[i] += ic["type_weight"] * w
    side = [e for e in ents if e.kind in ("drug", "class")]
    rule, qualifiers = None, []
    if ic["two_drug_rule"] and len(side) >= 2:
        probs = {i: (1.0 if i == "interaction" else 0.0) for i in names}
        rule = "two_drug_rule"
        qualifiers = [e.text for e in ents if e.kind not in ("drug", "class")]
    elif sum(votes.values()) > 0:
        tot = sum(votes.values())
        probs = {i: round(v / tot, 4) for i, v in votes.items()}
    else:
        probs = {i: round(1 / len(names), 4) for i in names}
        rule = "no_signal"
    top = max(names, key=lambda i: (probs[i], -names.index(i))) if rule != "no_signal" else None
    h, basis = hop_estimate(ents, ic["hops"])
    return IntentEstimate(probs, top, votes, {i: c for i, c in cues.items() if c}, tv, rule, h, basis, ents,
                          qualifiers, cfg["version"])


def check(linker: Linker, cfg: dict) -> dict:
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    res, n_ok = [], 0
    for q in dev["queries"]:
        lq = linker.link(q["text"])
        est = estimate(q["text"], lq, cfg)
        fails = []
        if "expect_intent" in q:
            second = max((v for k, v in est.probs.items() if k != q["expect_intent"]), default=0.0)
            if est.top != q["expect_intent"]:
                fails.append(f"top {est.top} != {q['expect_intent']}")
            elif est.probs[q["expect_intent"]] <= second:     # a tie is not a pass
                fails.append(f"p({q['expect_intent']}) = {est.probs[q['expect_intent']]} ties another intent")
            elif est.probs[q["expect_intent"]] < q.get("expect_intent_p", 0.0):
                fails.append(f"p({q['expect_intent']}) = {est.probs[q['expect_intent']]} < {q['expect_intent_p']}")
        for i in q.get("expect_split", []):
            if est.probs[i] < 0.25:
                fails.append(f"p({i}) = {est.probs[i]} < 0.25")
        if "expect_hops" in q and est.hops != q["expect_hops"]:
            fails.append(f"hops {est.hops} != {q['expect_hops']}")
        ok = not fails
        n_ok += ok
        res.append({"id": q["id"], "text": q["text"], "ok": ok, "fails": fails, "probs": est.probs,
                    "rule": est.rule, "hops": est.hops, "hop_basis": est.hop_basis, "cues": est.cues,
                    "type_votes": est.type_votes, "qualifiers": est.qualifiers,
                    "entities": [(e.text, e.kind) for e in est.entities]})
        p = " ".join(f"{k[:5]}={v:.2f}" for k, v in est.probs.items() if v > 0)
        log.info("%s %-4s %-62s %s | hops %s (%s)%s", "PASS" if ok else "FAIL", q["id"], q["text"][:62], p,
                 est.hops, est.hop_basis, f" | {est.rule}" if est.rule else "")
        log.info("        entities %s; cues %s; type votes %s%s", [(e.text, e.kind) for e in est.entities],
                 {k: len(v) for k, v in est.cues.items()}, est.type_votes,
                 f"; qualifiers {est.qualifiers}" if est.qualifiers else "")
        if fails:
            log.info("        %s", "; ".join(fails))
    summary = {"config_version": cfg["version"], "dev_queries_version": dev["version"], "queries": len(res),
               "passed": n_ok, "results": res}
    with open(RETRIEVAL / "intent_check.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    log.info("development queries: %d / %d pass (intent and hops)", n_ok, len(res))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("query", nargs="?")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    start_logging(log)
    cfg = load_config()
    linker = Linker(cfg)
    if a.check:
        check(linker, cfg)
    if a.query:
        print(json.dumps(estimate(a.query, linker.link(a.query), cfg).to_dict(), indent=2, default=str))


if __name__ == "__main__":
    main()
