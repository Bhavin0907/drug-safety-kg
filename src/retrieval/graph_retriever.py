"""Phase 5 step 5.5: graph retriever (Novelty 3, graph channel; scores from Novelty 2, provenance Novelty 1).

Input: the linked question (step 5.3) and its intent estimate (step 5.4). Output: candidate claims, each with
its graph score S_graph, the evidence groups and paths behind it, every edge with its full provenance and
confidence components, and h_g, the edge count of its shortest evidence path. No answer is generated.

A claim is (family, subject, object). The subject and object are entities of the question (a span may
resolve to several nodes, e.g. "MAO inhibitors" to the FDA, MeSH and DrugCentral DDI classes; the paths
of all of them are pooled into one claim, and evidence de-duplication counts shared source records once).

Families are retrieved for every intent with p(i|q) >= graph.min_intent_p. Per family and question shape:

  interaction        drug-drug       Phase 4 interaction shapes (direct, class-mediated): 1 or 3 edges
                     drug-class      graph.patterns.drug_class_interaction: 2 edges
                     class-class     graph.patterns.class_class_interaction: 1 edge
                     one drug        its top_k interaction claims from the Phase 4 claim table
  adverse_reaction   drug-reaction   direct CAUSES (SIDER) and REPORTED_WITH (FAERS) edges: 1 edge
                     class-reaction  graph.patterns.class_reaction: 2 edges
                     one drug / one reaction   top_k claims from the Phase 4 table
  contraindication   as adverse_reaction, with CONTRAINDICATED_IN and conditions
  mechanism          drug            TARGETS edges with is_moa and IN_CLASS memberships of MoA / EPC classes
                     drug-target     the drug's is_moa TARGETS edges to that target
                     one target      drugs with an is_moa TARGETS edge to it

Every claim is scored by src/kg/scoring.score_paths (path confidence = product of c(e); noisy-OR over the
de-duplicated evidence groups; per-source cap), so Phase 4 and Phase 5 cannot disagree on a score. A claim
that is also in the Phase 4 claim table (claim_scores.parquet) must re-score to the same value within
graph.score_tolerance, or the run stops. A question shape not listed above returns no claims and says so
(status unsupported_shape); a linked drug outside the graph returns none and says so (drug_not_in_graph).

h_g is a diagnostic: alpha(q) uses the estimate h_hat from the question (step 5.4), never h_g (phase-5.md).
E, the graph evidence strength used by alpha, is the expectation over the intent distribution of the best
S_graph per retrieved family, E = sum_f p(f|q) E_f / sum_f p(f|q) (0 if no claims); the plain maximum E_max
is kept beside it. Claims are ranked by p(f|q) * S_graph.

Near-match claims (graph.near_match): for a drug-object question, the objects the subject drug already has
edges to are compared with the question's object phrase by SapBERT; up to max_per_question at or above the
threshold become claims marked near_match, with the similarity recorded. They are scored at the matched
node's own confidence, unmodified (a cosine is not a calibrated probability), and never enter E. Reaction, condition and target nodes of one span
are separate claims (distinct terms); only drug-side nodes of one span are pooled (one class concept held in
several vocabularies). A drug mention suppressed by a Phase 2 rule (e.g. placebo) is reported in status.

CLI:  python -m src.retrieval.graph_retriever "Does fluconazole increase warfarin levels?"
      python -m src.retrieval.graph_retriever --check  (config/dev_queries.yaml; invariants and diagnostics;
                                                         logs/retrieval_graph.log, .../graph_check.json)
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import asdict, dataclass, field

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import get_logger, start_logging
from src.kg import paths as P
from src.kg import scoring as S
from src.kg.common import KG, claim_edge, configuration, driver, tagged
from src.retrieval.common import RETRIEVAL, load_config
from src.retrieval.intent import IntentEstimate, entities, estimate
from src.retrieval.link import DEV_QUERIES, Linker, LinkedQuery

log = get_logger("retrieval_graph")
POOLED = {"Drug", "DrugClass"}   # nodes of one span pooled into one claim (merged forms; one class concept)
REQUIRED = ["edge_id", "source", "source_version", "source_date"]   # provenance every returned edge must carry
TABLE_FAMILY = {"interaction": ("interaction", "Drug", "Drug"),
                "adverse_reaction": ("adverse_reaction", "Drug", "Reaction"),
                "contraindication": ("contraindication", "Drug", "Condition")}
DIRECT_TYPES = {"adverse_reaction": (["CAUSES", "REPORTED_WITH"], "Reaction"),
                "contraindication": (["CONTRAINDICATED_IN"], "Condition")}
OBJECT_KIND = {"adverse_reaction": {"reaction", "reaction_or_condition"},
               "contraindication": {"condition", "reaction_or_condition"},
               "mechanism": {"target"}}


@dataclass
class EntityRef:
    text: str | None
    label: str
    keys: list[str]
    names: list[str]


@dataclass
class ClaimCandidate:
    family: str
    shape: str                       # drug_drug, drug_class, class_class, drug_object, class_object, ...
    subject: EntityRef
    object: EntityRef
    score: float                     # S_graph (Phase 4 propagation)
    best_path: float
    n_paths: int
    n_groups: int
    per_source: dict
    h_g: int | None                  # edges of the shortest evidence path
    complete: bool                   # path enumeration not capped or timed out
    in_phase4_table: bool
    groups: list[dict] = field(default_factory=list)
    intent_p: float = 0.0            # p(family | q)
    match: str = "exact"             # exact | near_match
    similarity: float | None = None  # near_match: SapBERT cosine between the question phrase and the node name
    near_of: str | None = None       # near_match: the question phrase it stands in for


@dataclass
class GraphResult:
    query: str
    families: list[str]
    claims: list[ClaimCandidate]
    E: float                         # sum_f p(f|q) E_f / sum_f p(f|q) over retrieved families (0 if none)
    E_max: float                     # max S_graph over all candidates
    E_by_family: dict[str, float]    # E_f = max S_graph among the family's candidates
    h_hat: int | None
    h_g_top: int | None              # h_g of the highest-scoring claim
    status: list[str]                # drug_not_in_graph, unsupported_shape:<family>, no_claims, ...
    seconds: float
    config_version: str = ""
    side_refs: list[EntityRef] = field(default_factory=list)   # the question's drug-side entities
    obj_refs: list[EntityRef] = field(default_factory=list)    # its object entities (one node each)

    def to_dict(self) -> dict:
        return asdict(self)


def _group_dict(g: P.EvidenceGroup, gs: S.GroupScore) -> dict:
    r = g.representative
    return {"path_confidence": gs.path_confidence, "source": gs.source,
            "assertion_confidence": gs.assertion_confidence, "inference_factor": gs.inference_factor,
            "evidence_key": g.key, "members": len(g.members),
            "path": {"signature": r.signature, "edges_n": r.edges_n, "shape": r.shape, "kind": r.kind,
                     "nodes": [asdict(n) for n in r.nodes],
                     "edges": [{"type": e.type, "traversed": e.traversed, "from": e.from_key, "to": e.to_key,
                                **e.core, **e.components, "properties": e.properties} for e in r.edges]},
            "collapsed": [m.signature for m in g.members if m is not r]}


class GraphRetriever:
    def __init__(self, cfg: dict | None = None, linker: Linker | None = None):
        self.cfg = cfg or load_config()
        self.linker = linker             # its SapBERT model is used for near-match claims
        self._name_vec: dict[str, "np.ndarray"] = {}     # in memory only (MedDRA names)
        self.gc = self.cfg["graph"]
        self.pcfg = P.load_config()
        self.scfg = S.load_scoring()
        self.mcfg = dict(self.scfg, assertion_types=self.gc["mechanism"]["assertion_types"])
        t = pd.read_parquet(tagged(KG / "claim_scores.parquet"), columns=["family", "a_key", "a_name", "b_key", "b_name",
                                                                    "score"])
        self.table = {f: g.drop(columns="family") for f, g in t.groupby("family")}
        self.table_index = {f: {(a, b): s for a, b, s in zip(g.a_key, g.b_key, g.score)} for f, g in self.table.items()}
        self.driver = driver()
        log.info("graph retriever ready: claim table %s; paths %s; scoring %s",
                 {f: len(g) for f, g in self.table.items()}, self.pcfg["version"], self.scfg["version"])

    def close(self):
        self.driver.close()

    # ---- scoring one claim from its paths ----
    def _claim(self, family, shape, subj: EntityRef, obj: EntityRef, paths: list[P.Path], complete: bool,
               scfg=None) -> ClaimCandidate | None:
        if not paths:
            return None
        scfg = scfg or self.scfg
        cs = S.score_paths(paths, self.pcfg, scfg)
        groups = P.dedup(paths, self.pcfg)
        gscore = {tuple(g.edge_ids): g for g in cs.groups}
        gd = [_group_dict(g, gscore[tuple(e.core["edge_id"] for e in g.representative.edges)]) for g in groups]
        gd.sort(key=lambda x: (-x["path_confidence"], x["path"]["signature"]))
        in_table = False
        if family in TABLE_FAMILY and len(subj.keys) == 1 and len(obj.keys) == 1 and subj.label == "Drug" \
                and obj.label == TABLE_FAMILY[family][2]:
            a, b = subj.keys[0], obj.keys[0]
            if family == "interaction":
                a, b = sorted([a, b])
            ref = self.table_index[family].get((a, b))
            if ref is not None:
                in_table = True
                if abs(ref - cs.score) > self.gc["score_tolerance"]:
                    raise AssertionError(f"{family} {a}-{b}: re-scored {cs.score} != Phase 4 table {ref}")
        return ClaimCandidate(family, shape, subj, obj, cs.score, cs.best_path, len(paths), len(groups),
                              cs.per_source, min(g.representative.edges_n for g in groups), complete, in_table, gd)

    def _paths(self, s, a: P.NodeRef, b: P.NodeRef, *, patterns=None, rel_types=None, max_edges=1, keep=None):
        ps = P.enumerate_paths(s, a, b, patterns=patterns, rel_types=rel_types, max_edges=max_edges,
                               max_paths=self.gc["max_paths"])
        paths = [p for p in ps.paths if keep is None or keep(p)]
        return paths, ps.complete

    def _pooled(self, s, subj: EntityRef, obj: EntityRef, **kw):
        out, complete = [], True
        for a in subj.keys:
            for b in obj.keys:
                if (subj.label, a) == (obj.label, b):
                    continue
                ps, c = self._paths(s, P.NodeRef(subj.label, a), P.NodeRef(obj.label, b), **kw)  # kw may hold keep
                out += ps
                complete &= c
        seen, uniq = set(), []                     # the same path can be found from two class nodes of a span
        for p in out:
            k = tuple(e.core["edge_id"] for e in p.edges)
            if k not in seen:
                seen.add(k)
                uniq.append(p)
        return uniq, complete

    # ---- per family ----
    def _interaction(self, s, side: list[EntityRef], status: list[str]) -> list[ClaimCandidate]:
        out = []
        if len(side) >= 2:
            for i in range(len(side)):
                for j in range(i + 1, len(side)):
                    a, b = side[i], side[j]
                    if a.label == "DrugClass" and b.label == "Drug":
                        a, b = b, a
                    if a.label == b.label == "Drug":
                        paths, comp = [], True
                        for x in a.keys:
                            for y in b.keys:
                                ps = P.interaction_paths(s, P.NodeRef("Drug", x), P.NodeRef("Drug", y), self.pcfg,
                                                         max_paths=self.gc["max_paths"])
                                paths += ps.paths
                                comp &= ps.complete
                        c = self._claim("interaction", "drug_drug", a, b, paths, comp)
                    elif a.label == "Drug":
                        paths, comp = self._pooled(s, a, b, patterns=self.gc["patterns"]["drug_class_interaction"],
                                                   max_edges=2)
                        c = self._claim("interaction", "drug_class", a, b, paths, comp)
                    else:
                        paths, comp = self._pooled(s, a, b, patterns=self.gc["patterns"]["class_class_interaction"],
                                                   max_edges=1)
                        c = self._claim("interaction", "class_class", a, b, paths, comp)
                    if c:
                        out.append(c)
        elif len(side) == 1 and side[0].label == "Drug":
            out += self._from_table(s, "interaction", side[0], None)
        elif len(side) == 1:
            status.append("unsupported_shape:interaction:one_class")
        return out

    def _from_table(self, s, family: str, subj: EntityRef | None, obj: EntityRef | None) -> list[ClaimCandidate]:
        """Top claims of one entity from the Phase 4 table, re-scored from their live paths."""
        t = self.table[family]
        t = t[t.score > 0]
        if subj is not None:
            sel = t[t.a_key.isin(subj.keys) | (t.b_key.isin(subj.keys) if family == "interaction" else False)]
        else:
            sel = t[t.b_key.isin(obj.keys)]
        sel = sel.sort_values(["score", "a_key", "b_key"], ascending=[False, True, True]).head(self.gc["top_k"])
        out = []
        for r in sel.itertuples(index=False):
            if family == "interaction":
                me, other = (r.a_key, r.b_key) if r.a_key in subj.keys else (r.b_key, r.a_key)
                oname = r.b_name if other == r.b_key else r.a_name
                sub = EntityRef(subj.text, "Drug", [me], [r.a_name if me == r.a_key else r.b_name])
                ob = EntityRef(None, "Drug", [other], [oname])
                ps = P.interaction_paths(s, P.NodeRef("Drug", me), P.NodeRef("Drug", other), self.pcfg,
                                         max_paths=self.gc["max_paths"])
                c = self._claim(family, "drug_drug", sub, ob, ps.paths, ps.complete)
            else:
                types, olab = DIRECT_TYPES[family]
                sub = EntityRef(subj.text if subj else None, "Drug", [r.a_key], [r.a_name])
                ob = EntityRef(obj.text if obj else None, olab, [r.b_key], [r.b_name])
                paths, comp = self._paths(s, P.NodeRef("Drug", r.a_key), P.NodeRef(olab, r.b_key), rel_types=types)
                c = self._claim(family, "drug_object" if subj else "object_drug", sub, ob, paths, comp)
            if c:
                out.append(c)
        return out

    def _direct(self, s, family, side, objs, status) -> list[ClaimCandidate]:
        types, olab = DIRECT_TYPES[family]
        objs = [o for o in objs if o.label == olab]
        out = []
        if len(side) == 1 and objs:
            subj = side[0]
            for o in objs:
                if subj.label == "Drug":
                    paths, comp = self._pooled(s, subj, o, rel_types=types, max_edges=1)
                    c = self._claim(family, "drug_object", subj, o, paths, comp)
                else:
                    pat = self.gc["patterns"]["class_reaction" if family == "adverse_reaction" else "class_condition"]
                    paths, comp = self._pooled(s, subj, o, patterns=pat, max_edges=2)
                    c = self._claim(family, "class_object", subj, o, paths, comp)
                if c:
                    out.append(c)
        elif len(side) == 1 and side[0].label == "Drug":
            out += self._from_table(s, family, side[0], None)
        elif not side and objs:
            for o in objs:
                out += self._from_table(s, family, None, o)
        elif side:
            status.append(f"unsupported_shape:{family}:one_class")
        return out

    def _mechanism(self, s, side, objs, status) -> list[ClaimCandidate]:
        mc = self.gc["mechanism"]
        moa = lambda p: (not mc["targets_is_moa"]) or bool(p.edges[0].properties.get("is_moa"))
        out = []
        drugs = [e for e in side if e.label == "Drug"]
        targets = [o for o in objs if o.label == "Target"]
        with_types = set(mc["class_types"])
        for d in drugs:
            for k in d.keys:
                rows = s.run("MATCH (:Drug {rxcui: $k})-[t:TARGETS {is_moa: true}]->(x:Target) "
                             f"WHERE {claim_edge('t')} RETURN DISTINCT x.target_id AS key, x.name AS name ORDER BY key", k=k).data()
                if targets:
                    tk = {t for o in targets for t in o.keys}
                    rows = [r for r in rows if r["key"] in tk]
                for r in rows:
                    o = EntityRef(None, "Target", [r["key"]], [r["name"]])
                    paths, comp = self._paths(s, P.NodeRef("Drug", k), P.NodeRef("Target", r["key"]),
                                              rel_types=["TARGETS"], keep=moa)
                    c = self._claim("mechanism", "drug_target", EntityRef(d.text, "Drug", [k], d.names), o, paths,
                                    comp, scfg=self.mcfg)
                    if c:
                        out.append(c)
                if targets:
                    continue
                rows = s.run("MATCH (:Drug {rxcui: $k})-[i:IN_CLASS]->(x:DrugClass) WHERE i.class_type IN $t "
                             f"AND {claim_edge('i')} RETURN DISTINCT x.class_id AS key, x.name AS name ORDER BY key", k=k,
                             t=sorted(with_types)).data()
                for r in rows:
                    o = EntityRef(None, "DrugClass", [r["key"]], [r["name"]])
                    paths, comp = self._paths(s, P.NodeRef("Drug", k), P.NodeRef("DrugClass", r["key"]),
                                              rel_types=["IN_CLASS"],
                                              keep=lambda p: p.edges[0].properties.get("class_type") in with_types)
                    c = self._claim("mechanism", "drug_class", EntityRef(d.text, "Drug", [k], d.names), o, paths,
                                    comp, scfg=self.mcfg)
                    if c:
                        out.append(c)
        if not drugs and targets:
            for o in targets:
                rows = s.run("MATCH (d:Drug)-[m:TARGETS {is_moa: true}]->(:Target {target_id: $t}) "
                             f"WHERE {claim_edge('m')} RETURN DISTINCT d.rxcui AS key, d.name AS name ORDER BY key", t=o.keys[0]).data()
                for r in rows[: self.gc["top_k"]]:
                    paths, comp = self._paths(s, P.NodeRef("Drug", r["key"]), P.NodeRef("Target", o.keys[0]),
                                              rel_types=["TARGETS"], keep=moa)
                    c = self._claim("mechanism", "target_drug", EntityRef(None, "Drug", [r["key"]], [r["name"]]),
                                    o, paths, comp, scfg=self.mcfg)
                    if c:
                        out.append(c)
        if not drugs and not targets:
            status.append("unsupported_shape:mechanism:no_drug_or_target")
        return out

    # ---- near-match claims ----
    def _vectors(self, names: list[str]) -> np.ndarray:
        model = self.linker._embedding()[0]
        todo = [n for n in dict.fromkeys(names) if n not in self._name_vec]
        if todo:
            v = model.encode(todo, batch_size=256, normalize_embeddings=True, convert_to_numpy=True)
            self._name_vec.update(zip(todo, v))
        return np.vstack([self._name_vec[n] for n in names])

    def _near(self, s, fams, side, objs, taken) -> list[ClaimCandidate]:
        nm = self.gc["near_match"]
        if not nm["enabled"] or self.linker is None:
            return []
        cands = []
        for f in fams:
            if f not in nm["families"]:
                continue
            types, olab = DIRECT_TYPES[f]
            phrases = sorted({o.text for o in objs if o.label == olab and o.text})
            for d in [r for r in side if r.label == "Drug"]:
                for k in d.keys:
                    q = near_query(types, olab)
                    nb = [r for r in s.run(q, k=k).data() if (f, k, r["key"]) not in taken and r["name"]]
                    if not nb or not phrases:
                        continue
                    V = self._vectors([r["name"].lower() for r in nb])
                    Q = self._vectors([p.lower() for p in phrases])
                    sims = Q @ V.T
                    for i, ph in enumerate(phrases):
                        for j in np.where(sims[i] >= nm["threshold"])[0]:
                            cands.append((round(float(sims[i, j]), 4), f, d, k, nb[j], ph))
        cands.sort(key=lambda c: (-c[0], c[1], c[3], c[4]["key"]))
        out, seen = [], set()
        for sim, f, d, k, node, ph in cands:
            if (f, k, node["key"]) in seen:
                continue
            seen.add((f, k, node["key"]))
            types, olab = DIRECT_TYPES[f]
            paths, comp = self._paths(s, P.NodeRef("Drug", k), P.NodeRef(olab, node["key"]), rel_types=types)
            c = self._claim(f, "drug_object", EntityRef(d.text, "Drug", [k], d.names),
                            EntityRef(None, olab, [node["key"]], [node["name"]]), paths, comp)
            if c:
                c.match, c.similarity, c.near_of = "near_match", sim, ph
                out.append(c)
            if len(out) >= nm["max_per_question"]:
                break
        return out

    # ---- main entry ----
    def retrieve(self, lq: LinkedQuery, est: IntentEstimate) -> GraphResult:
        t0 = time.time()
        status = [f"suppressed_drug_mention:{x['text']}:{x['rule']}" for x in lq.suppressed
                  if x["entity_type"] == "DRUG"]
        refs = []
        for e in entities(lq):
            ls = [l for l in lq.links if l.in_graph and e.start <= l.start and l.end <= e.end]
            by = {}
            for l in ls:
                by.setdefault(l.node_label, {})[l.node_key] = l
            if e.kind == "drug" and "Drug" not in by:
                status.append(f"drug_not_in_graph:{e.text}")
                continue
            for lab, nodes in by.items():
                if lab in POOLED:
                    refs.append((e, EntityRef(e.text, lab, sorted(nodes), [])))
                else:                       # distinct reaction / condition / target nodes are distinct claims
                    refs += [(e, EntityRef(e.text, lab, [k], [])) for k in sorted(nodes)]
        names = self._names([r for _, r in refs])
        for _, r in refs:
            r.names = [names.get((r.label, k)) for k in r.keys]
        side = [r for e, r in refs if e.kind in ("drug", "class") and r.label in ("Drug", "DrugClass")]
        # one entity per span on the drug side: a drug span wins over its class readings
        by_span = {}
        for e, r in refs:
            if r in side:
                by_span.setdefault((e.start, e.end), []).append(r)
        side = [next((r for r in rs if r.label == "Drug"), rs[0]) for rs in by_span.values()]
        objs = [r for e, r in refs if r.label in ("Reaction", "Condition", "Target")]

        fams = [i for i, p in est.probs.items() if p >= self.gc["min_intent_p"]] if est.rule != "no_signal" else []
        if est.rule == "no_signal":
            status.append("no_intent_signal")
        claims = []
        with self.driver.session() as s:
            for f in fams:
                if f == "interaction":
                    claims += self._interaction(s, side, status)
                elif f in DIRECT_TYPES:
                    claims += self._direct(s, f, side, objs, status)
                elif f == "mechanism":
                    claims += self._mechanism(s, side, objs, status)
            taken = {(c.family, a, b) for c in claims for a in c.subject.keys for b in c.object.keys}
            claims += self._near(s, fams, side, objs, taken)
        for c in claims:
            bad = [e["edge_id"] for g in c.groups for e in g["path"]["edges"] if any(e.get(k) is None for k in REQUIRED)
                   or e.get("confidence") is None]
            if bad:
                raise AssertionError(f"edges without provenance or confidence: {bad[:3]}")
        pf = {f: est.probs[f] for f in fams}
        for c in claims:
            c.intent_p = pf[c.family]
        # rank by p(family | q) * S_graph, then S_graph: a contraindication scoring 0.881 must not outrank an
        # adverse reaction in a question that is 0.75 about adverse reactions only because DrugCentral scores high
        claims.sort(key=lambda c: (-c.intent_p * c.score, -c.score, c.family, c.subject.keys, c.object.keys))
        if not claims:
            status.append("no_claims")
        exact = [c for c in claims if c.match == "exact"]        # near-match claims never enter E
        efam = {f: max((c.score for c in exact if c.family == f), default=0.0) for f in fams}
        tot = sum(pf.values())
        E = sum(pf[f] * efam[f] for f in fams) / tot if tot else 0.0      # expectation over the intent distribution
        return GraphResult(lq.query, fams, claims, E, max(efam.values(), default=0.0), efam, est.hops,
                           claims[0].h_g if claims else None, status, round(time.time() - t0, 2), self.cfg["version"],
                           side, objs)

    def claim_for(self, family: str, subj: EntityRef, obj: EntityRef) -> ClaimCandidate | None:
        """The graph claim for one (subject, object) pair proposed by the text channel, scored from its live
        paths, or None if the graph holds no evidence for it. Used so that a pair the graph holds but did not
        rank in its top_k is labelled graph_and_text with its real S_graph, never text_only."""
        with self.driver.session() as s:
            if family == "interaction" and subj.label == obj.label == "Drug":
                ps = P.interaction_paths(s, P.NodeRef("Drug", subj.keys[0]), P.NodeRef("Drug", obj.keys[0]),
                                         self.pcfg, max_paths=self.gc["max_paths"])
                return self._claim(family, "drug_drug", subj, obj, ps.paths, ps.complete)
            if family == "interaction" and subj.label == "Drug" and obj.label == "DrugClass":
                paths, comp = self._pooled(s, subj, obj, patterns=self.gc["patterns"]["drug_class_interaction"],
                                           max_edges=2)
                return self._claim(family, "drug_class", subj, obj, paths, comp)
            if family in DIRECT_TYPES and subj.label == "Drug" and obj.label == DIRECT_TYPES[family][1]:
                paths, comp = self._pooled(s, subj, obj, rel_types=DIRECT_TYPES[family][0], max_edges=1)
                return self._claim(family, "drug_object", subj, obj, paths, comp)
            if family == "mechanism" and subj.label == "Drug" and obj.label in ("Target", "DrugClass"):
                mc = self.gc["mechanism"]
                if obj.label == "Target":
                    keep = lambda p: bool(p.edges[0].properties.get("is_moa"))
                    paths, comp = self._pooled(s, subj, obj, rel_types=["TARGETS"], max_edges=1, keep=keep)
                else:
                    keep = lambda p: p.edges[0].properties.get("class_type") in set(mc["class_types"])
                    paths, comp = self._pooled(s, subj, obj, rel_types=["IN_CLASS"], max_edges=1, keep=keep)
                return self._claim(family, "drug_" + obj.label.lower(), subj, obj, paths, comp, scfg=self.mcfg)
        return None

    def _names(self, refs: list[EntityRef]) -> dict:
        out = {}
        with self.driver.session() as s:
            for lab in {r.label for r in refs}:
                keys = sorted({k for r in refs if r.label == lab for k in r.keys})
                q = f"MATCH (n:{lab}) WHERE n.{P.KEYS[lab]} IN $k RETURN n.{P.KEYS[lab]} AS k, n.{P.NAMES[lab]} AS n"
                out.update({(lab, r["k"]): r["n"] for r in s.run(q, k=keys)})
        return out


def near_query(types: list[str], olab: str) -> str:
    """Objects one claim edge of the given types away from a drug ($k), for near matching."""
    return (f"MATCH (:Drug {{rxcui: $k}})-[e:{'|'.join(types)}]->(x:{olab}) WHERE {claim_edge('e')} "
            f"RETURN DISTINCT x.{P.KEYS[olab]} AS key, x.{P.NAMES[olab]} AS name ORDER BY key")


def check(linker: Linker, gr: GraphRetriever, cfg: dict) -> dict:
    """Invariants (provenance, Phase 4 agreement, h_g >= h_hat) and diagnostics over the development questions."""
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    res = []
    for q in dev["queries"]:
        lq = linker.link(q["text"])
        est = estimate(q["text"], lq, cfg)
        r = gr.retrieve(lq, est)
        below = [c for c in r.claims if est.hops is not None and c.h_g is not None and c.h_g < est.hops]
        res.append({"id": q["id"], "text": q["text"], "families": r.families, "n_claims": len(r.claims),
                    "E": r.E, "E_max": r.E_max, "E_by_family": r.E_by_family, "h_hat": r.h_hat, "h_g_top": r.h_g_top,
                    "status": r.status, "seconds": r.seconds,
                    "in_phase4_table": sum(c.in_phase4_table for c in r.claims),
                    "incomplete": sum(not c.complete for c in r.claims), "h_g_below_h_hat": len(below),
                    "top": [(c.family, c.shape, c.subject.names, c.object.names, round(c.score, 4), c.h_g,
                             c.n_groups, sorted(c.per_source)) for c in r.claims[:5]],
                    "near_match": [(c.family, c.subject.names, c.near_of, c.object.names, c.similarity,
                                    round(c.score, 4)) for c in r.claims if c.match == "near_match"]})
        log.info("%-4s %-60s E=%.3f (max %.3f) h_hat=%s h_g=%s claims=%d (%s) %.1fs%s", q["id"], q["text"][:60], r.E, r.E_max, r.h_hat,
                 r.h_g_top, len(r.claims), ",".join(r.families), r.seconds, f" | {r.status}" if r.status else "")
        for c in [c for c in r.claims if c.match == "near_match"]:
            log.info("        near_match %-16s %s: %r -> %s (sim %.3f)  S=%.3f", c.family, c.subject.names[:1],
                     c.near_of, c.object.names[:1], c.similarity, c.score)
        for c in [c for c in r.claims if c.match == "exact"][:3]:
            log.info("        %-16s %-12s %s -> %s  p=%.2f S=%.3f h_g=%s groups=%d sources=%s", c.family, c.shape,
                     c.subject.names[:2], c.object.names[:2], c.intent_p, c.score, c.h_g, c.n_groups, sorted(c.per_source))
    summary = {"config_version": cfg["version"], "dev_queries_version": dev["version"], "queries": len(res),
               "with_claims": sum(r["n_claims"] > 0 for r in res),
               "claims_rescored_against_phase4": sum(r["in_phase4_table"] for r in res),
               "claims_incomplete": sum(r["incomplete"] for r in res),
               "claims_h_g_below_h_hat": sum(r["h_g_below_h_hat"] for r in res),
               "h_hat_vs_h_g_top": pd.Series([f"{r['h_hat']}->{r['h_g_top']}" for r in res]).value_counts().to_dict(),
               "results": res}
    with open(tagged(RETRIEVAL / "graph_check.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    log.info("questions with claims %d / %d; claims re-scored against Phase 4 %d (all agree); incomplete %d; "
             "h_g < h_hat %d; h_hat -> h_g(top) %s", summary["with_claims"], len(res),
             summary["claims_rescored_against_phase4"], summary["claims_incomplete"],
             summary["claims_h_g_below_h_hat"], summary["h_hat_vs_h_g_top"])
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("query", nargs="?")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
    cfg = load_config()
    linker = Linker(cfg)
    gr = GraphRetriever(cfg, linker)
    try:
        if a.check:
            check(linker, gr, cfg)
        if a.query:
            lq = linker.link(a.query)
            print(json.dumps(gr.retrieve(lq, estimate(a.query, lq, cfg)).to_dict(), indent=2, default=str))
    finally:
        gr.close()


if __name__ == "__main__":
    main()
