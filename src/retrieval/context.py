"""Phase 5 step 5.7: the context package, the output of Work 1 (Novelties 1-3).

One deterministic JSON package per question, built from the hybrid retriever (step 5.6) with no LLM. It
is what Work 2 receives. It contains:
  stamp      config versions (retrieval, confidence, paths, scoring), model revisions, corpus checksum,
             passage-link set, git commit and whether the working tree differed from it
  analysis   linked entities with method and score, suppressed spans and unlinked phrases, intent
             distribution, h_hat, h_g of the top claim, E (and E_max, E_f), alpha and each term of it
  claims     the top_k claims by p(family|q) * S, each with S_graph, S_vector, S, rank and status
             (graph_and_text | graph_only | text_only); its evidence groups -> representative path -> edges,
             every edge with its full Phase 4 provenance (config context.provenance_fields); path confidence,
             per-source noisy-OR, cap and contribution; collapsed duplicate paths; supporting passages with
             label provenance, dense similarity, S_vector and BM25 score; conflict markers and caveats
  passages   the best passages of the question's pool, attached to no claim
  subgraph   the de-duplicated nodes and edges of the claims' evidence paths, for visualisation
  text       a fixed-template plain-text rendering, with graph facts, text-only claims and label passages
             in separate sections

Conflict markers are surfaced, never resolved; nothing in them changes a score or a rank:
  absence_evidence                FAERS shows no disproportionality (or an informative zero) for a pair
                                  another source asserts (Phase 4 absence rule; the edge's factor is shown)
  risk_level_disagreement         DrugCentral interaction rows for the claim give different risk levels
  indicated_and_contraindicated   the drug is also INDICATED_FOR the condition it is contraindicated in
Caveats are not disagreements between sources: Phase 4 flags on an edge (flag_rule), a near-match object,
and, for text_only claims, that the passages co-mention subject and object without the statement being
verified.

CLI:  python -m src.retrieval.context "Does fluconazole increase warfarin levels?" [--text] [--fixed]
      python -m src.retrieval.context --check   (development questions: provenance completeness, passage
                                                 text against the corpus, rank order, determinism, subgraph;
                                                 logs/retrieval_context.log, context_check.json and worked
                                                 examples in data/processed/retrieval/context_examples/)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import time

import yaml

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg import paths as P
from src.kg.common import claim_edge, tagged
from src.retrieval.bm25_index import load_index
from src.retrieval.common import RETRIEVAL, load_config
from src.retrieval.hybrid import Hybrid
from src.retrieval.link import DEV_QUERIES

log = get_logger("retrieval_context")
EXAMPLES = RETRIEVAL / "context_examples"
REQUIRED = ["edge_id", "source", "source_version", "source_date", "source_ref", "evidence_class",
            "extraction_method", "confidence", "confidence_params"]
PASSAGE_REQUIRED = ["passage_id", "set_id", "spl_id", "version", "effective_time", "section", "char_start",
                    "char_end", "text"]


def _git() -> dict:
    def run(*a):
        return subprocess.run(["git", *a], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    return {"commit": run("rev-parse", "HEAD"),
            "tracked_changes": bool(run("status", "--porcelain", "--untracked-files=no"))}


def _version(name: str) -> str:
    with open(REPO_ROOT / "config" / name, encoding="utf-8") as f:
        return yaml.safe_load(f)["version"]


def _digest(pkg: dict) -> str:
    body = {k: v for k, v in pkg.items() if k not in ("seconds", "stamp")}
    return hashlib.sha256(json.dumps(body, sort_keys=True, default=str).encode()).hexdigest()



def indication_query() -> str:
    """Affirmed INDICATED_FOR edges between drugs $a and conditions $b (for the indicated-and-contraindicated
    conflict); module-level so tests/test_negation_guard.py can run it."""
    return (f"MATCH (d:Drug)-[r:INDICATED_FOR]->(c:Condition) WHERE d.{P.KEYS['Drug']} IN $a "
            f"AND c.{P.KEYS['Condition']} IN $b AND {claim_edge('r')} RETURN r.edge_id AS edge_id, r.source AS source, "
            "r.source_ref AS source_ref, r.methods AS methods, r.evidence_tier AS evidence_tier, "
            "r.confidence AS confidence ORDER BY edge_id")


class ContextBuilder:
    def __init__(self, cfg: dict | None = None):
        self.cfg = cfg or load_config()
        self.cc = self.cfg["context"]
        self.h = Hybrid(self.cfg)
        self.bm25 = load_index()
        d = self.cfg["dense"]
        g = self.h.graph
        self.stamp = {"retrieval_config": self.cfg["version"], "confidence_config": _version("confidence.yaml"),
                      "paths_config": g.pcfg["version"], "scoring_config": g.scfg["version"],
                      "passage_links": self.h.vector.links_kind, "corpus_sha256": self.h.vector.meta["corpus_sha256"],
                      "query_encoder": [d["query_encoder"], d["query_revision"]],
                      "article_encoder": [self.h.vector.meta.get("model"), self.h.vector.meta.get("revision")],
                      **_git()}

    def close(self):
        self.h.close()

    # ---- pieces ----
    def _edge(self, e: dict) -> dict:
        out = {"type": e["type"], "traversed": e["traversed"], "from": e["from"], "to": e["to"]}
        out.update({k: e.get(k) for k in self.cc["provenance_fields"]})
        out["properties"] = e.get("properties", {})
        return out

    def _markers(self, c, groups: list[dict]) -> tuple[list[dict], list[dict]]:
        edges = [e for g in groups for e in g["path"]["edges"]]
        conflicts, caveats = [], []
        for e in edges:
            if e.get("absence_rule") not in (None, "none"):
                conflicts.append({"type": "absence_evidence", "edge_id": e["edge_id"], "asserting_source": e["source"],
                                  "rule": e["absence_rule"], "absence_factor": e["absence_factor"],
                                  "absence_ref": e.get("absence_ref")})
            if e.get("flag_rule"):
                caveats.append({"type": "flag", "edge_id": e["edge_id"], "source": e["source"],
                                "rules": list(e["flag_rule"]), "flag_factor": e["flag_factor"]})
        if c.family == "interaction":
            risk = {}
            for e in edges:
                r = (e.get("properties") or {}).get("ddi_risk")
                if e["source"] == "DrugCentral" and r is not None:
                    risk.setdefault(r, []).append(e["edge_id"])
            if len(risk) > 1:
                conflicts.append({"type": "risk_level_disagreement", "source": "DrugCentral",
                                  "levels": {k: sorted(set(v)) for k, v in sorted(risk.items())}})
        if c.family == "contraindication" and c.subject["label"] == "Drug" and c.object["label"] == "Condition":
            q = indication_query()
            with self.h.graph.driver.session() as s:
                ind = [dict(r) for r in s.run(q, a=c.subject["keys"], b=c.object["keys"])]
            if ind:
                conflicts.append({"type": "indicated_and_contraindicated", "indications": ind})
        if c.match == "near_match":
            caveats.append({"type": "near_match", "similarity": c.similarity,
                            "note": "object is a graph node near the question's phrase, not the phrase itself"})
        if c.status == "text_only":
            caveats.append({"type": "text_only", "note": "no graph evidence; passages mention subject and object "
                                                         "(identifier links), the statement is not verified"})
        return conflicts, caveats

    def _passage(self, p: dict, bm25) -> dict:
        keep = ["passage_id", "pidx", "set_id", "spl_id", "version", "effective_time", "section",
                "subsection_title", "char_start", "char_end", "title", "text", "is_highlights", "in_table",
                "is_combination", "sim", "s_vector"]
        out = {k: (None if isinstance(p.get(k), float) and p.get(k) != p.get(k) else p.get(k)) for k in keep}
        out["bm25"] = round(float(bm25[p["pidx"]]), 4)
        return out

    # ---- main entry ----
    def build(self, query: str, fixed: bool = False) -> dict:
        t0 = time.time()
        r = self.h.run(query, fixed=fixed)
        bm25 = self.bm25.get_scores(self._tokens(query))
        claims, nodes, sub_edges = [], {}, {}
        for rank, c in enumerate(r.claims[: self.cc["top_k_claims"]], 1):
            g = c.graph or {}
            all_groups = g.get("groups", [])
            conflicts, caveats = self._markers(c, all_groups)
            shown = []
            for grp in all_groups[: self.cc["groups_per_claim"]]:
                path = grp["path"]
                for n in path["nodes"]:
                    nodes[(n["label"], n["key"])] = None
                for e in path["edges"]:
                    sub_edges[e["edge_id"]] = {"edge_id": e["edge_id"], "type": e["type"], "from": e["from"],
                                               "to": e["to"], "source": e["source"], "confidence": e["confidence"]}
                shown.append({"source": grp["source"], "path_confidence": grp["path_confidence"],
                              "assertion_confidence": grp["assertion_confidence"], "evidence_key": grp["evidence_key"],
                              "members": grp["members"],
                              "path": {"signature": path["signature"], "edges_n": path["edges_n"],
                                       "shape": path["shape"], "kind": path["kind"], "nodes": path["nodes"],
                                       "edges": [self._edge(e) for e in path["edges"]]},
                              "collapsed": grp["collapsed"][: self.cc["collapsed_per_group"]],
                              "collapsed_total": len(grp["collapsed"])})
            for ref in (c.subject, c.object):
                for k in ref["keys"]:
                    nodes[(ref["label"], k)] = None
            claims.append({
                "rank": rank, "family": c.family, "status": c.status, "match": c.match,
                "similarity": c.similarity, "near_of": g.get("near_of"),
                "subject": {k: c.subject[k] for k in ("label", "keys", "names")},
                "object": {k: c.object[k] for k in ("label", "keys", "names")},
                "intent_p": c.intent_p, "s_graph": c.s_graph, "s_vector": c.s_vector, "s_fused": c.s_fused,
                "rank_score": c.rank_score, "h_g": c.h_g,
                "graph": ({"shape": g["shape"], "n_paths": g["n_paths"], "n_groups": g["n_groups"],
                           "best_path": g["best_path"], "per_source": g["per_source"], "complete": g["complete"],
                           "in_phase4_table": g["in_phase4_table"], "groups_shown": len(shown),
                           "groups": shown} if g else None),
                "passages": [self._passage(p, bm25) for p in c.support],
                "conflicts": conflicts, "caveats": caveats})
        cited = {p["pidx"] for c in claims for p in c["passages"]}
        names = self.h.graph._names([_Ref(lab, [k]) for lab, k in nodes]) if nodes else {}
        for c in claims:                         # names on path nodes, for the rendering and for readers
            for grp in (c["graph"] or {}).get("groups", []):
                grp["path"]["nodes"] = [{**n, "name": names.get((n["label"], n["key"]))} for n in grp["path"]["nodes"]]
        pkg = {
            "query": query, "stamp": self.stamp,
            "analysis": {"links": [{k: l[k] for k in ("text", "start", "end", "entity_type", "method", "score",
                                                     "matched_key", "node_label", "node_key", "in_graph",
                                                     "ambiguous", "has_label_passages")} for l in r.links],
                         **{k: r.analysis[k] for k in ("case_relaxed", "suppressed", "unlinked_phrases",
                                                       "dropped_nonhuman_targets", "drugs_not_in_graph",
                                                       "drugs_without_label", "vector_pool", "vector_pool_size")},
                         "intent": r.intent, "families": r.analysis["families"], "h_hat": r.h_hat,
                         "h_g_top": r.analysis["h_g_top"], "E": r.E, "E_max": r.analysis["E_max"],
                         "E_by_family": r.analysis["E_by_family"], "alpha": r.alpha, "alpha_terms": r.alpha_terms,
                         "fixed_baseline": r.fixed_baseline, "status": r.status, "claims_total": len(r.claims)},
            "claims": claims,
            "passages": [self._passage(p, bm25) for p in
                         [p for p in r.context if p["pidx"] not in cited][: self.cc["context_passages"]]],
            "subgraph": {"nodes": [{"label": lab, "key": k, "name": names.get((lab, k))}
                                   for lab, k in sorted(nodes)],
                         "edges": [sub_edges[k] for k in sorted(sub_edges)]},
        }
        pkg["text"] = render(pkg, self.cc)
        pkg["seconds"] = round(time.time() - t0, 2)
        return pkg

    def _tokens(self, query: str) -> list[str]:
        import bm25s
        b = self.cfg["bm25"]
        return bm25s.tokenize([query], lower=True, stopwords=b["stopwords"], return_ids=False,
                              show_progress=False)[0]


class _Ref:                      # minimal stand-in for EntityRef in GraphRetriever._names
    def __init__(self, label, keys):
        self.label, self.keys = label, keys


# ---------------------------------------------------------------- text rendering ----------------------------------

def _name(ref: dict) -> str:
    return " / ".join(ref["names"][:2]) + (" (+%d)" % (len(ref["names"]) - 2) if len(ref["names"]) > 2 else "") \
        if ref["names"] else " / ".join(ref["keys"][:2])


def _cut(t: str, n: int) -> str:
    t = " ".join(str(t).split())
    return t if len(t) <= n else t[: n - 3].rstrip() + "..."


def render(pkg: dict, cc: dict) -> str:
    a = pkg["analysis"]
    out = [f"QUESTION: {pkg['query']}"]
    intent = ", ".join(f"{k} {v:.2f}" for k, v in sorted(a["intent"].items(), key=lambda x: -x[1]) if v > 0)
    out.append(f"ANALYSIS: intent {intent}; estimated hops {a['h_hat']}; graph evidence E = {a['E']:.2f}; "
               f"graph weight alpha = {a['alpha']:.2f}")
    if a["status"]:
        out.append("NOTES: " + "; ".join(a["status"]))
    graph = [c for c in pkg["claims"] if c["status"] != "text_only"][: cc["render_claims"]]
    text = [c for c in pkg["claims"] if c["status"] == "text_only"][: cc["render_claims"]]
    out += ["", "== GRAPH FACTS (knowledge graph; each with its sources and confidence) =="]
    if not graph:
        out.append("(none)")
    for c in graph:
        out.append(f"[G{c['rank']}] {_name(c['subject'])} -- {c['family']} -- {_name(c['object'])}"
                   + (f" [near match, similarity {c['similarity']:.2f}]" if c["match"] == "near_match" else ""))
        out.append(f"      score {c['s_fused']:.2f} (graph {c['s_graph']:.2f}, label text {c['s_vector']:.2f}); "
                   f"{c['status'].replace('_', ' ')}; path length {c['h_g']} edge(s)")
        for grp in c["graph"]["groups"]:
            e = grp["path"]["edges"][0] if grp["path"]["edges_n"] == 1 else None
            via = "" if e else f" via {_chain(grp['path'])}"
            ref = e["source_ref"] if e else "; ".join(sorted({x["source_ref"] for x in grp["path"]["edges"]}))
            extra = ""
            if e and (e.get("properties") or {}).get("ddi_risk"):
                extra = f", risk {e['properties']['ddi_risk']}"
            out.append(f"      - {grp['source']} ({grp['path']['edges'][0]['evidence_class']}{extra}), "
                       f"confidence {grp['path_confidence']:.2f}{via}; {_cut(ref, 120)}")
        if c["graph"]["n_groups"] > len(c["graph"]["groups"]):
            out.append(f"      ({c['graph']['n_groups'] - len(c['graph']['groups'])} further evidence groups in the JSON)")
        for k in c["conflicts"]:
            out.append("      CONFLICT: " + _conflict(k))
        for k in c["caveats"]:
            if k["type"] == "flag":
                out.append(f"      caveat: {k['source']} edge flagged {', '.join(k['rules'])} "
                           f"(weight x{k['flag_factor']:.2f})")
        for p in c["passages"][: cc["render_passages_per_claim"]]:
            out.append(f"      label: {_cite(p)} \"{_cut(p['text'], cc['passage_chars'])}\"")
    out += ["", "== TEXT-ONLY CLAIMS (from label passages; not in the knowledge graph; not verified) =="]
    if not text:
        out.append("(none)")
    for c in text:
        out.append(f"[T{c['rank']}] {_name(c['subject'])} -- {c['family']} -- {_name(c['object'])}; "
                   f"label text score {c['s_vector']:.2f}")
        for p in c["passages"][: cc["render_passages_per_claim"]]:
            out.append(f"      label: {_cite(p)} \"{_cut(p['text'], cc['passage_chars'])}\"")
    out += ["", "== OTHER LABEL PASSAGES (retrieved by similarity only; not verified) =="]
    ps = pkg["passages"][: cc["render_context_passages"]]
    if not ps:
        out.append("(none)")
    for i, p in enumerate(ps, 1):
        out.append(f"[P{i}] {_cite(p)} \"{_cut(p['text'], cc['passage_chars'])}\"")
    return "\n".join(out)


def _chain(path: dict) -> str:
    # class nodes from different vocabularies often share a name, so their key is shown
    ns = [(n.get("name") or n["key"]) + (f" [{n['key']}]" if n["label"] == "DrugClass" else "") for n in path["nodes"]]
    out = ns[0]
    for e, n in zip(path["edges"], ns[1:]):
        t = e["type"]
        out += {"forward": f" -{t}-> ", "backward": f" <-{t}- "}.get(e["traversed"], f" -{t}- ") + n
    return out


def _cite(p: dict) -> str:
    sub = p.get("subsection_title")
    sec = p["section"] + (f": {sub}" if isinstance(sub, str) and sub.strip() else "")
    return f"[{p['title'].split(' | ')[0]} label, set {p['set_id']}, v{p['version']}, {p['effective_time']}, {sec}]"


def _conflict(k: dict) -> str:
    if k["type"] == "absence_evidence":
        return (f"FAERS absence evidence against the {k['asserting_source']} assertion ({k['rule']}; "
                f"weight x{k['absence_factor']:.2f})")
    if k["type"] == "risk_level_disagreement":
        return "DrugCentral rows disagree on risk level: " + ", ".join(
            f"{lvl} ({len(ids)})" for lvl, ids in k["levels"].items())
    if k["type"] == "indicated_and_contraindicated":
        src = sorted({x["source"] + (f" ({', '.join(x['methods'])})" if x.get("methods") else "")
                      for x in k["indications"]})
        return "the drug is also listed as indicated for this condition by " + ", ".join(src)
    return k["type"]


# ---------------------------------------------------------------- checks ------------------------------------------

def check(b: ContextBuilder) -> dict:
    import pandas as pd
    from src.retrieval.common import PASSAGES
    corpus = pd.read_parquet(PASSAGES, columns=["passage_id", "text"])
    text_of = dict(zip(corpus.passage_id, corpus.text))
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    examples = tagged(EXAMPLES)
    examples.mkdir(parents=True, exist_ok=True)
    examples = {"L01", "L11", "I09", "L08"}
    res, problems, markers = [], [], {}
    for q in dev["queries"]:
        p1 = b.build(q["text"])
        p2 = b.build(q["text"])
        det = _digest(p1) == _digest(p2)
        if not det:
            problems.append(f"{q['id']}: package differs between two builds")
        edges = [e for c in p1["claims"] if c["graph"] for g in c["graph"]["groups"] for e in g["path"]["edges"]]
        for e in edges:
            miss = [k for k in REQUIRED if e.get(k) in (None, "")]
            if miss:
                problems.append(f"{q['id']}: edge {e.get('edge_id')} lacks {miss}")
        passages = [p for c in p1["claims"] for p in c["passages"]] + p1["passages"]
        for p in passages:
            miss = [k for k in PASSAGE_REQUIRED if p.get(k) in (None, "")]
            if miss:
                problems.append(f"{q['id']}: passage {p.get('passage_id')} lacks {miss}")
            if text_of.get(p["passage_id"]) != p["text"]:
                problems.append(f"{q['id']}: passage {p['passage_id']} text differs from the corpus")
        rs = [c["rank_score"] for c in p1["claims"]]
        if rs != sorted(rs, reverse=True) or [c["rank"] for c in p1["claims"]] != list(range(1, len(rs) + 1)):
            problems.append(f"{q['id']}: claims not in rank order")
        shown = {e["edge_id"] for e in edges}
        if shown != {e["edge_id"] for e in p1["subgraph"]["edges"]}:
            problems.append(f"{q['id']}: subgraph edges differ from the shown evidence")
        txt = p1["text"]
        if any(f"[G{c['rank']}]" in txt for c in p1["claims"] if c["status"] == "text_only"):
            problems.append(f"{q['id']}: a text_only claim is rendered as a graph fact")
        mk = {}
        for c in p1["claims"]:
            for k in c["conflicts"] + c["caveats"]:
                mk[k["type"]] = mk.get(k["type"], 0) + 1
                markers[k["type"]] = markers.get(k["type"], 0) + 1
        res.append({"id": q["id"], "claims": len(p1["claims"]), "passages": len(passages), "edges": len(edges),
                    "markers": mk, "deterministic": det, "digest": _digest(p1)[:16],
                    "json_bytes": len(json.dumps(p1, default=str)), "text_chars": len(txt)})
        log.info("%-4s claims=%2d edges=%3d passages=%2d markers=%s deterministic=%s %.1f KB", q["id"],
                 len(p1["claims"]), len(edges), len(passages), mk, det, res[-1]["json_bytes"] / 1024)
        if q["id"] in examples:
            with open(examples / f"{q['id']}.json", "w", encoding="utf-8") as f:
                json.dump(p1, f, indent=1, default=str)
            with open(examples / f"{q['id']}.txt", "w", encoding="utf-8") as f:
                f.write(txt + "\n")
    summary = {"config_version": b.cfg["version"], "stamp": b.stamp, "queries": len(res), "problems": problems,
               "markers_by_type": markers, "deterministic": all(r["deterministic"] for r in res),
               "results": res}
    with open(tagged(RETRIEVAL / "context_check.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    log.info("context packages: %d questions; problems %d; deterministic %s; markers %s", len(res),
             len(problems), summary["deterministic"], markers)
    for p in problems[:20]:
        log.info("  problem: %s", p)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("query", nargs="?")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--text", action="store_true", help="print only the text rendering")
    ap.add_argument("--fixed", action="store_true", help="fixed-weight baseline instead of alpha(q)")
    a = ap.parse_args()
    start_logging(log)
    from src.kg.common import configuration as _gc, excluded_sources as _ex
    log.info("graph configuration %s (excluded sources %s)", _gc(), _ex())
    b = ContextBuilder()
    try:
        if a.check:
            check(b)
        if a.query:
            pkg = b.build(a.query, fixed=a.fixed)
            print(pkg["text"] if a.text else json.dumps(pkg, indent=1, default=str))
    finally:
        b.close()


if __name__ == "__main__":
    main()
