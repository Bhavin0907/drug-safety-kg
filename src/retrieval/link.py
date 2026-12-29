"""Phase 5 step 5.3: link the entity mentions of a question to graph nodes (Novelty 3, graph channel entry).

The graph channel starts from the nodes a question names, so a missed link means no graph evidence and a
wrong link means another drug's evidence. Linking is a cascade (config/retrieval.yaml, `linking`); each
link records its method and score, so later steps and the output can tell a dictionary match from a guess.

  1 dictionary  Phase 2 longest match (src/extract/mentions.Matcher over dictionaries.load_all()) and the
                Phase 2 false-positive rules (mentions.apply_rules). Brand names need a capital letter in
                Phase 2; in a question with no capital after its first character, case carries no
                information, so brand names of at least `min_length` letters that are not also a
                reaction, condition, class or target key may match in lower case (method
                dictionary_case_relaxed).
  2 variant     leftover phrases (text no dictionary span covers, split at stopwords, punctuation and
                `non_entity_words`) are rewritten by the Phase 2 deterministic rules (normalise.variants:
                plural, abbreviation, word order); a rewrite that is a dictionary key is accepted.
  3 fuzzy       a leftover word of at least `min_length` letters that never occurs in label text (the
                BM25 vocabulary, so real English words are never treated as typos) is matched against
                drug names with rapidfuzz ratio; accepted at or above the PROVISIONAL threshold.
  4 embedding   what is still left of a phrase is embedded with SapBERT (the Phase 2 model, pinned
                revision) and compared with the non-drug dictionary keys whose ids resolve to graph
                nodes; the top key is accepted at or above the PROVISIONAL threshold, top_k kept, and the
                best reaction and best condition keys are each accepted if they reach it (a phrase may be
                read both ways). A dictionary span read only as a condition, or only as a reaction, also
                gets the best key of the other type ("bleeding" -> haemorrhage), unless a Phase 2 rule
                removed that reading of the span.
  direction     a direction word before a reaction ("raise blood pressure") adds the directional MedDRA
                term ("blood pressure increased") when it is a key; the neutral reading is kept.

Identifiers are resolved to node keys as in step 5.1 (corpus.resolve). A Target mention that resolves
to human and non-human targets keeps the human ones (the dropped ones are recorded). For every Drug link
the result says whether the drug is in the graph and whether it has label passages, so that a question
about a drug outside the graph, or without a label, is reported rather than answered from a related
drug's text (step 5.2 observations).

Licensing: embeddings of MedDRA-derived keys (reactions, condition PTs) are held in memory only; the
other key embeddings are cached in data/processed/retrieval/linker_cache/.

CLI:  python -m src.retrieval.link "Does fluconazole increase warfarin levels?"   (prints the links)
      python -m src.retrieval.link --check    (runs config/dev_queries.yaml; logs/retrieval_link.log,
                                               data/processed/retrieval/link_check.json)
The development queries are for debugging the rules; they are not an evaluation set.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from dataclasses import asdict, dataclass, field

import numpy as np
from rapidfuzz import fuzz, process
import pandas as pd
import yaml

from src.extract.dictionaries import load_all, norm_key
from src.extract.mentions import TYPE_OF, Matcher, apply_rules, tokens
from src.extract.normalise import SAPBERT, SAPBERT_REV, variants
from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg.common import driver
from src.retrieval.common import LINKS, RETRIEVAL, load_config
from src.retrieval.corpus import node_maps, resolve

log = get_logger("retrieval_link")
DEV_QUERIES = REPO_ROOT / "config" / "dev_queries.yaml"
CACHE = RETRIEVAL / "linker_cache"
MEDDRA_DICTS = {"reactions", "condition_pts"}     # embeddings of these keys never go to disk
NON_DRUG_DICTS = ["reactions", "conditions", "condition_pts", "classes", "targets"]
EMB_TYPES = {"REACTION", "CONDITION", "DRUG_CLASS", "TARGET"}
HUMAN = "Homo sapiens"
_PUNCT = re.compile(r"^[^\w]+$")


@dataclass
class Link:
    start: int
    end: int
    text: str
    entity_type: str
    method: str                 # dictionary | dictionary_case_relaxed | variant | fuzzy | embedding
    score: float                # 1.0 for dictionary and variant; rapidfuzz ratio or SapBERT cosine otherwise
    matched_key: str            # the dictionary key the span was matched to
    norm_ids: list[str]
    node_label: str
    node_key: str | None
    in_graph: bool
    ambiguous: bool = False     # the span resolves to more than one node of this label
    has_label_passages: bool | None = None   # Drug links only
    variant_rule: str | None = None
    candidates: list = field(default_factory=list)   # [(key, score)] for fuzzy and embedding


@dataclass
class LinkedQuery:
    query: str
    case_relaxed: bool
    links: list[Link]
    suppressed: list[dict]          # dictionary spans removed by a Phase 2 false-positive rule
    unlinked_phrases: list[str]     # leftover phrases with no accepted link
    dropped_nonhuman_targets: list[str]
    drugs_not_in_graph: list[str]   # norm ids (rxcui:...) of drugs named but absent from the graph
    drugs_without_label: list[str]  # graph Drug keys with no label passage

    def nodes(self, label: str | None = None) -> list[str]:
        return sorted({l.node_key for l in self.links if l.in_graph and (label is None or l.node_label == label)})

    def to_dict(self) -> dict:
        return asdict(self)


class _QueryMatcher(Matcher):
    """Phase 2 matcher with an optional relaxation of the brand-name case rule."""

    def __init__(self, dicts, relax_keys: set[str]):
        super().__init__(dicts)
        self.relax_keys = relax_keys
        self.relax = False
        self.relaxed_hits: set[tuple[int, int]] = set()

    def case_ok(self, entry: dict, written: str) -> bool:
        if Matcher.case_ok(entry, written):
            return True
        return self.relax and entry["match_case"] == "capitalised" and norm_key(written) in self.relax_keys


class Linker:
    def __init__(self, cfg: dict | None = None):
        self.cfg = cfg or load_config()
        self.lc = self.cfg["linking"]
        import bm25s.stopwords as sw
        self.dicts = load_all()
        other = {k for n in NON_DRUG_DICTS for k in self.dicts[n].key}
        brands = self.dicts["drugs"][self.dicts["drugs"].match_case == "capitalised"].key
        relax = {k for k in brands if len(k) >= self.lc["brand_case_relaxed"]["min_length"] and k not in other}
        self.matcher = _QueryMatcher(self.dicts, relax if self.lc["brand_case_relaxed"]["enabled"] else set())
        self.entries = self.matcher.entries
        self.maps = node_maps()
        self.stop = set(sw.STOPWORDS_EN) | {w.lower() for w in self.lc["non_entity_words"]}
        with open(RETRIEVAL / "bm25" / "vocab.index.json", encoding="utf-8") as f:
            self.label_vocab = set(json.load(f))
        lk = pd.read_parquet(LINKS, columns=["link_kind", "node_key"])
        self.labelled_drugs = set(lk[lk.link_kind == "label_drug"].node_key.dropna())
        with driver() as d, d.session() as s:
            self.organism = {r["k"]: r["o"] for r in s.run("MATCH (t:Target) RETURN t.target_id AS k, t.organism AS o")}
        self.drug_keys = sorted(self.dicts["drugs"].key.unique())
        self._emb = None
        log.info("linker ready: %d dictionary keys, %d brand names relaxable, %d label-text words, %d labelled drugs",
                 len(self.entries), len(relax), len(self.label_vocab), len(self.labelled_drugs))

    # ---- embedding vocabulary (built on first use) ----
    def _embedding(self):
        if self._emb is not None:
            return self._emb
        from src.extract.normalise import load_sapbert
        model = load_sapbert()
        parts, meddra_keys = [], []
        for name in NON_DRUG_DICTS:
            d = self.dicts[name]
            ok = [any(resolve(i, TYPE_OF[name], self.maps)[1] for i in ids) for ids in d.norm_ids]
            keys = sorted(set(d.key[ok]))
            if name in MEDDRA_DICTS:
                meddra_keys += keys
            else:
                parts.append((name, keys))
        CACHE.mkdir(parents=True, exist_ok=True)
        vecs, allkeys = [], []
        for name, keys in parts:            # non-MedDRA keys: cached on disk
            tag = hashlib.sha256(("\n".join(keys) + SAPBERT_REV).encode()).hexdigest()[:16]
            f = CACHE / f"sapbert_{name}_{tag}.npy"
            if f.exists():
                v = np.load(f)
            else:
                log.info("  encoding %d %s keys with SapBERT (cached afterwards)", len(keys), name)
                v = model.encode(keys, batch_size=256, normalize_embeddings=True, convert_to_numpy=True)
                np.save(f, v)
            vecs.append(v)
            allkeys += keys
        meddra_keys = sorted(set(meddra_keys) - set(allkeys))
        log.info("  encoding %d MedDRA-derived keys with SapBERT (in memory only)", len(meddra_keys))
        vecs.append(model.encode(meddra_keys, batch_size=256, normalize_embeddings=True, convert_to_numpy=True))
        allkeys += meddra_keys
        key_types = {k: {e["entity_type"] for e in self.entries[k]} for k in allkeys}
        self._emb = (model, allkeys, np.vstack(vecs).astype(np.float32), key_types)
        log.info("  SapBERT %s @ %s: embedding vocabulary of %d keys", SAPBERT, SAPBERT_REV[:12], len(allkeys))
        return self._emb

    # ---- phrase vectors: one at a time for questions; batched by src/retrieval/relink.py for passages ----
    phrase_vectors: dict | None = None     # text -> vector, filled in batch (held in memory only)
    record: set | None = None              # when set, phrases are collected and not embedded

    def _qvec(self, text: str):
        if self.record is not None:
            self.record.add(text)
            return None
        if self.phrase_vectors is not None and text in self.phrase_vectors:
            return self.phrase_vectors[text]
        model = self._embedding()[0]
        return model.encode([text], normalize_embeddings=True, convert_to_numpy=True)[0]

    # ---- helpers ----
    def _links_for(self, start, end, text, key, method, score, rule=None, cands=(), types=None) -> list[Link]:
        out = []
        for e in self.entries[key]:
            if types and e["entity_type"] not in types:
                continue
            for nid in e["norm_ids"]:
                lab, nk = resolve(nid, e["entity_type"], self.maps)
                out.append(Link(start, end, text, e["entity_type"], method, round(float(score), 4), key, [nid],
                                lab, nk, nk is not None, variant_rule=rule, candidates=list(cands)))
        return out

    def _embed(self, s: int, e: int, text: str, only: set[str] | None = None) -> list[Link]:
        """SapBERT links for a phrase: the overall best key and the best key of each `per_type` type, if
        they reach the threshold; with `only`, just the best key of each type in `only`."""
        emb = self.lc["embedding"]
        model, keys, V, key_types = self._embedding()
        q = self._qvec(text)
        if q is None:                                     # recording pass of the passage re-link
            return []
        sims = V @ q
        order = np.argsort(-sims, kind="stable")
        cands = [(keys[i], round(float(sims[i]), 4)) for i in order[:emb["top_k"]]]
        accept = []                                       # (key, score, types)
        if only is None and cands[0][1] >= emb["threshold"]:
            accept.append((cands[0][0], cands[0][1], key_types[cands[0][0]] & EMB_TYPES))
        for t in (only if only is not None else emb["per_type"]):
            i = next((i for i in order if t in key_types[keys[i]]), None)
            if i is not None and sims[i] >= emb["threshold"]:
                accept.append((keys[i], round(float(sims[i]), 4), {t}))
        out = []
        for k, sc, types in accept:
            out += [l for l in self._links_for(s, e, text, k, "embedding", sc, cands=cands, types=types) if l.in_graph]
        return out

    def _other_reading(self, links: list[Link], suppressed: list[dict]) -> list[Link]:
        """A dictionary span read only as a condition (or only as a reaction) also gets the best SapBERT key
        of the other type, if it reaches the threshold: "bleeding" is a DrugCentral condition, while the
        MedDRA term is haemorrhage. Same principle as `per_type` for leftover phrases. A reading that a
        Phase 2 false-positive rule removed from this span is never brought back (e.g. "pregnancy" as a
        reaction, pregnancy_not_outcome), as in Phase 2's own normalisation."""
        removed = {(x["start"], x["end"], x["entity_type"]) for x in suppressed}
        pair = set(self.lc["embedding"]["per_type"])
        by_span: dict[tuple, set] = {}
        for l in links:
            if l.method.startswith("dictionary"):
                by_span.setdefault((l.start, l.end, l.text), set()).add(l.entity_type)
        out = []
        for (s, e, text), types in by_span.items():
            have = types & pair
            want = {t for t in pair - have if (s, e, t) not in removed}
            if len(have) == 1 and types <= pair and want:
                out += self._embed(s, e, text, only=want)
        return out

    def _direction(self, query: str, links: list[Link]) -> list[Link]:
        """'raise blood pressure' -> also 'blood pressure increased', if that is a reaction key."""
        dc = self.lc["direction"]
        word_dir = {w: d for d in ("increased", "decreased") for w in dc[d]}
        skip = set(dc["skip"])
        toks = tokens(query)
        out, seen = [], set()
        for l in links:
            if l.entity_type != "REACTION" or (l.start, l.matched_key) in seen:
                continue
            seen.add((l.start, l.matched_key))
            before = [t for t in toks if t[1] <= l.start]
            while before and before[-1][2] in skip:
                before.pop()
            if not before or before[-1][2] not in word_dir:
                continue
            key = f"{l.matched_key} {word_dir[before[-1][2]]}"
            if key in self.entries:
                s = before[-1][0]
                out += self._links_for(s, l.end, query[s:l.end], key, "variant", 1.0, rule="direction",
                                       types={"REACTION"})
        return out

    def _phrases(self, query: str, covered: list[tuple[int, int]]) -> list[list[tuple[int, int, str]]]:
        """Runs of uncovered tokens, split at stopwords, non-entity words and punctuation."""
        runs, cur = [], []
        for s, e, t in tokens(query):
            inside = any(a <= s and e <= b for a, b in covered)
            if inside or t in self.stop or _PUNCT.match(t) and t not in "-'":
                if cur:
                    runs.append(cur)
                cur = []
            else:
                cur.append((s, e, t))
        if cur:
            runs.append(cur)
        return [[x for x in r if not _PUNCT.match(x[2])] for r in runs if any(not _PUNCT.match(x[2]) for x in r)]

    # ---- main entry ----
    def link(self, query: str) -> LinkedQuery:
        relaxed = self.lc["brand_case_relaxed"]["enabled"] and not any(c.isupper() for c in query[1:])
        self.matcher.relax = False
        strict = {(s, e) for s, e, _ in self.matcher.find(query)}
        self.matcher.relax = relaxed
        found = self.matcher.find(query)
        self.matcher.relax = False
        rows = []
        for s, e, ents in found:
            for x in ents:
                rows.append({"mention_id": f"q:{s}-{e}:{x['entity_type']}", "sent_id": "q", "span_start": s,
                             "span_end": e, "entity_type": x["entity_type"], "text": query[s:e],
                             "key": norm_key(query[s:e]), "relaxed": (s, e) not in strict})
        M = apply_rules(pd.DataFrame(rows), pd.Series({"q": query})) if rows else pd.DataFrame(rows)
        links, suppressed, covered = [], [], []
        for r in M.itertuples(index=False) if len(M) else []:
            covered.append((r.span_start, r.span_end))
            if r.suppressed:
                suppressed.append({"text": r.text, "entity_type": r.entity_type, "rule": r.rule,
                                   "start": r.span_start, "end": r.span_end})
                continue
            method = "dictionary_case_relaxed" if r.relaxed else "dictionary"
            links += self._links_for(r.span_start, r.span_end, r.text, r.key, method, 1.0, types={r.entity_type})

        unlinked = []
        fz = self.lc["fuzzy"]
        emb = self.lc["embedding"]
        for ph in self._phrases(query, covered):
            s, e = ph[0][0], ph[-1][1]
            text = query[s:e]
            key = norm_key(text)
            hit = next(((v, rl) for v, rl in variants(key) if v in self.entries), None)
            if hit:
                links += self._links_for(s, e, text, hit[0], "variant", 1.0, rule=hit[1])
                continue
            # fuzzy: single words against drug names; what is left, as contiguous runs, goes to SapBERT
            groups, g = [], []
            for ts, te, t in ph:
                if len(t) >= fz["min_length"] and (not fz["vocabulary_gate"] or t not in self.label_vocab):
                    c = process.extract(t, self.drug_keys, scorer=fuzz.ratio, limit=3)
                    cands = [(k, round(sc / 100, 4)) for k, sc, _ in c]
                    if cands and cands[0][1] >= fz["threshold"]:
                        links += self._links_for(ts, te, query[ts:te], cands[0][0], "fuzzy", cands[0][1],
                                                 cands=cands, types={"DRUG"})
                        if g:
                            groups.append(g)
                        g = []
                        continue
                g.append((ts, te, t))
            if g:
                groups.append(g)
            for g in groups:
                gs, ge = g[0][0], g[-1][1]
                new = self._embed(gs, ge, query[gs:ge])
                links += new
                if not new:
                    unlinked.append(query[gs:ge])
        links += self._other_reading(links, suppressed)
        links += self._direction(query, links)

        # one link per (span, node): several ids of one key often resolve to the same node
        merged: dict[tuple, Link] = {}
        for l in links:
            k = (l.start, l.end, l.entity_type, l.node_label, l.node_key or "id:" + l.norm_ids[0])
            if k in merged:
                merged[k].norm_ids = sorted(set(merged[k].norm_ids) | set(l.norm_ids))
            else:
                merged[k] = l
        links = list(merged.values())
        # human targets preferred when a target span resolves to several organisms
        dropped = []
        by_span = {}
        for l in links:
            if l.node_label == "Target" and l.in_graph:
                by_span.setdefault((l.start, l.end), []).append(l)
        for span, ls in by_span.items():
            if len(ls) > 1 and any(self.organism.get(l.node_key) == HUMAN for l in ls):
                for l in ls:
                    if self.organism.get(l.node_key) != HUMAN:
                        dropped.append(l.node_key)
                        links.remove(l)
        # ambiguity and label coverage
        count = {}
        for l in links:
            if l.in_graph:
                count.setdefault((l.start, l.end, l.node_label), set()).add(l.node_key)
        for l in links:
            l.ambiguous = l.in_graph and len(count[(l.start, l.end, l.node_label)]) > 1
            if l.node_label == "Drug" and l.in_graph:
                l.has_label_passages = l.node_key in self.labelled_drugs
        links.sort(key=lambda l: (l.start, l.end, l.node_label, l.node_key or ""))
        return LinkedQuery(
            query=query, case_relaxed=relaxed, links=links, suppressed=suppressed, unlinked_phrases=unlinked,
            dropped_nonhuman_targets=sorted(dropped),
            drugs_not_in_graph=sorted({i for l in links if l.node_label == "Drug" and not l.in_graph for i in l.norm_ids}),
            drugs_without_label=sorted({l.node_key for l in links if l.has_label_passages is False}))


def check(linker: Linker) -> dict:
    """Run the development queries and compare with their expected links."""
    with open(DEV_QUERIES, encoding="utf-8") as f:
        dev = yaml.safe_load(f)
    res, n_ok = [], 0
    for q in dev["queries"]:
        lq = linker.link(q["text"])
        got = {f"{l.node_label}:{l.node_key}" for l in lq.links if l.in_graph}
        exp = set(q.get("expect_links", []))
        missing = sorted(exp - got)
        anyof = set(q.get("expect_any_links", []))
        if anyof and not anyof & got:
            missing.append("any of " + ", ".join(sorted(anyof)))
        forbidden = sorted(set(q.get("forbid_links", [])) & got)
        not_in_graph_ok = set(q.get("expect_not_in_graph", [])) <= set(lq.drugs_not_in_graph)
        no_label_ok = set(q.get("expect_without_label", [])) <= set(lq.drugs_without_label)
        ok = not missing and not forbidden and not_in_graph_ok and no_label_ok
        n_ok += ok
        res.append({"id": q["id"], "text": q["text"], "ok": ok, "missing": missing, "forbidden": forbidden,
                    "not_in_graph_ok": not_in_graph_ok, "without_label_ok": no_label_ok,
                    "links": [(l.text, l.method, l.score, f"{l.node_label}:{l.node_key}") for l in lq.links],
                    "drugs_not_in_graph": lq.drugs_not_in_graph, "drugs_without_label": lq.drugs_without_label,
                    "unlinked_phrases": lq.unlinked_phrases, "suppressed": lq.suppressed})
        log.info("%s %-4s %s", "PASS" if ok else "FAIL", q["id"], q["text"])
        for l in lq.links:
            log.info("        %-24s %-24s %.3f  %s:%s%s", repr(l.text), l.method, l.score, l.node_label, l.node_key,
                     "" if l.in_graph else " (not in graph)")
        if lq.unlinked_phrases:
            log.info("        unlinked phrases: %s", lq.unlinked_phrases)
        if lq.drugs_without_label:
            log.info("        drugs without label passages: %s", lq.drugs_without_label)
        if not ok:
            log.info("        missing %s; forbidden %s; not-in-graph ok %s; without-label ok %s",
                     missing, forbidden, not_in_graph_ok, no_label_ok)
    methods = pd.Series([m for r in res for (_, m, _, _) in r["links"]]).value_counts().to_dict()
    summary = {"config_version": linker.cfg["version"], "dev_queries_version": dev["version"],
               "queries": len(res), "passed": n_ok, "links_by_method": methods, "results": res}
    with open(RETRIEVAL / "link_check.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    log.info("development queries: %d / %d pass; links by method %s", n_ok, len(res), methods)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("query", nargs="?")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    start_logging(log)
    linker = Linker()
    if a.check:
        check(linker)
    if a.query:
        print(json.dumps(linker.link(a.query).to_dict(), indent=2, default=str))


if __name__ == "__main__":
    main()
