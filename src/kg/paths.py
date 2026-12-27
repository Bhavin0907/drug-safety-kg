"""Phase 4, step 4.2: path enumeration between two nodes (input to uncertainty propagation, Novelty 2).

Given two nodes, enumerate_paths() returns every simple path (no node repeated) of 1 to max_hops
relationships between them, each relationship with its type, the direction it was traversed in, its
provenance and its confidence components exactly as stored (w_source, evidence_strength, evidence_rule,
recency, confidence, confidence_params). Nothing is scored or aggregated here: path confidence and the
combination of paths are Phase 4 decisions that are not yet made.

Hops count relationships. The class-mediated interaction path
    (Drug)-[:IN_CLASS]->(DrugClass)-[:INTERACTS_WITH]-(DrugClass)<-[:IN_CLASS]-(Drug)
therefore has 3 hops (the Phase 3 log calls it "two-hop": it passes through two class nodes).

Which paths count as reasoning is a decision too, so the caller restricts the search in one of two ways:
  rel_types  allowed relationship types (default: all), any order, 1..max_hops relationships;
  patterns   explicit typed patterns between the two endpoints, in Cypher relationship syntax, e.g.
             "-[:IN_CLASS]->(:DrugClass)-[:INTERACTS_WITH]-(:DrugClass)<-[:IN_CLASS]-".
Unrestricted search explodes through FAERS reactions: warfarin to fluconazole has 999 paths at 2 hops
and more than 170,000 at 3 (full count: 16 minutes). Every query is therefore capped (max_paths, shared
across the call, shortest paths first) and time-limited; a capped or timed-out query is reported in
PathSet.queries and PathSet.complete is false. Paths are never dropped silently.

Parallel relationships stay separate paths (Novelty 1): SIDER CAUSES and FAERS REPORTED_WITH between the
same drug and reaction are two 1-hop paths.

main() runs the test cases and checks; log logs/kg_paths.log, output data/processed/kg/paths_examples.json.
Run after confidence.py (and shrinkage.py, for IC on FAERS edges).
"""
from __future__ import annotations

import json
import re
import time
from dataclasses import asdict, dataclass, field

from neo4j import Query
from neo4j.exceptions import ClientError

from src.ingest.common import get_logger, start_logging
from src.kg.common import KG, driver

log = get_logger("kg_paths")

KEYS = {"Drug": "rxcui", "Reaction": "pt_key", "Condition": "condition_id", "Target": "target_id",
        "DrugClass": "class_id"}
NAMES = {"Drug": "name", "Reaction": "pt_name", "Condition": "name", "Target": "name", "DrugClass": "name"}
TYPES = ["CAUSES", "REPORTED_WITH", "INDICATED_FOR", "CONTRAINDICATED_IN", "TARGETS", "IN_CLASS", "INTERACTS_WITH"]
SYMMETRIC = {"INTERACTS_WITH"}            # stored lower -> higher key; direction carries no meaning
CORE = ["edge_id", "source", "source_version", "source_date", "source_date_basis", "source_ref", "evidence_class",
        "extraction_method"]
COMPONENTS = ["w_source", "evidence_strength", "evidence_rule", "recency", "confidence", "confidence_params"]

CLASS_DDI = "-[:IN_CLASS]->(:DrugClass)-[:INTERACTS_WITH]-(:DrugClass)<-[:IN_CLASS]-"
DIRECT_DDI = "-[:INTERACTS_WITH]-"

STEP = re.compile(r"(<)?-\[:([A-Z_|]+)\]-(>)?")
NODE = re.compile(r"\((?::([A-Za-z]+))?\)")


@dataclass(frozen=True)
class NodeRef:
    label: str
    key: str

    def __post_init__(self):
        if self.label not in KEYS:
            raise ValueError(f"unknown label {self.label!r}")


@dataclass
class NodeInfo:
    label: str
    key: str
    name: str | None


@dataclass
class EdgeStep:
    type: str
    traversed: str                 # forward (stored direction), backward, or undirected (symmetric types)
    from_key: str                  # in path order
    to_key: str
    core: dict                     # provenance
    components: dict               # confidence components as stored
    properties: dict               # every other property: the source's own evidence fields and flags


@dataclass
class Path:
    hops: int
    signature: str
    nodes: list[NodeInfo]
    edges: list[EdgeStep]


@dataclass
class QueryReport:
    spec: str
    returned: int
    truncated: bool
    timed_out: bool
    seconds: float


@dataclass
class PathSet:
    start: NodeInfo
    end: NodeInfo
    max_hops: int
    paths: list[Path] = field(default_factory=list)
    queries: list[QueryReport] = field(default_factory=list)

    @property
    def complete(self) -> bool:
        return not any(q.truncated or q.timed_out for q in self.queries)

    def to_dict(self) -> dict:
        return {"start": asdict(self.start), "end": asdict(self.end), "max_hops": self.max_hops,
                "complete": self.complete, "n_paths": len(self.paths),
                "queries": [asdict(q) for q in self.queries], "paths": [asdict(p) for p in self.paths]}


def _plain(v):
    if isinstance(v, list):
        return [_plain(x) for x in v]
    return v.iso_format() if hasattr(v, "iso_format") else v


def resolve(session, label: str, name: str) -> NodeRef:
    """Node by its display name (case-insensitive); fails unless exactly one node matches."""
    q = f"MATCH (n:{label}) WHERE toLower(n.{NAMES[label]}) = toLower($name) RETURN n.{KEYS[label]} AS k"
    keys = [r["k"] for r in session.run(q, name=name)]
    if len(keys) != 1:
        raise LookupError(f"{label} {name!r}: {len(keys)} matches")
    return NodeRef(label, keys[0])


def parse_pattern(pattern: str) -> tuple[str, int]:
    """Validate a pattern and return (Cypher fragment with path variables, hop count)."""
    steps, nodes, pos, parts = [], [], 0, []
    while pos < len(pattern):
        m = STEP.match(pattern, pos)
        if not m:
            raise ValueError(f"pattern {pattern!r}: expected a relationship at position {pos}")
        left, types, right = m.groups()
        if left and right:
            raise ValueError(f"pattern {pattern!r}: relationship with two directions")
        bad = set(types.split("|")) - set(TYPES)
        if bad:
            raise ValueError(f"pattern {pattern!r}: unknown relationship types {bad}")
        i = len(steps)
        steps.append(f"{'<' if left else ''}-[r{i}:{types}]-{'>' if right else ''}")
        pos = m.end()
        if pos == len(pattern):
            break
        n = NODE.match(pattern, pos)
        if not n:
            raise ValueError(f"pattern {pattern!r}: expected a node at position {pos}")
        if n.group(1) and n.group(1) not in KEYS:
            raise ValueError(f"pattern {pattern!r}: unknown label {n.group(1)!r}")
        nodes.append(f"(n{i}{':' + n.group(1) if n.group(1) else ''})")
        pos = n.end()
    if len(nodes) != len(steps) - 1:
        raise ValueError(f"pattern {pattern!r} must start and end with a relationship")
    for i, s in enumerate(steps):
        parts.append(s)
        if i < len(nodes):
            parts.append(nodes[i])
    return "".join(parts), len(steps)


_RETURN = """
WHERE size(coll.distinct(nodes(p))) = length(p) + 1
RETURN [n IN nodes(p) | {labels: labels(n), props: properties(n)}] AS nodes,
       [i IN range(0, length(p) - 1) |
          {type: type(relationships(p)[i]), props: properties(relationships(p)[i]),
           forward: startNode(relationships(p)[i]) = nodes(p)[i]}] AS rels
LIMIT $limit"""


def _node(n: dict) -> NodeInfo:
    label = next(l for l in n["labels"] if l in KEYS)
    return NodeInfo(label, str(n["props"][KEYS[label]]), n["props"].get(NAMES[label]))


def _path(rec) -> Path:
    nodes = [_node(n) for n in rec["nodes"]]
    edges, sig = [], [nodes[0].label]
    for i, r in enumerate(rec["rels"]):
        props = {k: _plain(v) for k, v in r["props"].items()}
        t = r["type"]
        trav = "undirected" if t in SYMMETRIC else ("forward" if r["forward"] else "backward")
        edges.append(EdgeStep(t, trav, nodes[i].key, nodes[i + 1].key,
                              {k: props.pop(k, None) for k in CORE},
                              {k: props.pop(k, None) for k in COMPONENTS}, dict(sorted(props.items()))))
        sig.append({"forward": f"-{t}->", "backward": f"<-{t}-", "undirected": f"-{t}-"}[trav])
        sig.append(nodes[i + 1].label)
    return Path(len(edges), " ".join(sig), nodes, edges)


def enumerate_paths(session, start: NodeRef, end: NodeRef, *, max_hops: int = 3, rel_types: list[str] | None = None,
                    patterns: list[str] | None = None, max_paths: int = 10_000, timeout_s: float = 120) -> PathSet:
    """All simple paths start..end of 1..max_hops relationships, restricted by rel_types or patterns.

    max_paths caps the total number of paths returned by the call (shortest first); timeout_s limits each
    query. Either limit being hit is recorded in PathSet.queries and makes PathSet.complete false.
    """
    if not 1 <= max_hops <= 3:
        raise ValueError("max_hops must be 1, 2 or 3")
    if rel_types is not None and patterns is not None:
        raise ValueError("give rel_types or patterns, not both")
    head = (f"MATCH (a:{start.label} {{{KEYS[start.label]}: $a}}) MATCH (b:{end.label} {{{KEYS[end.label]}: $b}}) ")
    ends = session.run(head + "RETURN a, b", a=start.key, b=end.key).single()
    if ends is None:
        raise LookupError(f"node not found: {start} or {end}")
    info = lambda n: _node({"labels": list(n.labels), "props": dict(n)})
    out = PathSet(info(ends["a"]), info(ends["b"]), max_hops)

    if patterns is not None:
        specs = []
        for pat in patterns:
            frag, hops = parse_pattern(pat)
            if hops <= max_hops:
                specs.append((hops, pat, f"MATCH p = (a){frag}(b)"))
            else:
                log.info("  pattern %s has %d hops > max_hops %d: skipped", pat, hops, max_hops)
        specs.sort(key=lambda s: s[0])
    else:
        types = rel_types or TYPES
        bad = set(types) - set(TYPES)
        if bad:
            raise ValueError(f"unknown relationship types {bad}")
        alt = "|".join(types)
        specs = [(k, f"[:{alt}*{k}]", f"MATCH p = (a)-[:{alt}*{k}]-(b)") for k in range(1, max_hops + 1)]

    budget = max_paths
    for hops, spec, match in specs:
        t0 = time.time()
        if budget <= 0:
            out.queries.append(QueryReport(spec, 0, True, False, 0.0))
            continue
        try:
            recs = list(session.run(Query(head + match + _RETURN, timeout=timeout_s), a=start.key, b=end.key,
                                    limit=budget + 1))
            timed_out = False
        except ClientError as e:
            if "TimedOut" not in (e.code or ""):
                raise
            recs, timed_out = [], True
        truncated = len(recs) > budget
        recs = recs[:budget]
        out.paths.extend(_path(r) for r in recs)
        budget -= len(recs)
        out.queries.append(QueryReport(spec, len(recs), truncated, timed_out, round(time.time() - t0, 2)))
    out.paths.sort(key=lambda p: (p.hops, p.signature, [e.core["edge_id"] for e in p.edges]))
    return out


# ---------------------------------------------------------------- test cases -----------------------------------

def check(ps: PathSet) -> None:
    """Structural checks every PathSet must pass."""
    for p in ps.paths:
        assert p.hops == len(p.edges) == len(p.nodes) - 1 <= ps.max_hops
        assert (p.nodes[0].key, p.nodes[-1].key) == (ps.start.key, ps.end.key)
        assert len({(n.label, n.key) for n in p.nodes}) == len(p.nodes), "repeated node"
        for e, a, b in zip(p.edges, p.nodes, p.nodes[1:]):
            assert (e.from_key, e.to_key) == (a.key, b.key)
            assert e.core["edge_id"] and e.core["source"] and e.core["source_date"], e.core
            c = e.components
            assert None not in (c["w_source"], c["evidence_strength"], c["recency"], c["confidence"]), e.core
            assert abs(c["confidence"] - c["w_source"] * c["evidence_strength"] * c["recency"]) < 1e-9, e.core


def summary(ps: PathSet) -> dict:
    by_sig = {}
    for p in ps.paths:
        by_sig[p.signature] = by_sig.get(p.signature, 0) + 1
    return {"start": ps.start.name, "end": ps.end.name, "complete": ps.complete, "n_paths": len(ps.paths),
            "by_signature": by_sig, "queries": [asdict(q) for q in ps.queries]}


def show(ps: PathSet, what: str, n: int = 5) -> None:
    log.info("%s: %s -> %s: %d paths, complete=%s", what, ps.start.name, ps.end.name, len(ps.paths), ps.complete)
    for q in ps.queries:
        log.info("  query %s: %d returned, truncated=%s, timed_out=%s, %.2fs", q.spec, q.returned, q.truncated,
                 q.timed_out, q.seconds)
    for sig, k in summary(ps)["by_signature"].items():
        log.info("  %5d  %s", k, sig)
    for p in ps.paths[:n]:
        log.info("  path: %s", " | ".join(
            f"{a.name} -{e.type}[{e.core['source']}, w={e.components['w_source']}, es={e.components['evidence_strength']},"
            f" rec={e.components['recency']:.3f}, c={e.components['confidence']:.3f}]-> {b.name}"
            for e, a, b in zip(p.edges, p.nodes, p.nodes[1:])))


def main() -> None:
    start_logging(log)
    out = {}
    spot = json.loads((KG / "validation.json").read_text(encoding="utf-8"))["spot_checks"]["two_hop_via_in_class"]
    expected = sorted({r["partner"] for r in spot})
    log.info("Phase 3 validation: warfarin reaches %d drugs through CYP2C9 Substrates (class path)", len(expected))
    with driver() as d, d.session() as s:
        warfarin = resolve(s, "Drug", "warfarin")

        # 1. Class-mediated interaction paths (3 hops) to every drug Phase 3 found through CYP2C9 Substrates.
        found, cases = [], {}
        for name in expected:
            ps = enumerate_paths(s, warfarin, resolve(s, "Drug", name), patterns=[DIRECT_DDI, CLASS_DDI])
            check(ps)
            via = [p for p in ps.paths if p.hops == 3 and p.nodes[1].name == "CYP2C9 Substrates"]
            if via:
                found.append(name)
            cases[name] = summary(ps) | {"paths_via_cyp2c9_substrates": len(via)}
        assert found == expected, f"class paths missing for {set(expected) - set(found)}"
        log.info("check: class path via CYP2C9 Substrates found for all %d drugs", len(found))
        no_direct = [n for n, c in cases.items() if "Drug -INTERACTS_WITH- Drug" not in c["by_signature"]]
        log.info("drugs with only class-mediated paths (no direct INTERACTS_WITH edge): %s", no_direct)
        out["class_paths_cyp2c9"] = {"expected_from_validation": expected, "only_class_mediated": no_direct,
                                     "cases": cases}

        # 2. Detail for one class-only partner and one with a direct edge as well.
        for name in ["rifapentine", "fluconazole"]:
            ps = enumerate_paths(s, warfarin, resolve(s, "Drug", name), patterns=[DIRECT_DDI, CLASS_DDI])
            check(ps)
            show(ps, f"case 2 ({name}), patterns direct + class", n=8)
            out[f"warfarin_{name}_patterns"] = ps.to_dict()

        # 3. Same pair with types only (IN_CLASS, INTERACTS_WITH): shows which other 3-hop shapes appear.
        ps = enumerate_paths(s, warfarin, resolve(s, "Drug", "rifapentine"), rel_types=["IN_CLASS", "INTERACTS_WITH"])
        check(ps)
        show(ps, "case 3, rel_types IN_CLASS|INTERACTS_WITH", n=0)
        out["warfarin_rifapentine_types"] = summary(ps)

        # 4. Parallel sources: warfarin -> Haemorrhage, 1 hop, every type (SIDER CAUSES and FAERS REPORTED_WITH).
        ps = enumerate_paths(s, warfarin, NodeRef("Reaction", "haemorrhage"), max_hops=1)
        check(ps)
        show(ps, "case 4, 1 hop, all types")
        assert {e.core["source"] for p in ps.paths for e in p.edges} >= {"SIDER", "FAERS"}
        out["warfarin_haemorrhage_1hop"] = ps.to_dict()

        # 5. Unrestricted 3-hop search with a cap: truncation must be reported, not hidden.
        ps = enumerate_paths(s, warfarin, resolve(s, "Drug", "fluconazole"), max_paths=2000)
        check(ps)
        show(ps, "case 5, unrestricted, max_paths=2000", n=0)
        assert not ps.complete
        out["warfarin_fluconazole_unrestricted_capped"] = summary(ps)

        # 6. Pattern parser rejects what it cannot validate.
        for bad in ["-[:NOT_A_TYPE]-", "<-[:IN_CLASS]->", "-[:IN_CLASS]->(:Nope)-[:IN_CLASS]-", "-[:IN_CLASS]->(:DrugClass)"]:
            try:
                parse_pattern(bad)
                raise AssertionError(f"accepted {bad!r}")
            except ValueError:
                pass
        log.info("check: pattern parser rejects 4 malformed patterns")

    (KG / "paths_examples.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", KG / "paths_examples.json")


if __name__ == "__main__":
    main()
