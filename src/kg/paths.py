"""Phase 4, steps 4.2-4.3: path enumeration between two nodes and evidence de-duplication (Novelty 2 input).

Given two nodes, enumerate_paths() returns every simple path (no node repeated) of 1 to max_edges
relationships between them, each relationship with its type, the direction it was traversed in, its
provenance and its confidence components exactly as stored (w_source, evidence_strength, evidence_rule,
recency, flag_factor, absence_factor, confidence, ...). Nothing is scored here (see scoring.py).

Path length is counted in edges (relationships) throughout the project. The class-mediated interaction
path (Drug)-[:IN_CLASS]->(DrugClass)-[:INTERACTS_WITH]-(DrugClass)<-[:IN_CLASS]-(Drug) has 3 edges.

The caller restricts the search in one of two ways:
  rel_types  allowed relationship types (default: all), any order, 1..max_edges relationships;
  patterns   explicit typed patterns between the two endpoints, in Cypher relationship syntax, e.g.
             "-[:IN_CLASS]->(:DrugClass)-[:INTERACTS_WITH]-(:DrugClass)<-[:IN_CLASS]-".
Unrestricted search explodes through FAERS reactions: warfarin to fluconazole has 999 paths of 2 edges
and more than 170,000 of 3 (full count: 16 minutes). Every query is therefore capped (max_paths, shared
across the call, shortest paths first) and time-limited; a capped or timed-out query is reported in
PathSet.queries and PathSet.complete is false. Paths are never dropped silently.

Self-loops are kept: a node may repeat only where a relationship joins it to itself. DrugCentral has one,
High Risk QT Prolonging Agents INTERACTS_WITH itself (42 structures, "Avoid combination"); without this
exception the 435 drug pairs it connects would have no path.

Parallel relationships stay separate paths (Novelty 1): SIDER CAUSES and FAERS REPORTED_WITH between the
same drug and reaction are two 1-edge paths.

Evidence de-duplication (step 4.3, config/paths.yaml: evidence_identity). dedup() groups paths whose
evidence traces to the same source records (same evidence key) and keeps one representative per group
(fewest edges, then edge_id order), with the collapsed members recorded. Noisy-OR (Phase 4) must combine
groups, not raw paths.

main() runs the test cases and checks, and measures how often de-duplication fires over every drug pair
connected by a direct or class-mediated interaction path. Log logs/kg_paths.log; outputs
data/processed/kg/paths_examples.json and data/processed/kg/path_dedup.json.
Run after confidence.py (and shrinkage.py, for IC on FAERS edges).
"""
from __future__ import annotations

import json
import math
import re
import time
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field

import yaml
from neo4j import Query
from neo4j.exceptions import ClientError

from src.ingest.common import REPO_ROOT, get_logger, start_logging
from src.kg.common import KG, claim_path, driver

log = get_logger("kg_paths")
CONFIG = REPO_ROOT / "config" / "paths.yaml"

KEYS = {"Drug": "rxcui", "Reaction": "pt_key", "Condition": "condition_id", "Target": "target_id",
        "DrugClass": "class_id"}
NAMES = {"Drug": "name", "Reaction": "pt_name", "Condition": "name", "Target": "name", "DrugClass": "name"}
NODE_ATTRS = {"DrugClass": ["is_group", "n_structs_total", "class_source"]}   # node properties kept on paths
TYPES = ["CAUSES", "REPORTED_WITH", "INDICATED_FOR", "CONTRAINDICATED_IN", "TARGETS", "IN_CLASS", "INTERACTS_WITH"]
SYMMETRIC = {"INTERACTS_WITH"}            # stored lower -> higher key; direction carries no meaning
CORE = ["edge_id", "source", "source_version", "source_date", "source_date_basis", "source_ref", "evidence_class",
        "extraction_method"]
COMPONENTS = ["w_source", "evidence_strength", "evidence_rule", "recency", "flag_factor", "flag_rule", "absence_factor",
              "absence_rule", "absence_ref", "confidence", "confidence_params"]
FACTORS = ["w_source", "evidence_strength", "recency", "flag_factor", "absence_factor"]   # confidence = product

STEP = re.compile(r"(<)?-\[:([A-Z_|]+)\]-(>)?")
NODE = re.compile(r"\((?::([A-Za-z]+))?\)")


def load_config() -> dict:
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8"))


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
    attrs: dict = field(default_factory=dict)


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
    edges_n: int                   # path length in edges
    signature: str
    nodes: list[NodeInfo]
    edges: list[EdgeStep]
    pattern: str | None = None     # the pattern (or type-restricted query) that produced the path
    shape: str | None = None       # interaction shape name (interaction_paths only)
    kind: str | None = None        # direct / inference (interaction_paths only)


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
    max_edges: int
    paths: list[Path] = field(default_factory=list)
    queries: list[QueryReport] = field(default_factory=list)

    @property
    def complete(self) -> bool:
        return not any(q.truncated or q.timed_out for q in self.queries)

    def to_dict(self) -> dict:
        return {"start": asdict(self.start), "end": asdict(self.end), "max_edges": self.max_edges,
                "complete": self.complete, "n_paths": len(self.paths),
                "queries": [asdict(q) for q in self.queries], "paths": [asdict(p) for p in self.paths]}


@dataclass
class EvidenceGroup:
    key: list[str]                 # sorted source identifiers behind the path
    representative: Path           # fewest edges, then edge_id order
    members: list[Path]            # every path with this key, representative included

    def to_dict(self) -> dict:
        return {"key": self.key, "n_members": len(self.members), "representative": asdict(self.representative),
                "collapsed": [{"signature": m.signature, "edge_ids": [e.core["edge_id"] for e in m.edges]}
                              for m in self.members if m is not self.representative]}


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


def _tokens(pattern: str) -> tuple[list[tuple[bool, str, bool]], list[str | None]]:
    """Split a pattern into steps (left arrow, types, right arrow) and intermediate labels, validating it."""
    steps, labels, pos = [], [], 0
    while pos < len(pattern):
        m = STEP.match(pattern, pos)
        if not m:
            raise ValueError(f"pattern {pattern!r}: expected a relationship at position {pos}")
        left, types, right = bool(m.group(1)), m.group(2), bool(m.group(3))
        if left and right:
            raise ValueError(f"pattern {pattern!r}: relationship with two directions")
        bad = set(types.split("|")) - set(TYPES)
        if bad:
            raise ValueError(f"pattern {pattern!r}: unknown relationship types {bad}")
        steps.append((left, types, right))
        pos = m.end()
        if pos == len(pattern):
            break
        n = NODE.match(pattern, pos)
        if not n:
            raise ValueError(f"pattern {pattern!r}: expected a node at position {pos}")
        if n.group(1) and n.group(1) not in KEYS:
            raise ValueError(f"pattern {pattern!r}: unknown label {n.group(1)!r}")
        labels.append(n.group(1))
        pos = n.end()
    if not steps or len(labels) != len(steps) - 1:
        raise ValueError(f"pattern {pattern!r} must start and end with a relationship")
    return steps, labels


def _render(steps, labels, named: bool) -> str:
    parts = []
    for i, (left, types, right) in enumerate(steps):
        var = f"r{i}" if named else ""
        parts.append(f"{'<' if left else ''}-[{var}:{types}]-{'>' if right else ''}")
        if i < len(labels):
            parts.append(f"({'n' + str(i) if named else ''}{':' + labels[i] if labels[i] else ''})")
    return "".join(parts)


def parse_pattern(pattern: str) -> tuple[str, int, list[str], list[str | None]]:
    """Validate a pattern; return (Cypher fragment, edge count, relationship types per step, intermediate labels)."""
    steps, labels = _tokens(pattern)
    return _render(steps, labels, named=True), len(steps), [s[1] for s in steps], labels


def reverse_pattern(pattern: str) -> str:
    """The same pattern read from the other endpoint."""
    steps, labels = _tokens(pattern)
    return _render([(r, t, l) for l, t, r in reversed(steps)], list(reversed(labels)), named=False)


@dataclass(frozen=True)
class Shape:
    name: str
    kind: str
    pattern: str                   # as written in the config
    patterns: tuple[str, ...]      # pattern, plus its reverse when it is not its own mirror image


def shape_violations(pattern: str, constraints: dict) -> list[str]:
    """Reasons a pattern breaks the interaction-shape constraints ([] if it meets them)."""
    steps, labels = _tokens(pattern)
    types = [set(s[1].split("|")) for s in steps]
    out = []
    n_ddi = sum("INTERACTS_WITH" in ts for ts in types)
    if n_ddi > constraints["max_interacts_with"]:
        out.append(f"{n_ddi} INTERACTS_WITH edges > {constraints['max_interacts_with']}")
    bad = set().union(*types) & set(constraints["forbidden_types"])
    if bad:
        out.append(f"forbidden relationship types {sorted(bad)}")
    bad = set(labels) & set(constraints["forbidden_labels"])
    if bad:
        out.append(f"forbidden node labels {sorted(bad)}")
    if constraints.get("intermediate_labels_required") and None in labels:
        out.append("an intermediate node has no label")
    return out


def interaction_shapes(cfg: dict, include_disabled: bool = False) -> list[Shape]:
    """Shapes from config/paths.yaml, after checking every listed shape against the constraints."""
    sc = cfg["interaction_shapes"]
    shapes, names = [], set()
    for s in sc["shapes"]:
        if s["name"] in names:
            raise ValueError(f"duplicate shape name {s['name']!r}")
        names.add(s["name"])
        if s["kind"] not in ("direct", "inference"):
            raise ValueError(f"shape {s['name']}: kind must be direct or inference")
        why = shape_violations(s["pattern"], sc["constraints"])
        if why:
            raise ValueError(f"shape {s['name']} breaks the constraints: {'; '.join(why)}")
        rev = reverse_pattern(s["pattern"])
        pats = (s["pattern"],) if rev == s["pattern"] else (s["pattern"], rev)
        if s["enabled"] or include_disabled:
            shapes.append(Shape(s["name"], s["kind"], s["pattern"], pats))
    return shapes


# Every path query ends with _RETURN, formatted with guard=claim_path(): its WHERE keeps only paths whose every
# edge is a claim edge (src/kg/common.py): no negated label edge, and no edge of a source outside the active
# graph configuration.
_RETURN = """
WHERE size(coll.distinct(nodes(p))) = length(p) + 1 - size([r IN relationships(p) WHERE startNode(r) = endNode(r)])
  AND {guard} {extra}
RETURN [n IN nodes(p) | {{labels: labels(n), props: properties(n)}}] AS nodes,
       [i IN range(0, length(p) - 1) |
          {{type: type(relationships(p)[i]), props: properties(relationships(p)[i]),
           forward: startNode(relationships(p)[i]) = nodes(p)[i]}}] AS rels
{limit}"""


def _node(labels, props: dict) -> NodeInfo:
    label = next(l for l in labels if l in KEYS)
    return NodeInfo(label, str(props[KEYS[label]]), props.get(NAMES[label]),
                    {k: props.get(k) for k in NODE_ATTRS.get(label, [])})


def _path(rec, pattern: str | None) -> Path:
    nodes = [_node(n["labels"], n["props"]) for n in rec["nodes"]]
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
    return Path(len(edges), " ".join(sig), nodes, edges, pattern)


def _sort(paths: list[Path]) -> None:
    paths.sort(key=lambda p: (p.edges_n, p.signature, [e.core["edge_id"] for e in p.edges]))


def _specs(patterns, rel_types, max_edges) -> list[tuple[int, str, str]]:
    if patterns is not None:
        specs = []
        for pat in patterns:
            frag, n, _, _ = parse_pattern(pat)
            if n <= max_edges:
                specs.append((n, pat, f"MATCH p = (a){frag}(b)"))
            else:
                log.info("  pattern %s has %d edges > max_edges %d: skipped", pat, n, max_edges)
        return sorted(specs, key=lambda s: s[0])
    types = rel_types or TYPES
    bad = set(types) - set(TYPES)
    if bad:
        raise ValueError(f"unknown relationship types {bad}")
    alt = "|".join(types)
    return [(k, f"[:{alt}*{k}]", f"MATCH p = (a)-[:{alt}*{k}]-(b)") for k in range(1, max_edges + 1)]


def enumerate_paths(session, start: NodeRef, end: NodeRef, *, max_edges: int = 3, rel_types: list[str] | None = None,
                    patterns: list[str] | None = None, max_paths: int = 10_000, timeout_s: float = 120) -> PathSet:
    """All simple paths start..end of 1..max_edges relationships, restricted by rel_types or patterns.

    max_paths caps the total number of paths returned by the call (shortest first); timeout_s limits each
    query. Either limit being hit is recorded in PathSet.queries and makes PathSet.complete false.
    """
    if not 1 <= max_edges <= 3:
        raise ValueError("max_edges must be 1, 2 or 3")
    if rel_types is not None and patterns is not None:
        raise ValueError("give rel_types or patterns, not both")
    head = (f"MATCH (a:{start.label} {{{KEYS[start.label]}: $a}}) MATCH (b:{end.label} {{{KEYS[end.label]}: $b}}) ")
    ends = session.run(head + "RETURN a, b", a=start.key, b=end.key).single()
    if ends is None:
        raise LookupError(f"node not found: {start} or {end}")
    out = PathSet(_node(ends["a"].labels, dict(ends["a"])), _node(ends["b"].labels, dict(ends["b"])), max_edges)

    budget = max_paths
    for _, spec, match in _specs(patterns, rel_types, max_edges):
        t0 = time.time()
        if budget <= 0:
            out.queries.append(QueryReport(spec, 0, True, False, 0.0))
            continue
        try:
            recs = list(session.run(Query(head + match + _RETURN.format(guard=claim_path(), extra="", limit="LIMIT $limit"),
                                          timeout=timeout_s), a=start.key, b=end.key, limit=budget + 1))
            timed_out = False
        except ClientError as e:
            if "TimedOut" not in (e.code or ""):
                raise
            recs, timed_out = [], True
        truncated = len(recs) > budget
        recs = recs[:budget]
        out.paths.extend(_path(r, spec if patterns is not None else None) for r in recs)
        budget -= len(recs)
        out.queries.append(QueryReport(spec, len(recs), truncated, timed_out, round(time.time() - t0, 2)))
    _sort(out.paths)
    return out


def interaction_paths(session, a: NodeRef, b: NodeRef, cfg: dict, *, max_paths: int = 10_000,
                      timeout_s: float = 120, include_disabled: bool = False) -> PathSet:
    """Paths between two drugs in the enabled interaction shapes, each tagged with its shape and kind."""
    shapes = interaction_shapes(cfg, include_disabled)
    by_pattern = {p: s for s in shapes for p in s.patterns}
    ps = enumerate_paths(session, a, b, patterns=list(by_pattern), max_paths=max_paths, timeout_s=timeout_s)
    for p in ps.paths:
        p.shape, p.kind = by_pattern[p.pattern].name, by_pattern[p.pattern].kind
    return ps


def enumerate_all(session, pattern: str, label: str = "Drug") -> dict[tuple[str, str], list[Path]]:
    """Every path matching `pattern` between two nodes of `label`, over the whole graph, grouped by node pair.

    Each undirected path is returned once, oriented from the lower to the higher node key. Used for
    graph-wide statistics; no cap, so only for restricted patterns.
    """
    frag, _, _, _ = parse_pattern(pattern)
    q = (f"MATCH p = (a:{label}){frag}(b:{label})"
         + _RETURN.format(guard=claim_path(), extra=f"AND a.{KEYS[label]} < b.{KEYS[label]}", limit=""))
    out = defaultdict(list)
    for r in session.run(q):
        p = _path(r, pattern)
        out[(p.nodes[0].key, p.nodes[-1].key)].append(p)
    return out


# ---------------------------------------------------------------- evidence de-duplication ----------------------

def edge_identifiers(edge: EdgeStep, a: NodeInfo, b: NodeInfo, cfg: dict) -> list[str]:
    """Source identifiers behind one edge; [] for an identity link (membership of a single-drug class)."""
    ev = cfg["evidence_identity"]
    if edge.type == "IN_CLASS" and ev.get("in_class_single_drug_is_identity"):
        cls = a if a.label == "DrugClass" else b
        if cls.attrs.get("is_group") is not None and not cls.attrs["is_group"]:
            return []
    src = edge.core["source"]
    fields = ev["identifiers"].get(edge.type, {}).get(src, ev["default"])
    ids = []
    for f in fields:
        if f == "@endpoints":     # one assertion per (source, type, node pair)
            ends = sorted([f"{a.label}:{a.key}", f"{b.label}:{b.key}"])   # independent of traversal order
            ids.append(f"{src}:{edge.type}:@endpoints:{ends[0]}:{ends[1]}")
            continue
        v = edge.core.get(f, edge.properties.get(f))
        if v is None:
            raise ValueError(f"edge {edge.core['edge_id']}: identifier property {f!r} missing")
        ids.extend(f"{src}:{f}:{x}" for x in (v if isinstance(v, list) else [v]))
    return ids


def is_class_inference(path: Path) -> bool:
    """An interaction path of an inference shape that passes through a real class (not a single-drug class,
    whose membership is an identity link). Such paths get the inference penalty (config/confidence.yaml)."""
    if path.kind != "inference":
        return False
    return any(n.label == "DrugClass" and not (n.attrs.get("is_group") is not None and not n.attrs["is_group"])
               for n in path.nodes[1:-1])


def evidence_key(path: Path, cfg: dict) -> tuple[str, ...]:
    ids = set()
    for e, a, b in zip(path.edges, path.nodes, path.nodes[1:]):
        ids.update(edge_identifiers(e, a, b, cfg))
    if not ids:
        raise ValueError(f"path with identity links only: {path.signature}")
    return tuple(sorted(ids))


def dedup(paths: list[Path], cfg: dict) -> list[EvidenceGroup]:
    """Collapse paths with the same evidence key; one group per key, in representative order."""
    groups = defaultdict(list)
    for p in paths:
        groups[evidence_key(p, cfg)].append(p)
    out = []
    for key, members in groups.items():
        _sort(members)
        out.append(EvidenceGroup(list(key), members[0], members))
    out.sort(key=lambda g: (g.representative.edges_n, g.representative.signature,
                            [e.core["edge_id"] for e in g.representative.edges]))
    return out


# ---------------------------------------------------------------- test cases -----------------------------------

def check(ps: PathSet) -> None:
    """Structural checks every PathSet must pass."""
    for p in ps.paths:
        assert p.edges_n == len(p.edges) == len(p.nodes) - 1 <= ps.max_edges
        assert (p.nodes[0].key, p.nodes[-1].key) == (ps.start.key, ps.end.key)
        loops = sum(a.key == b.key and a.label == b.label for a, b in zip(p.nodes, p.nodes[1:]))
        assert len({(n.label, n.key) for n in p.nodes}) == len(p.nodes) - loops, "repeated node"
        for e, a, b in zip(p.edges, p.nodes, p.nodes[1:]):
            assert (e.from_key, e.to_key) == (a.key, b.key)
            assert e.core["edge_id"] and e.core["source"] and e.core["source_date"], e.core
            c = e.components
            assert None not in [c[k] for k in FACTORS + ["confidence"]], e.core
            assert abs(c["confidence"] - math.prod(c[k] for k in FACTORS)) < 1e-9, e.core


def summary(ps: PathSet) -> dict:
    return {"start": ps.start.name, "end": ps.end.name, "complete": ps.complete, "n_paths": len(ps.paths),
            "by_signature": dict(Counter(p.signature for p in ps.paths)), "queries": [asdict(q) for q in ps.queries]}


def show(ps: PathSet, what: str, n: int = 5) -> None:
    log.info("%s: %s -> %s: %d paths, complete=%s", what, ps.start.name, ps.end.name, len(ps.paths), ps.complete)
    for q in ps.queries:
        log.info("  query %s: %d returned, truncated=%s, timed_out=%s, %.2fs", q.spec, q.returned, q.truncated,
                 q.timed_out, q.seconds)
    for sig, k in summary(ps)["by_signature"].items():
        log.info("  %5d  %s", k, sig)
    for p in ps.paths[:n]:
        log.info("  path: %s", describe(p))


def describe(p: Path) -> str:
    return " | ".join(
        f"{a.name} -{e.type}[{e.core['source']}, w={e.components['w_source']}, es={e.components['evidence_strength']:.3f},"
        f" rec={e.components['recency']:.3f}, c={e.components['confidence']:.3f}]-> {b.name}"
        for e, a, b in zip(p.edges, p.nodes, p.nodes[1:]))


def dedup_report(s, cfg: dict) -> dict:
    """How often de-duplication fires over every drug pair connected by an enabled interaction shape."""
    pairs, patterns, per_shape = defaultdict(list), [], {}
    for shape in interaction_shapes(cfg):
        for pat in shape.patterns:
            t0 = time.time()
            got = enumerate_all(s, pat)
            n = sum(map(len, got.values()))
            log.info("graph-wide shape %s (%s) %s: %d paths over %d drug pairs (%.1fs)", shape.name, shape.kind, pat,
                     n, len(got), time.time() - t0)
            per_shape[pat] = {"shape": shape.name, "kind": shape.kind, "paths": n, "drug_pairs": len(got)}
            patterns.append(pat)
            for k, v in got.items():
                pairs[k].extend(v)
    n_paths = sum(map(len, pairs.values()))
    fired, groups_after, removed, combos, examples = 0, 0, 0, Counter(), []
    for k, paths in sorted(pairs.items()):
        groups = dedup(paths, cfg)
        groups_after += len(groups)
        big = [g for g in groups if len(g.members) > 1]
        if big:
            fired += 1
        for g in big:
            removed += len(g.members) - 1
            combos[" + ".join(sorted(m.signature for m in g.members))] += 1
            if len(examples) < 5:
                examples.append({"pair": [g.representative.nodes[0].name, g.representative.nodes[-1].name]}
                                | g.to_dict())
    rep = {"config": cfg["version"], "patterns": patterns, "per_shape": per_shape, "drug_pairs": len(pairs), "paths_before": n_paths,
           "groups_after": groups_after, "paths_collapsed": removed, "pairs_where_dedup_fires": fired,
           "collapsed_group_shapes": dict(combos), "examples": examples}
    log.info("de-duplication: %d drug pairs, %d paths -> %d evidence groups; fires for %d pairs (%.1f%%), "
             "%d paths collapsed (%.1f%% of paths)", len(pairs), n_paths, groups_after, fired, 100 * fired / len(pairs),
             removed, 100 * removed / n_paths)
    for c, n in combos.most_common():
        log.info("  %6d groups: %s", n, c)
    return rep


def main() -> None:
    start_logging(log)
    cfg = load_config()
    shapes = interaction_shapes(cfg)
    log.info("config %s; enabled interaction shapes: %s", cfg["version"],
             [f"{x.name} ({x.kind}, {len(x.patterns)} orientation(s))" for x in shapes])
    out = {}
    spot = json.loads((KG / "validation.json").read_text(encoding="utf-8"))["spot_checks"]["class_path_3_edges"]
    expected = sorted({r["partner"] for r in spot})
    log.info("Phase 3 validation: warfarin reaches %d drugs through CYP2C9 Substrates (class path)", len(expected))
    with driver() as d, d.session() as s:
        warfarin = resolve(s, "Drug", "warfarin")

        # 1. Class-mediated interaction paths (3 edges) to every drug Phase 3 found through CYP2C9 Substrates.
        found, cases = [], {}
        for name in expected:
            ps = interaction_paths(s, warfarin, resolve(s, "Drug", name), cfg)
            check(ps)
            via = [p for p in ps.paths if p.edges_n == 3 and p.nodes[1].name == "CYP2C9 Substrates"]
            if via:
                found.append(name)
            cases[name] = summary(ps) | {"paths_via_cyp2c9_substrates": len(via)}
        assert found == expected, f"class paths missing for {set(expected) - set(found)}"
        log.info("check: class path via CYP2C9 Substrates found for all %d drugs", len(found))
        no_direct = [n for n, c in cases.items() if "Drug -INTERACTS_WITH- Drug" not in c["by_signature"]]
        log.info("drugs with only class-mediated paths (no direct INTERACTS_WITH edge): %s", no_direct)
        out["class_paths_cyp2c9"] = {"expected_from_validation": expected, "only_class_mediated": no_direct,
                                     "cases": cases}

        # 2. Detail for one class-only partner and one with a direct edge; de-duplication on both.
        for name in ["rifapentine", "fluconazole"]:
            ps = interaction_paths(s, warfarin, resolve(s, "Drug", name), cfg)
            check(ps)
            show(ps, f"case 2 ({name}), interaction shapes", n=8)
            for p in ps.paths:
                log.info("  shape %s (%s): %s", p.shape, p.kind, p.signature)
            groups = dedup(ps.paths, cfg)
            for g in groups:
                log.info("  evidence group %s: %d member(s); representative %s", g.key, len(g.members),
                         g.representative.signature)
            out[f"warfarin_{name}_patterns"] = ps.to_dict() | {"evidence_groups": [g.to_dict() for g in groups]}
            if name == "fluconazole":
                # the DrugCentral row's direct edge and its single-drug-class copy collapse to the direct edge; other
                # groups (FDA-label edges, drug_to_class paths) are separate evidence (since Phase 2 step 2.8)
                dc = [g for g in groups if any(k.startswith("DrugCentral:ddi_id:") for k in g.key)]
                assert len(dc) == 1 and len(dc[0].members) == 2 and dc[0].representative.edges_n == 1, \
                    "direct edge and its single-drug-class copy must collapse to the direct edge"
                log.info("check: warfarin-fluconazole direct edge and class copy (same ddi row) collapse to one")

        # 3. Same pair with types only (IN_CLASS, INTERACTS_WITH), and with the disabled candidates switched on:
        #    what the shape list excludes.
        rif = resolve(s, "Drug", "rifapentine")
        ps = enumerate_paths(s, warfarin, rif, rel_types=["IN_CLASS", "INTERACTS_WITH"])
        check(ps)
        show(ps, "case 3a, rel_types IN_CLASS|INTERACTS_WITH (no shape restriction)", n=0)
        out["warfarin_rifapentine_types"] = summary(ps)
        ps = interaction_paths(s, warfarin, rif, cfg, include_disabled=True)
        check(ps)
        log.info("case 3b, all listed shapes incl. disabled: %s",
                 dict(Counter(f"{p.shape} ({p.kind})" for p in ps.paths)))
        out["warfarin_rifapentine_all_listed_shapes"] = dict(Counter(p.shape for p in ps.paths))
        a_rev = interaction_paths(s, rif, warfarin, cfg, include_disabled=True)
        assert sorted(sorted(e.core["edge_id"] for e in p.edges) for p in ps.paths) == \
               sorted(sorted(e.core["edge_id"] for e in p.edges) for p in a_rev.paths), "result depends on order"
        log.info("check: same paths whichever drug is given first (incl. asymmetric class_analogy)")

        # 4. Parallel sources: warfarin -> Haemorrhage, 1 edge, every type (SIDER CAUSES and FAERS REPORTED_WITH).
        ps = enumerate_paths(s, warfarin, NodeRef("Reaction", "haemorrhage"), max_edges=1)
        check(ps)
        show(ps, "case 4, 1 edge, all types")
        assert {e.core["source"] for p in ps.paths for e in p.edges} >= {"SIDER", "FAERS"}
        assert len(dedup(ps.paths, cfg)) == len(ps.paths), "different sources must never collapse"
        out["warfarin_haemorrhage_1edge"] = ps.to_dict()

        # 5. Unrestricted 3-edge search with a cap: truncation must be reported, not hidden.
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
        c = cfg["interaction_shapes"]["constraints"]
        for bad in ["-[:REPORTED_WITH]->(:Reaction)<-[:REPORTED_WITH]-", "-[:CAUSES]->(:Reaction)<-[:REPORTED_WITH]-",
                    "-[:INTERACTS_WITH]-(:Drug)-[:INTERACTS_WITH]-", "-[:IN_CLASS]->()<-[:IN_CLASS]-",
                    "-[:IN_CLASS|INTERACTS_WITH]->(:DrugClass)-[:INTERACTS_WITH]-"]:
            assert shape_violations(bad, c), f"constraints accepted {bad!r}"
        log.info("check: constraints reject drug-reaction-drug, two INTERACTS_WITH edges and unlabelled nodes")

        # 7. How often de-duplication fires, graph-wide, over the enabled interaction shapes.
        rep = dedup_report(s, cfg)

    (KG / "paths_examples.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    (KG / "path_dedup.json").write_text(json.dumps(rep, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s and %s", KG / "paths_examples.json", KG / "path_dedup.json")


if __name__ == "__main__":
    main()
