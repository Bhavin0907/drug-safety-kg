"""Claim-edge guard (Phase 2 step 2.8; Phase 6 graph configurations).

A negated FDA-label edge must never be read as a positive assertion, and an edge whose source the active
graph configuration leaves out (KG_CONFIGURATION=pre_label: every FDA-label edge) must never be read at all.

FDA-label edges carry polarity = "affirmed" or "negated". A negated edge records that a label DENIES the
relation (for example "no clinically significant interaction was observed"). Phase 4 scoring, Phase 5
graph retrieval and the context package read edges as claims, so each of them must exclude negated edges.
The guard is src.kg.common.claim_edge() / claim_path(); this file makes sure it stays in place.

Three kinds of test:
  * static: every Cypher query in src/ that matches a relationship pattern is either guarded or on an
    explicit allowlist with a reason (writers and maintenance jobs on named sources). A new unguarded
    reader fails the suite.
  * behavioural: inside a transaction that is always rolled back, test nodes are joined by negated
    edges and affirmed control edges; the real query functions must return the controls and never
    the negated edges. A "mutation" check shows the fixture would catch a missing guard.
  * configuration: under pre_label the same fixture's FDA-label edges all disappear and a non-label
    control edge stays.
  * post-load: every negated FDA-label edge in the graph is absent from the path queries between its
    own endpoints (skipped while no label edges are loaded).

Neo4j must be reachable for the behavioural and post-load tests; set SKIP_NEO4J_TESTS=1 to skip them
(the static test always runs).
"""
from __future__ import annotations

import ast
import os
import re
from pathlib import Path

import pytest

from src.kg import paths as P
from src.kg import scoring as S
from src.kg import common as K
from src.kg.common import claim_edge, claim_path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"

GUARD_NAMES = {"claim_edge", "claim_path"}     # affirmed() alone is not enough: it ignores the configuration
CYPHER_REL = re.compile(r"\bMATCH\b[\s\S]*<?-\[")

# Modules that only write or maintain properties on edges of a named source, or count/verify edges.
# None of them returns edges as claims to scoring, retrieval or the context package.
WRITER_MODULES = {
    "src/kg/combination_filter.py": "sets combination_carryover on DrugCentral CONTRAINDICATED_IN edges",
    "src/kg/term_filter.py": "sets term flags on FAERS REPORTED_WITH edges and indication_overlap on "
                             "DrugCentral and FDA-label CONTRAINDICATED_IN edges",
    "src/kg/report_cluster.py": "sets report-cluster flags on FAERS REPORTED_WITH edges",
    "src/kg/shrinkage.py": "writes IC shrinkage statistics on FAERS REPORTED_WITH edges",
    "src/kg/faers_evidence.py": "loads and counts FAERS REPORTED_WITH edges",
    "src/kg/load_curated.py": "loads SIDER and DrugCentral edges; counts edges by type and source",
    "src/kg/load_label.py": "loads FDA-label edges (negated ones with polarity) and counts them; reads no claims",
    "src/kg/confidence.py": "computes c(e) for every edge; a confidence stored on a negated edge asserts nothing "
                            "and is only read through guarded queries",
    "src/kg/snapshot.py": "hashes every edge of the pre-label configuration (verification, not reading claims)",
    "src/kg/validate.py": "Phase 3 sanity checks on DrugCentral interaction and target edges",
    "src/kg/common.py": "count_by_source() counts edges of one source after a load",
}
# Individual unguarded query strings in reader modules: (module, distinctive text) -> reason.
ALLOWED_QUERIES = {
    ("src/kg/paths.py", "MATCH p = (a){frag}(b)"): "fragment; enumerate_paths always appends _RETURN with claim_path()",
    ("src/kg/paths.py", "MATCH p = (a)-[:{alt}*{k}]-(b)"): "fragment; enumerate_paths always appends _RETURN with claim_path()",
    ("src/kg/sensitivity.py", "OPTIONAL MATCH (x)-[f:REPORTED_WITH]->(y)"):
        "absence-evidence join onto the guarded edge e; FAERS REPORTED_WITH edges carry no polarity",
}


# ------------------------------------------------------------------------------------------- static ---------

def _literal(node: ast.AST) -> str | None:
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        return "".join(v.value if isinstance(v, ast.Constant) else "{" + ast.unparse(v.value) + "}"
                       for v in node.values)
    return None


def _scope(node: ast.AST, parent: dict) -> ast.AST:
    """The innermost simple statement holding node; for compound statements only their header part."""
    child = node
    cur = parent.get(node)
    while cur is not None and not isinstance(cur, ast.stmt):
        child, cur = cur, parent.get(cur)
    if isinstance(cur, (ast.For, ast.AsyncFor, ast.While, ast.If, ast.With, ast.AsyncWith, ast.Try,
                        ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
        return child
    return cur


def _uses_guard(node: ast.AST) -> bool:
    return any((isinstance(n, ast.Name) and n.id in GUARD_NAMES) or
               (isinstance(n, ast.Attribute) and n.attr in GUARD_NAMES) for n in ast.walk(node))


def unguarded_queries() -> list[tuple[str, int, str]]:
    out = []
    for f in sorted(SRC.rglob("*.py")):
        rel = f.relative_to(ROOT).as_posix()
        if rel in WRITER_MODULES:
            continue
        tree = ast.parse(f.read_text(encoding="utf-8"))
        parent = {c: p for p in ast.walk(tree) for c in ast.iter_child_nodes(p)}
        for node in ast.walk(tree):
            if isinstance(parent.get(node), ast.JoinedStr):
                continue                       # a part of an f-string; the f-string itself is checked
            text = _literal(node)
            if text is None or not CYPHER_REL.search(text):
                continue
            if isinstance(parent.get(node), ast.Expr):
                continue                       # docstring or bare string, never executed
            if any(m == rel and frag in text for m, frag in ALLOWED_QUERIES):
                continue
            if not _uses_guard(_scope(node, parent)):
                out.append((rel, node.lineno, text[:120]))
    return out


def test_every_relationship_query_is_guarded():
    bad = unguarded_queries()
    assert not bad, ("relationship queries without the claim-edge guard (use src.kg.common.claim_edge or "
                     "claim_path, or add an allowlist entry with a reason):\n"
                     + "\n".join(f"  {m}:{n}: {t}" for m, n, t in bad))


def test_allowlist_entries_still_exist():
    for (mod, frag), _ in ALLOWED_QUERIES.items():
        assert frag in (ROOT / mod).read_text(encoding="utf-8"), f"stale allowlist entry {mod}: {frag}"
    for mod in WRITER_MODULES:
        assert (ROOT / mod).exists(), f"stale writer-module entry {mod}"


def test_static_check_catches_an_unguarded_reader(tmp_path, monkeypatch):
    """The static check itself works: an unguarded query in a new module is reported."""
    pkg = tmp_path / "src"
    pkg.mkdir()
    (pkg / "reader.py").write_text('Q = "MATCH (d:Drug)-[e:CAUSES]->(r:Reaction) RETURN e"\n'
                                   'G = "MATCH (d:Drug)-[e:CAUSES]->(r:Reaction) WHERE " + claim_edge("e")\n'
                                   'A = "MATCH (d:Drug)-[e:CAUSES]->(r:Reaction) WHERE " + affirmed("e")\n',
                                   encoding="utf-8")
    monkeypatch.setitem(globals(), "SRC", pkg)
    monkeypatch.setitem(globals(), "ROOT", tmp_path)
    bad = unguarded_queries()
    assert [(m, n) for m, n, _ in bad] == [("src/reader.py", 1), ("src/reader.py", 3)]   # polarity-only is not enough


def test_guard_conditions():
    assert K.configuration() == "full", "run the suite with KG_CONFIGURATION unset or full"
    assert claim_edge("e") == "coalesce(e.polarity, 'affirmed') <> 'negated'"
    assert claim_path() == "all(r_ IN relationships(p) WHERE coalesce(r_.polarity, 'affirmed') <> 'negated')"
    assert "{guard}" in P._RETURN
    try:
        K.set_configuration("pre_label")
        assert claim_edge("e").endswith("AND NOT coalesce(e.source, '') IN ['FDA label']")
        assert claim_edge("r_") in claim_path()
        assert K.tagged(Path("x/claim_scores.parquet")).name == "claim_scores_pre_label.parquet"
    finally:
        K.set_configuration("full")
    assert K.tagged(Path("x/claim_scores.parquet")).name == "claim_scores.parquet"
    assert K.GRAPH_CONFIGURATIONS["pre_label"] == ["FDA label"]      # the snapshot's excluded source


# ---------------------------------------------------------------------------------------- behavioural ------

def _neo4j_or_skip():
    if os.environ.get("SKIP_NEO4J_TESTS") == "1":
        pytest.skip("SKIP_NEO4J_TESTS=1")
    from src.kg.common import driver
    d = driver()
    d.verify_connectivity()          # fails the test (not skips) when Neo4j is down and no skip was asked for
    return d


class TxSession:
    """A transaction that looks like a session to the query functions (they pass Query objects for timeouts)."""
    def __init__(self, tx):
        self.tx = tx

    def run(self, q, parameters=None, **kw):
        from neo4j import Query
        return self.tx.run(q.text if isinstance(q, Query) else q, parameters, **kw)


PROV = {"source": "FDA label", "source_version": "TEST", "source_date": "2026-01-01"}
FIXTURE = """
CREATE (a:Drug {rxcui: 'TEST:A', name: 'test drug a'}), (b:Drug {rxcui: 'TEST:B', name: 'test drug b'}),
       (c:Drug {rxcui: 'TEST:C', name: 'test drug c'}),
       (rn:Reaction {pt_key: 'test:negated', pt_name: 'test negated reaction'}),
       (ra:Reaction {pt_key: 'test:affirmed', pt_name: 'test affirmed reaction'}),
       (co:Condition {condition_id: 'test:cond', name: 'test condition'}),
       (k1:DrugClass {class_id: 'test:k1', name: 'test class 1'}),
       (k2:DrugClass {class_id: 'test:k2', name: 'test class 2'}),
       (k3:DrugClass {class_id: 'test:k3', name: 'test class 3'}),
       (a)-[:CAUSES $p {edge_id: 'TEST:CAUSES:neg', polarity: 'negated'}]->(rn),
       (a)-[:CAUSES $p {edge_id: 'TEST:CAUSES:aff', polarity: 'affirmed'}]->(ra),
       (a)-[:CONTRAINDICATED_IN $p {edge_id: 'TEST:CI:neg', polarity: 'negated'}]->(co),
       (b)-[:CONTRAINDICATED_IN $p {edge_id: 'TEST:CI:aff', polarity: 'affirmed'}]->(co),
       (a)-[:INDICATED_FOR $p {edge_id: 'TEST:IF:neg', polarity: 'negated'}]->(co),
       (b)-[:INDICATED_FOR $p {edge_id: 'TEST:IF:aff', polarity: 'affirmed'}]->(co),
       (a)-[:INTERACTS_WITH $p {edge_id: 'TEST:DDI:neg', polarity: 'negated'}]->(b),
       (a)-[:INTERACTS_WITH $p {edge_id: 'TEST:DDI:aff', polarity: 'affirmed'}]->(c),
       (a)-[:IN_CLASS $p {edge_id: 'TEST:IC:a1'}]->(k1), (b)-[:IN_CLASS $p {edge_id: 'TEST:IC:b2'}]->(k2),
       (c)-[:IN_CLASS $p {edge_id: 'TEST:IC:c3'}]->(k3),
       (k1)-[:INTERACTS_WITH $p {edge_id: 'TEST:CDDI:neg', polarity: 'negated'}]->(k2),
       (k1)-[:INTERACTS_WITH $p {edge_id: 'TEST:CDDI:aff', polarity: 'affirmed'}]->(k3)
"""
# a non-label control edge: kept under every configuration
SIDER_CONTROL = ("MATCH (c:Drug {rxcui: 'TEST:C'}), (ra:Reaction {pt_key: 'test:affirmed'}) "
                 "CREATE (c)-[:CAUSES {edge_id: 'TEST:CAUSES:sider', source: 'SIDER', source_version: 'TEST', "
                 "source_date: '2015-10-21'}]->(ra)")
LABEL_TEST_EDGES = {"TEST:CAUSES:aff", "TEST:CI:aff", "TEST:IF:aff", "TEST:DDI:aff", "TEST:CDDI:aff"} | {
    "TEST:CAUSES:neg", "TEST:CI:neg", "TEST:IF:neg", "TEST:DDI:neg", "TEST:CDDI:neg"}
# Cypher has no "map literal plus parameter" syntax in CREATE; the fixture is expanded in Python instead.
NEGATED = {"TEST:CAUSES:neg", "TEST:CI:neg", "TEST:IF:neg", "TEST:DDI:neg", "TEST:CDDI:neg"}
CLASS_PATTERN = "-[:IN_CLASS]->(:DrugClass)-[:INTERACTS_WITH]-(:DrugClass)<-[:IN_CLASS]-"


def _fixture_query() -> str:
    prov = ", ".join(f"{k}: '{v}'" for k, v in PROV.items())
    return re.sub(r"\$p \{", "{" + prov + ", ", FIXTURE)


@pytest.fixture(scope="module")
def tx():
    d = _neo4j_or_skip()
    with d.session() as s:
        t = s.begin_transaction()
        try:
            t.run(_fixture_query()).consume()
            t.run(SIDER_CONTROL).consume()
            yield TxSession(t)
        finally:
            t.rollback()                     # nothing is ever committed
    d.close()


def _edge_ids(ps) -> set[str]:
    return {e.core["edge_id"] for p in ps.paths for e in p.edges}


def test_paths_exclude_negated_direct_edges(tx):
    neg = P.enumerate_paths(tx, P.NodeRef("Drug", "TEST:A"), P.NodeRef("Reaction", "test:negated"),
                            rel_types=["CAUSES"], max_edges=1)
    aff = P.enumerate_paths(tx, P.NodeRef("Drug", "TEST:A"), P.NodeRef("Reaction", "test:affirmed"),
                            rel_types=["CAUSES"], max_edges=1)
    assert not neg.paths
    assert _edge_ids(aff) == {"TEST:CAUSES:aff"}


def test_paths_exclude_negated_edge_inside_multihop_path(tx):
    a, b, c = (P.NodeRef("Drug", k) for k in ("TEST:A", "TEST:B", "TEST:C"))
    assert not P.enumerate_paths(tx, a, b, patterns=[CLASS_PATTERN], max_edges=3).paths
    got = P.enumerate_paths(tx, a, c, patterns=[CLASS_PATTERN], max_edges=3)
    assert _edge_ids(got) == {"TEST:IC:a1", "TEST:CDDI:aff", "TEST:IC:c3"}
    anyp = P.enumerate_paths(tx, a, b, max_edges=3)          # unrestricted types, 1..3 edges
    assert not (_edge_ids(anyp) & NEGATED)


def test_interaction_shapes_exclude_negated(tx):
    cfg = P.load_config()
    ab = P.interaction_paths(tx, P.NodeRef("Drug", "TEST:A"), P.NodeRef("Drug", "TEST:B"), cfg)
    ac = P.interaction_paths(tx, P.NodeRef("Drug", "TEST:A"), P.NodeRef("Drug", "TEST:C"), cfg)
    assert not (_edge_ids(ab) & NEGATED)
    assert "TEST:DDI:aff" in _edge_ids(ac)


def test_enumerate_all_excludes_negated(tx):
    pairs = P.enumerate_all(tx, "-[:INTERACTS_WITH]-")
    assert ("TEST:A", "TEST:B") not in pairs
    assert ("TEST:A", "TEST:C") in pairs


def test_scoring_edge_universe_excludes_negated(tx):
    df = S.edge_universe(tx, ["CAUSES", "CONTRAINDICATED_IN", "INDICATED_FOR", "INTERACTS_WITH"])
    ids = set(df.edge_id)
    assert not (ids & NEGATED)
    assert {"TEST:CAUSES:aff", "TEST:CI:aff", "TEST:IF:aff", "TEST:DDI:aff", "TEST:CDDI:aff"} <= ids


@pytest.mark.parametrize("family,types", [("adverse_reaction", "CAUSES"), ("contraindication", "CONTRAINDICATED_IN")])
def test_scoring_direct_claims_exclude_negated(tx, family, types):
    _, label, key, name = S.DIRECT[family]
    rows = tx.run(S.direct_q(types, label, key, name)).data()
    ids = {r["edge_id"] for r in rows if r["edge_id"].startswith("TEST:")}
    want = {"adverse_reaction": {"TEST:CAUSES:aff", "TEST:CAUSES:sider"}, "contraindication": {"TEST:CI:aff"}}[family]
    assert ids == want


def test_mutation_unguarded_query_would_leak(tx):
    """The fixture catches a missing guard: the same query without it returns the negated edge."""
    _, label, key, name = S.DIRECT["contraindication"]
    q = S.direct_q("CONTRAINDICATED_IN", label, key, name).replace(claim_edge("e"), "true")
    ids = {r["edge_id"] for r in tx.run(q).data() if r["edge_id"].startswith("TEST:")}
    assert "TEST:CI:neg" in ids


def test_retriever_near_query_excludes_negated(tx):
    from src.retrieval.graph_retriever import DIRECT_TYPES, near_query
    for fam in DIRECT_TYPES:
        types, olab = DIRECT_TYPES[fam]
        keys = {r["key"] for r in tx.run(near_query(types, olab), k="TEST:A").data()}
        if fam == "adverse_reaction":
            assert keys == {"test:affirmed"}
        else:
            assert keys == set()            # TEST:A's only CONTRAINDICATED_IN edge is negated


def test_context_indication_conflict_excludes_negated(tx):
    from src.retrieval.context import indication_query
    rows = tx.run(indication_query(), a=["TEST:A", "TEST:B"], b=["test:cond"]).data()
    assert {r["edge_id"] for r in rows} == {"TEST:IF:aff"}


# -------------------------------------------------------------------------------------- configurations -----

def test_pre_label_configuration_excludes_every_label_edge(tx):
    """Under pre_label no FDA-label edge reaches any reader; the SIDER control edge still does."""
    from src.retrieval.context import indication_query
    from src.retrieval.graph_retriever import near_query
    a, c = P.NodeRef("Drug", "TEST:A"), P.NodeRef("Drug", "TEST:C")
    ra = P.NodeRef("Reaction", "test:affirmed")
    try:
        K.set_configuration("pre_label")
        ids = set(S.edge_universe(tx, ["CAUSES", "CONTRAINDICATED_IN", "INDICATED_FOR", "INTERACTS_WITH"]).edge_id)
        assert not (ids & LABEL_TEST_EDGES) and "TEST:CAUSES:sider" in ids
        assert not P.enumerate_paths(tx, a, ra, rel_types=["CAUSES"], max_edges=1).paths
        assert _edge_ids(P.enumerate_paths(tx, c, ra, rel_types=["CAUSES"], max_edges=1)) == {"TEST:CAUSES:sider"}
        assert not P.enumerate_paths(tx, a, c, max_edges=3).paths
        assert not P.interaction_paths(tx, a, c, P.load_config()).paths
        assert ("TEST:A", "TEST:C") not in P.enumerate_all(tx, "-[:INTERACTS_WITH]-")
        _, label, key, name = S.DIRECT["adverse_reaction"]
        rows = tx.run(S.direct_q("CAUSES", label, key, name)).data()
        assert {r["edge_id"] for r in rows if r["edge_id"].startswith("TEST:")} == {"TEST:CAUSES:sider"}
        assert not tx.run(near_query(["CAUSES", "REPORTED_WITH"], "Reaction"), k="TEST:A").data()
        assert {r["key"] for r in tx.run(near_query(["CAUSES"], "Reaction"), k="TEST:C").data()} == {"test:affirmed"}
        assert not tx.run(indication_query(), a=["TEST:A", "TEST:B"], b=["test:cond"]).data()
    finally:
        K.set_configuration("full")
    # back in the full configuration the affirmed label edges return
    assert _edge_ids(P.enumerate_paths(tx, a, ra, rel_types=["CAUSES"], max_edges=1)) == {"TEST:CAUSES:aff"}


# ------------------------------------------------------------------------------------------ post-load -------

def test_loaded_negated_label_edges_never_reach_paths():
    d = _neo4j_or_skip()
    q = ("MATCH (a)-[e]->(b) WHERE e.source = 'FDA label' AND e.polarity = 'negated' "
         "RETURN type(e) AS t, e.edge_id AS edge_id, labels(a)[0] AS la, labels(b)[0] AS lb, "
         "properties(a) AS pa, properties(b) AS pb ORDER BY edge_id")
    with d.session() as s:
        rows = s.run(q).data()
        if not rows:
            pytest.skip("no negated FDA-label edges loaded yet")
        for r in rows:
            if r["t"] not in P.TYPES:
                continue                     # types outside the path vocabulary are never traversed
            a = P.NodeRef(r["la"], r["pa"][P.KEYS[r["la"]]])
            b = P.NodeRef(r["lb"], r["pb"][P.KEYS[r["lb"]]])
            ps = P.enumerate_paths(s, a, b, rel_types=[r["t"]], max_edges=1)
            assert r["edge_id"] not in _edge_ids(ps), r
    d.close()
