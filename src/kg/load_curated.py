"""Phase 3, step 3.3: load nodes and curated edges (SIDER, DrugCentral) into Neo4j.

Reads the Phase 1 tables and the step 3.2 node tables; follows docs/kg/ontology.md (decisions of
2026-12-24). Re-runnable: nodes are MERGEd on their keys; each (relationship type, source) is deleted
and re-created, so a re-run replaces exactly what this script loaded and touches nothing else (FAERS
and later label edges are untouched).

Edges and what counts as one edge:
  SIDER CAUSES             one per (drug, PT); stitch_ids and MedDRA CUIs of all compounds; frequency
                           rows as parallel lists (freq_*), placebo-arm rows in placebo_freq_*
  SIDER INDICATED_FOR      one per (drug, condition); methods text_mention / NLP_indication
                           (NLP_precondition rows are not indications and are not loaded)
  DrugCentral TARGETS      one per activity record (act_id)
  DrugCentral INDICATED_FOR / CONTRAINDICATED_IN  one per (drug, concept, relationship), all row ids kept
  DrugCentral IN_CLASS     one per (drug, class): FDA EPC/MoA/PE/CS/EXT, MeSH PA, DDI classes
  DrugCentral INTERACTS_WITH  every ddi row as a class-level edge; rows linking two single-structure
                           classes also as ingredient edges (one per drug pair and row, lower -> higher
                           RxCUI, derived_from = single_drug_class); group classes are not expanded

Log: logs/kg_load_curated.log (progress after every batch).
"""
from __future__ import annotations

import pandas as pd

from src.extract.dictionaries import norm_key
from src.ingest.common import PROCESSED, get_logger, start_logging
from src.kg.common import DRUGCENTRAL, EVIDENCE_CLASS, KG, SIDER, delete_edges, driver, write

log = get_logger("kg_load_curated")
RAW_DC = PROCESSED.parent / "raw" / "drugcentral"
CLASS_KEEP = {("FDA", "EPC"), ("FDA", "MoA"), ("FDA", "PE"), ("FDA", "CS"), ("FDA", "EXT"), ("MeSH", "PA")}

NODE_Q = "UNWIND $rows AS r MERGE (n:{label} {{{key}: r.{key}}}) SET n += r"
EDGE_Q = ("UNWIND $rows AS r MATCH (a:{la} {{{ka}: r._a}}) MATCH (b:{lb} {{{kb}: r._b}}) "
          "CREATE (a)-[e:{rel}]->(b) SET e = r, e.source_date = date(r.source_date) "
          "REMOVE e._a, e._b")


def prov(src: dict) -> dict:
    return {**src, "evidence_class": EVIDENCE_CLASS[src["source"]], "extraction_method": "curated"}


def lists_ok(df: pd.DataFrame, name: str) -> None:
    """Neo4j list properties cannot hold nulls; stop rather than write a list with holes."""
    for c in df.columns:
        if df[c].map(lambda v: isinstance(v, list) and any(x is None or x != x for x in v)).any():
            raise SystemExit(f"{name}: list column {c} contains nulls")


def load_edges(s, df, rel, la, ka, lb, kb, src, what):
    df = df.assign(**{k: v for k, v in prov(src).items()})
    lists_ok(df, what)
    if df.edge_id.duplicated().any():
        raise SystemExit(f"{what}: duplicate edge_id")
    n = write(s, EDGE_Q.format(la=la, ka=ka, lb=lb, kb=kb, rel=rel), df, log, what)
    log.info("%s: %d edges", what, n)
    return n


def main() -> None:
    start_logging(log)
    rmap = pd.read_parquet(KG / "rxcui_map.parquet").set_index("rxcui_as_given").rxcui.to_dict()
    to_c = lambda x: rmap.get(str(x), str(x))
    drugs = pd.read_parquet(KG / "drug_nodes.parquet")
    D = set(drugs.rxcui)

    def universe(df):
        df = df[df.ingredient_rxcui.notna()].copy()
        df["rxcui"] = df.ingredient_rxcui.astype(str).map(to_c)
        out = df[df.rxcui.isin(D)]
        if len(out) < len(df):
            log.info("  rows outside the drug universe skipped: %d", len(df) - len(out))
        return out

    # ---------- SIDER ----------
    se = pd.read_parquet(PROCESSED / "sider_side_effects.parquet")
    se = universe(se[se.in_drug_names.astype(bool)])
    se["pt_key"] = se.pt_name.map(norm_key)
    fr = pd.read_parquet(PROCESSED / "sider_frequencies.parquet")
    fr = universe(fr[fr.in_drug_names.astype(bool)])
    fr["pt_key"] = fr.pt_name.map(norm_key)
    si = pd.read_parquet(PROCESSED / "sider_indications.parquet")
    si = universe(si[si.in_drug_names.astype(bool)])
    log.info("SIDER indications by method: %s; NLP_precondition rows not loaded", si.method.value_counts().to_dict())
    si = si[si.method != "NLP_precondition"]

    # ---------- DrugCentral ----------
    tg = universe(pd.read_parquet(PROCESSED / "drugcentral_targets.parquet"))
    ind = universe(pd.read_parquet(PROCESSED / "drugcentral_indications.parquet"))
    pc = universe(pd.read_parquet(PROCESSED / "drugcentral_pharma_class.parquet"))
    keep = [(a, b) in CLASS_KEEP for a, b in zip(pc.class_source, pc.type)]
    log.info("pharma class rows: %d; kept %d; not loaded %s", len(pc), sum(keep),
             pc[[not k for k in keep]].groupby(["class_source", "type"]).size().to_dict())
    pc = pc[keep].copy()
    pc["class_id"] = "dc_class:" + pc.class_source + ":" + pc.class_code.fillna(pc.name).astype(str)
    dcl = universe(pd.read_parquet(PROCESSED / "drugcentral_drug_class.parquet"))
    dcl["class_id"] = "dc_ddiclass:" + dcl.class_name
    ddi = pd.read_parquet(PROCESSED / "drugcentral_ddi.parquet")
    cls = pd.read_parquet(RAW_DC / "drug_class.parquet")
    s2 = pd.read_parquet(RAW_DC / "struct2drgclass.parquet")
    n_structs = s2.merge(cls, left_on="drug_class_id", right_on="id").groupby("name").struct_id.nunique().to_dict()
    # structures kept for more than one ingredient (a combination product such as benzamycin): Phase 1
    # attributes their facts to each ingredient; the edges say so
    dm = pd.read_parquet(PROCESSED / "drugcentral_drug_map.parquet")
    dm = dm[dm.kept.astype(bool)]
    nm = dm.assign(r=dm.ingredient_rxcui.astype(str).map(to_c)).groupby("struct_id").r.nunique()
    MULTI = set(nm[nm > 1].index.astype(int))
    log.info("DrugCentral structures kept for more than one ingredient: %s", dm[dm.struct_id.isin(MULTI)]
             .groupby("struct_name").ingredient_name.agg(lambda x: sorted(set(x))).to_dict())

    # ---------- nodes ----------
    reactions = (se.groupby("pt_key").agg(pt_name=("pt_name", "first"),
                                          sider_umls_cuis=("umls_cui", lambda s: sorted(set(s.dropna()))))
                 .reset_index().assign(in_sider=True))
    dci = ind.assign(condition_id=[f"cui:{c}" if isinstance(c, str) and c else f"dc_concept:{i}"
                                   for c, i in zip(ind.umls_cui, ind.concept_id)])
    sic = si.assign(condition_id="cui:" + si.umls_cui.astype(str))
    c1 = dci.groupby("condition_id").agg(
        name=("concept_name", "first"), umls_cui=("umls_cui", "first"),
        dc_concept_ids=("concept_id", lambda s: sorted({int(x) for x in s})),
        snomed_ids=("snomed_conceptid", lambda s: sorted({str(int(x)) for x in s.dropna()})),
        semantic_types=("cui_semantic_type", lambda s: sorted(set(s.dropna()))))
    c2 = sic.groupby("condition_id").agg(meddra_pt=("pt_name", "first"), umls_cui_sider=("umls_cui", "first"))
    conds = c1.join(c2, how="outer")
    conds["umls_cui"] = conds.umls_cui.fillna(conds.umls_cui_sider)
    conds["name"] = conds.name.fillna(conds.meddra_pt)
    conds["in_drugcentral"] = conds.index.isin(c1.index)
    conds["in_sider"] = conds.index.isin(c2.index)
    for c in ["dc_concept_ids", "snomed_ids", "semantic_types"]:
        conds[c] = conds[c].map(lambda v: v if isinstance(v, list) else [])
    conds = conds.drop(columns="umls_cui_sider").reset_index()
    log.info("Condition nodes: %d (DrugCentral %d, SIDER %d, both %d)", len(conds), int(conds.in_drugcentral.sum()),
             int(conds.in_sider.sum()), int((conds.in_drugcentral & conds.in_sider).sum()))
    targets = (tg.assign(target_id="dc_target:" + tg.target_id.astype(str))
               .groupby("target_id").agg(name=("target_name", "first"), target_class=("target_class", "first"),
                                         accession=("accession", "first"), genes=("gene", "first"),
                                         swissprot=("swissprot", "first"), organism=("organism", "first"),
                                         tdl=("tdl", "first")).reset_index())
    classes = pd.concat([
        pc.groupby("class_id").agg(name=("name", "first"), class_source=("class_source", "first"),
                                   class_type=("type", "first")).reset_index().assign(is_ddi_class=False),
        pd.DataFrame({"name": sorted(set(ddi.drug_class1) | set(ddi.drug_class2) | set(dcl.class_name))})
        .assign(class_id=lambda d: "dc_ddiclass:" + d.name, class_source="DrugCentral DDI class",
                class_type="ddi_class", is_ddi_class=True),
    ], ignore_index=True)
    grp = cls.set_index("name").is_group.to_dict()
    classes["is_group"] = classes.name.map(grp).where(classes.is_ddi_class)
    classes["n_structs_total"] = classes.name.map(n_structs).where(classes.is_ddi_class)

    with driver() as d, d.session() as s:
        dn = drugs.copy()
        for c in ["stitch_ids", "merged_rxcuis", "dc_struct_ids"]:
            dn[c] = dn[c].map(list)
        write(s, NODE_Q.format(label="Drug", key="rxcui"), dn, log, "Drug nodes")
        write(s, NODE_Q.format(label="Reaction", key="pt_key"), reactions, log, "Reaction nodes (SIDER)")
        write(s, NODE_Q.format(label="Condition", key="condition_id"), conds, log, "Condition nodes")
        write(s, NODE_Q.format(label="Target", key="target_id"), targets, log, "Target nodes")
        write(s, NODE_Q.format(label="DrugClass", key="class_id"), classes, log, "DrugClass nodes")

        for rel, src in [("CAUSES", "SIDER"), ("INDICATED_FOR", "SIDER"), ("TARGETS", "DrugCentral"),
                         ("INDICATED_FOR", "DrugCentral"), ("CONTRAINDICATED_IN", "DrugCentral"),
                         ("IN_CLASS", "DrugCentral"), ("INTERACTS_WITH", "DrugCentral")]:
            delete_edges(s, rel, src, log)

        # SIDER CAUSES
        g = se.groupby(["rxcui", "pt_key"])
        causes = g.agg(stitch_ids=("stitch_id", lambda x: sorted(set(x))),
                       umls_cuis=("umls_cui", lambda x: sorted(set(x.dropna())))).reset_index()
        def flists(part, prefix):
            part = part.sort_values(["stitch_id", "freq_lower", "freq_upper", "freq_desc"])
            return part.groupby(["rxcui", "pt_key"]).agg(**{
                f"{prefix}desc": ("freq_desc", list), f"{prefix}lower": ("freq_lower", list),
                f"{prefix}upper": ("freq_upper", list), f"{prefix}stitch_ids": ("stitch_id", list),
                f"{prefix}stitch_stereo": ("stitch_stereo", lambda x: [str(v) for v in x])})
        fa = flists(fr[~fr.placebo.astype(bool)], "freq_")
        fp = flists(fr[fr.placebo.astype(bool)], "placebo_freq_")
        orphan = set(fa.index) | set(fp.index)
        orphan -= set(zip(causes.rxcui, causes.pt_key))
        log.info("SIDER frequency pairs without a side-effect row (skipped): %d %s", len(orphan), sorted(orphan))
        causes = causes.set_index(["rxcui", "pt_key"]).join(fa).join(fp).reset_index()
        for c in [c for c in causes.columns if c.startswith(("freq_", "placebo_freq_"))]:
            causes[c] = causes[c].map(lambda v: v if isinstance(v, list) else [])
        causes["has_frequency"] = causes.freq_desc.map(len) > 0
        causes["has_placebo_frequency"] = causes.placebo_freq_desc.map(len) > 0
        causes["edge_id"] = "SIDER:CAUSES:" + causes.rxcui + ":" + causes.pt_key
        causes["source_ref"] = "SIDER 4.1 meddra_all_se/meddra_freq; STITCH " + causes.stitch_ids.map(";".join)
        log.info("SIDER CAUSES: %d side-effect rows -> %d edges; with frequency %d, with placebo frequency %d",
                 len(se), len(causes), int(causes.has_frequency.sum()), int(causes.has_placebo_frequency.sum()))
        load_edges(s, causes.rename(columns={"rxcui": "_a", "pt_key": "_b"}), "CAUSES", "Drug", "rxcui",
                   "Reaction", "pt_key", SIDER, "SIDER CAUSES")

        # SIDER INDICATED_FOR
        sie = sic.groupby(["rxcui", "condition_id"]).agg(
            methods=("method", lambda x: sorted(set(x))), stitch_ids=("stitch_id", lambda x: sorted(set(x))),
            meddra_pt=("pt_name", "first")).reset_index()
        sie["edge_id"] = "SIDER:INDICATED_FOR:" + sie.rxcui + ":" + sie.condition_id
        sie["source_ref"] = "SIDER 4.1 meddra_all_indications; STITCH " + sie.stitch_ids.map(";".join)
        load_edges(s, sie.rename(columns={"rxcui": "_a", "condition_id": "_b"}), "INDICATED_FOR", "Drug", "rxcui",
                   "Condition", "condition_id", SIDER, "SIDER INDICATED_FOR")

        # DrugCentral TARGETS
        te = tg.assign(_b="dc_target:" + tg.target_id.astype(str), _a=tg.rxcui,
                       edge_id="DrugCentral:TARGETS:act:" + tg.act_id.astype(str) + ":" + tg.rxcui,
                       from_multi_ingredient_structure=tg.struct_id.astype(int).isin(MULTI),
                       has_measured_value=tg.act_value.notna(),
                       source_ref="DrugCentral act_table_full act_id=" + tg.act_id.astype(str))
        te = te[["_a", "_b", "edge_id", "source_ref", "act_id", "struct_id", "act_source", "act_source_url",
                 "act_ref_id", "act_type", "act_value", "act_unit", "relation", "action_type", "moa", "moa_source",
                 "moa_source_url", "moa_ref_id", "is_moa", "is_human", "is_cyp", "is_enzyme", "has_measured_value",
                 "from_multi_ingredient_structure"]]
        log.info("DrugCentral TARGETS: %d activity rows; is_moa %d, is_cyp %d (binding/activity, not metabolism), "
                 "with measured value %d", len(te), int(te.is_moa.sum()), int(te.is_cyp.sum()),
                 int(te.has_measured_value.sum()))
        load_edges(s, te, "TARGETS", "Drug", "rxcui", "Target", "target_id", DRUGCENTRAL, "DrugCentral TARGETS")

        # DrugCentral INDICATED_FOR / CONTRAINDICATED_IN
        ie = dci.groupby(["rxcui", "condition_id", "concept_id", "relationship_name"]).agg(
            dc_row_ids=("id", lambda x: sorted({int(v) for v in x})),
            struct_ids=("struct_id", lambda x: sorted({int(v) for v in x})),
            evidence_tier=("evidence_tier", "first"), concept_name=("concept_name", "first")).reset_index()
        ie["from_multi_ingredient_structure"] = ie.struct_ids.map(lambda v: any(x in MULTI for x in v))
        ie["rel"] = ie.relationship_name.map(lambda r: "CONTRAINDICATED_IN" if r == "contraindication" else "INDICATED_FOR")
        ie["edge_id"] = ("DrugCentral:" + ie.rel + ":" + ie.rxcui + ":" + ie.concept_id.astype(str) + ":"
                         + ie.relationship_name.str.replace(" ", "_"))
        ie["source_ref"] = "DrugCentral omop_relationship id=" + ie.dc_row_ids.map(lambda v: ";".join(map(str, v)))
        log.info("DrugCentral indication rows %d -> edges %d %s", len(dci), len(ie),
                 ie.groupby(["rel", "relationship_name"]).size().to_dict())
        for rel in ["INDICATED_FOR", "CONTRAINDICATED_IN"]:
            part = ie[ie.rel == rel].drop(columns="rel").rename(columns={"rxcui": "_a", "condition_id": "_b"})
            load_edges(s, part, rel, "Drug", "rxcui", "Condition", "condition_id", DRUGCENTRAL, f"DrugCentral {rel}")

        # DrugCentral IN_CLASS
        ce = pd.concat([
            pc.groupby(["rxcui", "class_id"]).agg(struct_ids=("struct_id", lambda x: sorted({int(v) for v in x})),
                                                  dc_row_ids=("id", lambda x: sorted({int(v) for v in x})),
                                                  class_type=("type", "first")).reset_index()
            .assign(source_table="pharma_class"),
            dcl.groupby(["rxcui", "class_id"]).agg(struct_ids=("struct_id", lambda x: sorted({int(v) for v in x})))
            .reset_index().assign(dc_row_ids=lambda d: [[] for _ in range(len(d))], class_type="ddi_class",
                                  source_table="struct2drgclass"),
        ], ignore_index=True)
        ce["edge_id"] = "DrugCentral:IN_CLASS:" + ce.rxcui + ":" + ce.class_id
        ce["source_ref"] = "DrugCentral " + ce.source_table
        log.info("DrugCentral IN_CLASS: %d edges %s", len(ce), ce.class_type.value_counts().to_dict())
        load_edges(s, ce.rename(columns={"rxcui": "_a", "class_id": "_b"}), "IN_CLASS", "Drug", "rxcui",
                   "DrugClass", "class_id", DRUGCENTRAL, "DrugCentral IN_CLASS")

        # DrugCentral INTERACTS_WITH
        base = ddi.assign(source_ref="DrugCentral ddi ddi_id=" + ddi.ddi_id.astype(str))
        base = base[["ddi_id", "drug_class1", "drug_class2", "ddi_risk", "description", "ddi_ref_id", "source_id",
                     "source_ref"]]
        cl = base.assign(_a="dc_ddiclass:" + base.drug_class1, _b="dc_ddiclass:" + base.drug_class2,
                         level="class", derived_from="ddi_row",
                         edge_id="DrugCentral:INTERACTS_WITH:class:" + base.ddi_id.astype(str))
        load_edges(s, cl, "INTERACTS_WITH", "DrugClass", "class_id", "DrugClass", "class_id", DRUGCENTRAL,
                   "DrugCentral INTERACTS_WITH (class level)")
        mem = dcl.groupby("class_name").rxcui.agg(lambda x: sorted(set(x))).to_dict()
        rows, n_single, n_self, n_unmatched = [], 0, 0, 0
        for r in base.itertuples(index=False):
            if n_structs.get(r.drug_class1, 0) != 1 or n_structs.get(r.drug_class2, 0) != 1:
                continue
            n_single += 1
            m1, m2 = mem.get(r.drug_class1, []), mem.get(r.drug_class2, [])
            if not m1 or not m2:
                n_unmatched += 1
                continue
            for a in m1:
                for b in m2:
                    if a == b:
                        n_self += 1
                        continue
                    lo, hi = sorted([a, b], key=int)
                    rows.append({**r._asdict(), "_a": lo, "_b": hi, "level": "ingredient",
                                 "derived_from": "single_drug_class",
                                 "edge_id": f"DrugCentral:INTERACTS_WITH:ddi:{r.ddi_id}:{lo}:{hi}"})
        ing = pd.DataFrame(rows)
        log.info("ddi rows linking two single-structure classes: %d; a class with no drug in the universe: %d; "
                 "same drug on both sides: %d; ingredient edges: %d over %d drug pairs; group-class rows kept at "
                 "class level only: %d", n_single, n_unmatched, n_self, len(ing),
                 ing.groupby(["_a", "_b"]).ngroups, len(base) - n_single)
        load_edges(s, ing, "INTERACTS_WITH", "Drug", "rxcui", "Drug", "rxcui", DRUGCENTRAL,
                   "DrugCentral INTERACTS_WITH (ingredient level)")

        for lab in ["Drug", "Reaction", "Condition", "Target", "DrugClass"]:
            log.info("graph: %s nodes %d", lab, s.run(f"MATCH (n:{lab}) RETURN count(n) AS n").single()["n"])
        for r in s.run("MATCH ()-[e]->() RETURN type(e) AS t, e.source AS s, count(*) AS n ORDER BY t, s"):
            log.info("graph: %s from %s: %d", r["t"], r["s"], r["n"])


if __name__ == "__main__":
    main()
