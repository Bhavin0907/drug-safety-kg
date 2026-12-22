"""Phase 1, step 3: DrugCentral targets, indications, pharmacologic classes and class-level DDIs.

Drug universe: the mapped SIDER drugs (sider_drugs.parquet, in_drug_names and an
ingredient RxCUI). Drugs are joined to DrugCentral structures by identifiers only:
  rxnorm  DrugCentral RXNORM identifiers resolved to their ingredient (IN): Step 1
          lookup first, RxNav (cached) for RxCUIs outside the Prescribable files.
          (DrugCentral's RxCUIs are a mix of IN, PIN, BN and retired concepts.)
  unii    UNII codes from the drug's PubChem records (flat + stereo CIDs)
  pubchem the drug's flat or stereo PubChem CIDs
Multi-structure rule: a candidate structure is kept if its own RxCUIs resolve to
the drug's ingredient, or it has no RxCUI to check; a structure resolving only to
other ingredients is dropped and flagged. struct_id is kept on every output row;
deduplicating salt and parent structures is left to Phase 3.

Every output row carries source, source_version and source_date (DrugCentral
dbversion), plus the row's original evidence source where DrugCentral gives one.

Inputs:  data/processed/sider_drugs.parquet, rxnorm_name_lookup.parquet,
         data/raw/pubchem_cache/, DrugCentral public Postgres (snapshot)
Snapshot: data/raw/drugcentral/<table>.parquet (re-used unless --refresh); explicit
         columns per table; act_table_full is fetched in primary-key chunks of
         CHUNK_ROWS (data/raw/drugcentral/act_table_full_parts/)
Outputs (data/processed/): drugcentral_drug_map, drugcentral_targets,
         drugcentral_indications, drugcentral_pharma_class, drugcentral_drug_class,
         drugcentral_ddi (.parquet)

Usage (from repo root):
    .venv\\Scripts\\python.exe -m src.ingest.drugcentral [--refresh]
"""

from __future__ import annotations

import argparse
import json
import os
import time
import warnings

import pandas as pd
import psycopg2
from dotenv import load_dotenv

from src.ingest import rxnav
from src.ingest.common import LOGS, PROCESSED, RAW, get_logger, start_logging

SNAP = RAW / "drugcentral"
MANUAL = PROCESSED.parent / "manual" / "drugcentral_decisions.csv"  # tracked in git; applied last
log = get_logger("drugcentral")
rxnav.log = log

# Public read-only DrugCentral instance (documented in CLAUDE.md); overridable via .env.
load_dotenv()
DB = dict(host=os.getenv("DRUGCENTRAL_HOST", "unmtid-dbs.net"), port=int(os.getenv("DRUGCENTRAL_PORT", "5433")),
          dbname=os.getenv("DRUGCENTRAL_DB", "drugcentral"), user=os.getenv("DRUGCENTRAL_USER", "drugman"),
          password=os.getenv("DRUGCENTRAL_PASSWORD", "dosage"), connect_timeout=60,
          # server-side cap per query (15 min; the public server took 8 min for identifier on
          # 2026-12-20), so a stalled query fails instead of hanging forever
          options="-c statement_timeout=900000",
          # TCP keepalives detect a dead connection on the client side
          keepalives=1, keepalives_idle=30, keepalives_interval=10, keepalives_count=3)
QUERY_RETRIES = 3

# Snapshot: explicit columns per table (no select *). Large or unused columns are left out
# (structures: molfile/images; act_table_full: act_comment, first_in_class;
# target_dictionary: protein_components, which td2tc already encodes).
TABLES = {
    "dbversion": ["version", "dtime"],
    "identifier": ["id", "identifier", "id_type", "struct_id", "parent_match"],
    "structures": ["id", "name", "cas_reg_no", "inchikey", "stem"],
    "act_table_full": ["act_id", "struct_id", "target_id", "target_name", "target_class", "accession", "gene",
                       "swissprot", "organism", "act_value", "act_unit", "act_type", "relation", "act_source",
                       "act_source_url", "act_ref_id", "action_type", "moa", "moa_source", "moa_source_url",
                       "moa_ref_id", "tdl"],
    "target_dictionary": ["id", "name", "target_class", "protein_type", "tdl"],
    "target_component": ["id", "accession", "swissprot", "organism", "name", "gene", "geneid", "tdl"],
    "td2tc": ["target_id", "component_id"],
    "omop_relationship": ["id", "struct_id", "concept_id", "relationship_name", "concept_name", "umls_cui",
                          "snomed_full_name", "cui_semantic_type", "snomed_conceptid"],
    "pharma_class": ["id", "struct_id", "type", "name", "class_code", "source"],
    "drug_class": ["id", "name", "is_group", "source"],
    "struct2drgclass": ["id", "struct_id", "drug_class_id"],
    "ddi": ["id", "drug_class1", "drug_class2", "ddi_ref_id", "ddi_risk", "description", "source_id"],
    "ddi_risk": ["id", "risk", "ddi_ref_id"],
    "data_source": ["src_id", "source_name"],
}
# Single selects of large tables stalled on the public server (act_table_full twice,
# ddi once; 2026-12-20). Every table with more than CHUNK_MIN_ROWS rows is downloaded in
# CHUNK_ROWS chunks, each saved as it arrives; chunks already on disk are skipped.
CHUNK_MIN_ROWS = 5000
CHUNK_ROWS = 2000
EVIDENCE_TIER = {"indication": "approved", "contraindication": "approved",
                 "off-label use": "off_label"}  # everything else: "other"


def query(sql: str, label: str) -> pd.DataFrame:
    """Run one query on a fresh connection, with retries; returns a DataFrame."""
    for attempt in range(1, QUERY_RETRIES + 1):
        try:
            with psycopg2.connect(**DB) as con, warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)  # pandas warns about raw DBAPI connections
                return pd.read_sql(sql, con)
        except psycopg2.Error as e:
            log.warning("  %s: attempt %d/%d failed: %s", label, attempt, QUERY_RETRIES, str(e).strip()[:200])
            if attempt == QUERY_RETRIES:
                raise
            time.sleep(15 * attempt)
    raise AssertionError("unreachable")


def primary_key(table: str) -> str | None:
    """Single-column primary key of a table, or None."""
    df = query(f"""select kcu.column_name from information_schema.table_constraints tc
                   join information_schema.key_column_usage kcu on tc.constraint_name = kcu.constraint_name
                   where tc.constraint_type = 'PRIMARY KEY' and tc.table_name = '{table}'""", f"{table} pk")
    return df.column_name.iloc[0] if len(df) == 1 else None


def download_chunked(table: str, cols: list[str], refresh: bool) -> pd.DataFrame:
    """Keyset pagination on the primary key (fallback: ordered limit/offset), CHUNK_ROWS per chunk."""
    parts = SNAP / f"{table}_parts"
    if refresh and parts.exists():
        for f in parts.glob("*.parquet"):
            f.unlink()
    parts.mkdir(parents=True, exist_ok=True)
    pk = primary_key(table)
    sel = ", ".join(cols)
    n = 0
    if pk:
        done = sorted(parts.glob("key_*.parquet"))
        last = max((pd.read_parquet(f)[pk].max() for f in done), default=None)
        if done and len(pd.read_parquet(done[-1])) < CHUNK_ROWS:
            log.info("  %s: all %d chunks already on disk", table, len(done))
        else:
            log.info("  %s: keyset chunks on %s, %d already on disk, resuming after %s", table, pk, len(done), last)
            while True:
                where = f"where {pk} > {int(last)} " if last is not None else ""
                df = query(f"select {sel} from {table} {where}order by {pk} limit {CHUNK_ROWS}", table)
                if df.empty:
                    break
                df.to_parquet(parts / f"key_{int(df[pk].min()):010d}.parquet", index=False)
                n += 1
                last = df[pk].max()
                log.info("  %s: chunk %d saved (%d rows, %s %s..%s)", table, len(done) + n, len(df), pk,
                         df[pk].min(), df[pk].max())
                if len(df) < CHUNK_ROWS:
                    break
        out = pd.concat([pd.read_parquet(f) for f in sorted(parts.glob("key_*.parquet"))], ignore_index=True)
        out = out.drop_duplicates(pk).sort_values(pk, ignore_index=True)
    else:
        order = ", ".join(cols)
        off = 0
        log.info("  %s: no single-column primary key; ordered limit/offset chunks", table)
        while True:
            f = parts / f"off_{off:010d}.parquet"
            df = pd.read_parquet(f) if f.exists() else query(
                f"select {sel} from {table} order by {order} limit {CHUNK_ROWS} offset {off}", table)
            if not f.exists() and not df.empty:
                df.to_parquet(f, index=False)
                log.info("  %s: chunk at offset %d saved (%d rows)", table, off, len(df))
            if len(df) < CHUNK_ROWS:
                break
            off += CHUNK_ROWS
        out = pd.concat([pd.read_parquet(f) for f in sorted(parts.glob("off_*.parquet"))], ignore_index=True)
    return out


def server_count(table: str) -> int:
    return int(query(f"select count(*) as n from {table}", f"{table} count").n.iloc[0])


def snapshot(refresh: bool) -> dict[str, pd.DataFrame]:
    SNAP.mkdir(parents=True, exist_ok=True)
    missing = [t for t in TABLES if refresh or not (SNAP / f"{t}.parquet").exists()]
    if missing:
        log.info("downloading %d DrugCentral tables: %s", len(missing), missing)
        for t in missing:  # each table is saved as soon as it is complete
            cols = TABLES[t]
            n = server_count(t)
            chunked = n > CHUNK_MIN_ROWS
            log.info("  %s: %d rows on server, %s", t, n, "chunked" if chunked else "single select")
            df = (download_chunked(t, cols, refresh) if chunked
                  else query(f"select {', '.join(cols)} from {t}", t))
            df.to_parquet(SNAP / f"{t}.parquet", index=False)
            log.info("  %-18s %7d rows", t, len(df))
    out = {t: pd.read_parquet(SNAP / f"{t}.parquet") for t in TABLES}
    verify_snapshot(out)
    return out


def verify_snapshot(out: dict[str, pd.DataFrame]) -> None:
    """Compare each saved table's row count (and distinct primary keys) with count(*) on the server."""
    rows, bad = [], []
    for t, df in out.items():
        n_server = server_count(t)
        pk = primary_key(t)
        n_pk = int(df[pk].nunique()) if pk and pk in df else None
        ok = len(df) == n_server and (n_pk is None or n_pk == n_server)
        rows.append({"table": t, "saved_rows": len(df), "server_rows": n_server, "primary_key": pk,
                     "saved_distinct_pk": n_pk, "match": ok})
        log.info("  verify %-18s saved %7d  server %7d  distinct %s %s  %s", t, len(df), n_server, pk,
                 n_pk, "OK" if ok else "MISMATCH")
        if not ok:
            bad.append(t)
    pd.DataFrame(rows).to_csv(LOGS / "drugcentral_snapshot_verify.csv", index=False)
    if bad:
        raise RuntimeError(f"snapshot row counts differ from the server: {bad}")
    log.info("snapshot verified: all %d tables match the server", len(rows))


def drug_ids(d: pd.DataFrame) -> pd.DataFrame:
    """Per drug: its PubChem CIDs (flat + stereo) and the UNIIs in those PubChem records."""
    rows = []
    for r in d.itertuples():
        cids = {str(r.pubchem_cid)} | (set(r.stereo_cids.split(",")) if isinstance(r.stereo_cids, str) else set())
        uniis = set()
        for c in cids:
            f = RAW / "pubchem_cache" / f"{c}.json"
            if f.exists():
                uniis |= {s[5:] for s in json.loads(f.read_text(encoding="utf-8"))["synonyms"] if s.startswith("UNII-")}
        rows.append(dict(stitch_id=r.stitch_id, cids=cids, uniis=uniis))
    return pd.DataFrame(rows).set_index("stitch_id")


def apply_manual(dmap: pd.DataFrame) -> pd.DataFrame:
    """Apply data/manual/drugcentral_decisions.csv after the automatic rules.

    Rows are keyed by (stitch_id, struct_id); the ingredient in the file must equal the current
    SIDER ingredient, so a decision cannot silently apply to a drug whose mapping has changed."""
    man = pd.read_csv(MANUAL, dtype={"stitch_id": str, "ingredient_rxcui": str, "struct_id": int})
    log.info("manual decisions: %d rows from %s (%s)", len(man), MANUAL, man.decision.value_counts().to_dict())
    bad = set(man.decision) - {"accept", "keep_dropped"}
    if bad:
        raise ValueError(f"unknown decisions in {MANUAL}: {bad}")
    dmap = dmap.assign(kept_by_rule=dmap.kept, decided_by="rule", manual_reason=None, manual_redundant=None)
    n_red = 0
    for r in man.itertuples(index=False):
        hit = dmap.index[(dmap.stitch_id == r.stitch_id) & (dmap.struct_id == r.struct_id)]
        if len(hit) != 1:
            raise ValueError(f"manual decision matches {len(hit)} candidate rows: {r.stitch_id} struct {r.struct_id}")
        i = hit[0]
        if dmap.at[i, "ingredient_rxcui"] != r.ingredient_rxcui:
            raise ValueError(f"manual decision for {r.stitch_id} names ingredient {r.ingredient_rxcui}, "
                             f"current mapping is {dmap.at[i, 'ingredient_rxcui']}")
        want = r.decision == "accept"
        redundant = bool(dmap.at[i, "kept"]) == want
        n_red += redundant
        marked = str(getattr(r, "redundant_with_rules", "")).strip().lower() == "true"
        if "redundant_with_rules" in man and marked != redundant:
            log.warning("  redundant_with_rules for %s struct %s is %s in the file, %s in this run",
                        r.stitch_id, r.struct_id, marked, redundant)
        if redundant:
            log.info("  manual %s: %s -> struct %s %s already %s by rule (no change)", r.decision, r.sider_name,
                     r.struct_id, r.struct_name, "kept" if want else "dropped")
        else:
            log.info("  manual %s: %s -> struct %s %s (%s)", r.decision, r.sider_name, r.struct_id, r.struct_name,
                     dmap.at[i, "struct_check"])
        dmap.loc[i, ["kept", "decided_by", "manual_reason", "manual_redundant"]] = [want, "manual", r.reason, redundant]
    log.info("manual decisions redundant with the automatic rules: %d of %d", n_red, len(man))
    return dmap


def main(refresh: bool) -> None:
    t = snapshot(refresh)
    ver = t["dbversion"].iloc[0]
    source = dict(source="DrugCentral", source_version=str(ver["version"]),
                  source_date=pd.Timestamp(ver["dtime"]).date().isoformat())
    log.info("DrugCentral version %s (%s)", source["source_version"], source["source_date"])

    d = pd.read_parquet(PROCESSED / "sider_drugs.parquet")
    d = d[d.in_drug_names & d.ingredient_rxcui.notna()]
    log.info("drug universe: %d mapped SIDER drugs, %d distinct ingredient RxCUIs", len(d), d.ingredient_rxcui.nunique())

    # ---- DrugCentral RXNORM ids -> ingredient(s) ----
    lookup = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    local = lookup.groupby("source_rxcui").ingredient_rxcui.agg(lambda s: set(s)).to_dict()
    ing_name = dict(zip(lookup.ingredient_rxcui, lookup.ingredient_name))
    idf = t["identifier"]
    rx_ids = sorted(set(idf.loc[idf.id_type == "RXNORM", "identifier"]))
    resolved, n_local, n_rxnav = {}, 0, 0
    for i, rx in enumerate(rx_ids, 1):
        if rx in local:
            resolved[rx], n_local = local[rx], n_local + 1
        else:
            ings = rxnav.ingredients_of(rx)
            resolved[rx], n_rxnav = {r for r, _ in ings}, n_rxnav + 1
            for r, nm in ings:
                ing_name.setdefault(r, nm)
        if i % 100 == 0 or i == len(rx_ids):
            log.info("resolved %d / %d DrugCentral RxCUIs (local %d, RxNav %d); RxNav %s",
                     i, len(rx_ids), n_local, n_rxnav, rxnav.stats)
    log.info("DrugCentral RxCUIs resolving to no ingredient: %d", sum(not v for v in resolved.values()))
    # identifier.parent_match = True: the RxCUI names a related parent / active-moiety concept
    # (ramipril -> ramiprilat), not the structure itself. Only direct ids drive the RxNorm route
    # and the structure check; parent ids are kept for the record.
    rxrows = idf[idf.id_type == "RXNORM"]
    is_parent = rxrows.parent_match.fillna(False).astype(bool)
    log.info("RXNORM identifier rows: %d direct, %d parent_match", int((~is_parent).sum()), int(is_parent.sum()))
    struct_ings: dict[int, set[str]] = {}
    for rx, sid in zip(rxrows.identifier[~is_parent], rxrows.struct_id[~is_parent]):
        struct_ings.setdefault(sid, set()).update(resolved.get(rx, set()))
    struct_parent: dict[int, set[str]] = {}
    for rx, sid in zip(rxrows.identifier[is_parent], rxrows.struct_id[is_parent]):
        struct_parent.setdefault(sid, set()).add(rx)
    by_ing: dict[str, set[int]] = {}
    for sid, ings in struct_ings.items():
        for ing in ings:
            by_ing.setdefault(ing, set()).add(sid)
    by_parent_ing: dict[str, set[int]] = {}  # inherited route: parent concept resolves to the drug's ingredient
    for sid, rxs in struct_parent.items():
        for ing in set().union(*[resolved.get(rx, set()) for rx in rxs]):
            by_parent_ing.setdefault(ing, set()).add(sid)
    by_unii = idf[idf.id_type == "UNII"].groupby("identifier").struct_id.agg(set).to_dict()
    by_cid = idf[idf.id_type == "PUBCHEM_CID"].groupby("identifier").struct_id.agg(set).to_dict()

    # ---- 4th route (struct_unii_rxnav): the structure's own UNII -> RxNav -> ingredient ----
    # Uses DrugCentral's direct UNII rows only (parent_match UNIIs name a related concept).
    urows = idf[(idf.id_type == "UNII") & ~idf.parent_match.fillna(False).astype(bool)]
    uniis = sorted(set(urows.identifier))
    unii_ings: dict[str, set[str]] = {}
    for i, u in enumerate(uniis, 1):
        ings: set[str] = set()
        for rx in rxnav.unii_rxcuis(u):
            if rx not in resolved:
                if rx in local:
                    resolved[rx] = local[rx]
                else:
                    got = rxnav.ingredients_of(rx)
                    resolved[rx] = {r for r, _ in got}
                    for r, nm in got:
                        ing_name.setdefault(r, nm)
            ings |= resolved[rx]
        unii_ings[u] = ings
        if i % 250 == 0 or i == len(uniis):
            log.info("resolved %d / %d structure UNIIs via RxNav; RxNav %s", i, len(uniis), rxnav.stats)
    struct_unii_ings: dict[int, set[str]] = {}
    for u, sid in zip(urows.identifier, urows.struct_id):
        struct_unii_ings.setdefault(sid, set()).update(unii_ings[u])
    by_struct_unii: dict[str, set[int]] = {}
    for sid, ings in struct_unii_ings.items():
        for ing in ings:
            by_struct_unii.setdefault(ing, set()).add(sid)
    both = [sid for sid in struct_ings if struct_ings[sid] and struct_unii_ings.get(sid)]
    disjoint = [sid for sid in both if not struct_ings[sid] & struct_unii_ings[sid]]
    log.info("structure UNIIs resolving to an ingredient: %d of %d; structures with an ingredient from both direct "
             "RxCUI and own UNII: %d, of which disjoint: %d", sum(bool(v) for v in unii_ings.values()), len(uniis),
             len(both), len(disjoint))

    # ---- drug -> structure map ----
    ids = drug_ids(d)
    names = t["structures"].set_index("id").name
    rows = []
    for i, r in enumerate(d.itertuples(), 1):
        x = ids.loc[r.stitch_id]
        hits = {"rxnorm": by_ing.get(r.ingredient_rxcui, set()),
                "unii": set().union(*[by_unii.get(u, set()) for u in x.uniis]) if x.uniis else set(),
                "pubchem": set().union(*[by_cid.get(c, set()) for c in x.cids]),
                "struct_unii": by_struct_unii.get(r.ingredient_rxcui, set())}
        via_parent = by_parent_ing.get(r.ingredient_rxcui, set())
        for sid in sorted(set().union(*hits.values(), via_parent)):
            s_ings = struct_ings.get(sid, set())
            parents = sorted(struct_parent.get(sid, set()))
            u_ings = struct_unii_ings.get(sid, set())
            via_unii = sid in hits["unii"]
            # A structure-side identity (direct RxCUI or own UNII) naming another ingredient drops the row.
            conflict = "+".join(n for n, ings in (("rxnorm", s_ings), ("struct_unii", u_ings))
                                if ings and r.ingredient_rxcui not in ings) or None
            if conflict:
                check, kept = "other_ingredient", False
            elif r.ingredient_rxcui in s_ings:
                check, kept = "same_ingredient", True
            elif r.ingredient_rxcui in u_ings:  # no direct RxCUI agrees, the structure's own UNII does
                check, kept = "same_ingredient_unii", True
            elif parents:  # only a parent-concept RxCUI: kept only with a UNII match
                check, kept = "parent_only", via_unii
            else:
                check, kept = "no_rxcui", True
            rows.append(dict(stitch_id=r.stitch_id, sider_name=r.sider_name, ingredient_rxcui=r.ingredient_rxcui,
                             ingredient_name=r.ingredient_name, struct_id=sid, struct_name=names.get(sid),
                             via_rxnorm=sid in hits["rxnorm"], via_unii=via_unii,
                             via_pubchem=sid in hits["pubchem"], via_struct_unii=sid in hits["struct_unii"],
                             n_routes=sum(sid in h for h in hits.values()),
                             struct_ingredients=",".join(sorted(s_ings)) or None,
                             struct_unii_ingredients=",".join(sorted(u_ings)) or None, conflict_source=conflict,
                             match_via_parent=not s_ings and bool(parents) and sid in via_parent,
                             parent_rxcui=",".join(parents) or None,
                             parent_name="; ".join(str(rxnav.concept_name(p)[0]) for p in parents) or None,
                             parent_ingredients=",".join(sorted(set().union(*[resolved.get(p, set()) for p in parents])))
                             or None,
                             struct_check=check, kept=kept))
        if i % 100 == 0 or i == len(d):
            log.info("mapped %d / %d drugs to DrugCentral structures", i, len(d))
    dmap = apply_manual(pd.DataFrame(rows)).assign(**source)
    kept = dmap[dmap.kept]
    per_drug = dmap.groupby("stitch_id").agg(n_kept=("kept", "sum"), n_all=("kept", "size"))
    n_matched = int((per_drug.n_kept > 0).sum())
    log.info("drugs with >=1 kept structure: %d / %d (%.1f%%); unmatched: %d", n_matched, len(d),
             100 * n_matched / len(d), len(d) - n_matched)
    log.info("drugs with >1 kept structure: %d; drugs with a dropped structure: %d",
             int((per_drug.n_kept > 1).sum()), int((per_drug.n_all > per_drug.n_kept).sum()))
    log.info("struct_check counts (all candidate rows): %s", dmap.struct_check.value_counts().to_dict())
    dk = kept.drop_duplicates("stitch_id")
    for col in ("via_rxnorm", "via_unii", "via_pubchem", "via_struct_unii"):
        log.info("drugs matched via %s: %d", col[4:], int(kept.groupby("stitch_id")[col].any().sum()))
    log.info("dropped rows by conflict source: %s", dmap.conflict_source.value_counts().to_dict())
    po = dmap[dmap.struct_check == "parent_only"]
    log.info("parent_only rows: %d (kept %d); of which match_via_parent (inherited): %d (kept %d)", len(po),
             int(po.kept.sum()), int(po.match_via_parent.sum()), int((po.match_via_parent & po.kept).sum()))
    for r in po.itertuples():
        log.info("  parent_only %s%s: %s (%s) -> struct %s %s; parent %s %s; UNII match %s",
                 "kept" if r.kept else "dropped", ", inherited" if r.match_via_parent else "", r.sider_name,
                 r.ingredient_name, r.struct_id, r.struct_name, r.parent_rxcui, r.parent_name, r.via_unii)
    for r in dmap[~dmap.kept & (dmap.struct_check != "parent_only")].itertuples():
        log.info("  dropped: %s (%s) -> struct %s %s; conflict %s; RxCUI -> %s, own UNII -> %s", r.sider_name,
                 r.ingredient_name, r.struct_id, r.struct_name, r.conflict_source, r.struct_ingredients,
                 r.struct_unii_ingredients)
    unmatched = d[~d.stitch_id.isin(kept.stitch_id)]
    log.info("unmatched drugs (%d): %s", len(unmatched),
             sorted(f"{a} -> {b}" for a, b in zip(unmatched.sider_name, unmatched.ingredient_name)))

    # Facts are keyed by (ingredient, struct); several SIDER ids can share an ingredient.
    ks = kept[["ingredient_rxcui", "ingredient_name", "struct_id", "struct_name"]].drop_duplicates()
    log.info("kept (ingredient, structure) pairs: %d over %d ingredients and %d structures",
             len(ks), ks.ingredient_rxcui.nunique(), ks.struct_id.nunique())

    # ---- targets ----
    act = t["act_table_full"].merge(ks, on="struct_id")
    act = act.assign(is_moa=act.moa.fillna(0).astype(int) == 1, is_human=act.organism == "Homo sapiens",
                     is_cyp=act.gene.fillna("").str.upper().str.startswith("CYP"),
                     is_enzyme=act.target_class.isin(["Enzyme", "Kinase"]), **source)
    log.info("targets: %d rows, %d ingredients, %d targets; is_moa %d, is_human %d, is_cyp %d, is_enzyme %d; "
             "action_type present %d", len(act), act.ingredient_rxcui.nunique(), act.target_id.nunique(),
             int(act.is_moa.sum()), int(act.is_human.sum()), int(act.is_cyp.sum()), int(act.is_enzyme.sum()),
             int(act.action_type.notna().sum()))
    log.info("targets by act_source: %s", act.act_source.value_counts().to_dict())

    # ---- indications / contraindications / off-label ----
    ind = t["omop_relationship"].merge(ks, on="struct_id")
    ind = ind.assign(evidence_tier=ind.relationship_name.map(EVIDENCE_TIER).fillna("other"), **source)
    log.info("indications table: %d rows, %d ingredients; by relationship: %s", len(ind),
             ind.ingredient_rxcui.nunique(), ind.relationship_name.value_counts().to_dict())

    # ---- pharmacologic classes ----
    # pharma_class.source (FDA / MeSH / CHEBI) is the class vocabulary; keep it apart from our provenance column
    pc = (t["pharma_class"].rename(columns={"source": "class_source"})
          .merge(ks, on="struct_id").assign(**source))
    log.info("pharma_class: %d rows, %d ingredients; by type/class_source: %s", len(pc),
             pc.ingredient_rxcui.nunique(), pc.groupby(["type", "class_source"]).size().to_dict())

    # ---- drug classes (DDI membership) and class-level DDIs ----
    dc = t["drug_class"].rename(columns={"id": "drug_class_id", "name": "class_name", "source": "class_source"})
    mem = (t["struct2drgclass"][["struct_id", "drug_class_id"]].merge(dc, on="drug_class_id").merge(ks, on="struct_id")
           .assign(**source))
    log.info("drug_class membership: %d rows, %d ingredients in %d classes", len(mem),
             mem.ingredient_rxcui.nunique(), mem.drug_class_id.nunique())
    ddi = t["ddi"].rename(columns={"id": "ddi_id"})
    known = set(dc.class_name)
    log.info("ddi: %d class pairs; class names not in drug_class: %d", len(ddi),
             len((set(ddi.drug_class1) | set(ddi.drug_class2)) - known))
    members = mem.groupby("class_name").ingredient_rxcui.agg(set)
    ddi = ddi.assign(n_members_1=ddi.drug_class1.map(members).map(lambda s: len(s) if isinstance(s, set) else 0),
                     n_members_2=ddi.drug_class2.map(members).map(lambda s: len(s) if isinstance(s, set) else 0))
    ddi_m = ddi[(ddi.n_members_1 > 0) | (ddi.n_members_2 > 0)].assign(**source)
    both = ddi_m[(ddi_m.n_members_1 > 0) & (ddi_m.n_members_2 > 0)]
    pairs = set()
    for a, b in zip(both.drug_class1, both.drug_class2):
        pairs |= {tuple(sorted((x, y))) for x in members[a] for y in members[b] if x != y}
    log.info("ddi rows touching a matched drug: %d (both sides matched: %d); implied distinct ingredient pairs: %d; "
             "by risk: %s", len(ddi_m), len(both), len(pairs), ddi_m.ddi_risk.value_counts().to_dict())

    # ---- write ----
    outs = {"drugcentral_drug_map": dmap, "drugcentral_targets": act, "drugcentral_indications": ind,
            "drugcentral_pharma_class": pc, "drugcentral_drug_class": mem, "drugcentral_ddi": ddi_m}
    for name, df in outs.items():
        df.to_parquet(PROCESSED / f"{name}.parquet", index=False)
        log.info("wrote %s (%d rows)", name, len(df))


if __name__ == "__main__":
    start_logging(log)
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="re-download the DrugCentral snapshot")
    main(ap.parse_args().refresh)
