"""Phase 2, step 2.2: extraction dictionaries built from the Phase 1 tables.

A dictionary maps surface forms (strings that can occur in label text) to identifiers. Step 2.3
matches these forms against label sentences; every match inherits the identifier and the source
of the entry it matched, so each mention can be traced to the vocabulary it came from.

Each entry has:
  key          matching key: norm_key(surface), i.e. Unicode NFKC, lower case, trademark signs
               removed, dashes and quotes unified, whitespace collapsed
  surface      one original spelling of the form
  entity_type  DRUG, DRUG_CLASS, TARGET, CONDITION or REACTION
  norm_ids     identifiers the form stands for (a combination brand names several ingredients)
  norm_name    preferred name of the first identifier
  sources      where the form came from (e.g. rxnorm:BN, fda_label:brand, dc_class:FDA:EPC)
  variant_rules how the form was derived: "" (as in the source) or plural / singular /
               us_spelling / cyp_spacing / alias
  match_case   any (case-insensitive), capitalised (the text must not be all lower case: brand
               names such as "Today" or "Here") or exact (gene symbols such as CYP3A4, ABCB1)
One row per (entity_type, key, norm_ids). A key with several rows in one dictionary is ambiguous
(n_ids_for_key > 1).

Sources (Phase 1 tables, no new downloads or API calls):
  DRUG        rxnorm_name_lookup (ingredient, salt, brand and synonym names -> ingredient RxCUIs);
              each FDA label's brand_name and generic_name -> that label's ingredient RxCUIs;
              and RxNorm concepts outside the Prescribable subset (IN, PIN, BN, MIN from RxNav
              allconcepts, mapped to ingredients with RxNav related?tty=IN; cached in
              data/raw/rxnav_cache/), so withdrawn and non-US drugs that labels still name
              (indinavir, Coumadin) are found. outside_prescribable = True marks entries whose
              every source is outside the subset, so Phase 3 can include or exclude them.
  DRUG_CLASS  DrugCentral pharmacologic classes: FDA EPC, MoA, CS and EXT, and MeSH PA; plus the
              DrugCentral DDI classes that are groups (is_group = 1, e.g. "Strong CYP3A4
              Inhibitors"). Left out: ChEBI roles (generic words such as "inhibitor",
              "metabolite"), FDA PE (physiologic effects, not classes), FDA Chemical/Ingredient
              (ingredients) and DDI "classes" that are single drugs (is_group = 0).
  TARGET      DrugCentral target names (all organisms) and human gene symbols of 3+ characters.
  CONDITION   DrugCentral indication/contraindication concepts and their SNOMED names, except
              procedures (T058, T060, T061) and substances (T121, T129, T130); plus SIDER
              indication terms (MedDRA, in memory only).
  REACTION    FAERS and SIDER preferred terms, with US spellings of British terms (in memory
              only).
Variants: plural/singular of the last word for class names; "CYP 3A4" spacing for CYP genes;
and the short alias lists below (each alias must name a class or target that exists in the
source tables; the script stops if one does not).

CLAUDE.md forbids writing out a standalone MedDRA term list, so the REACTION dictionary and the
SIDER-indication part of CONDITION are rebuilt in memory by reaction_dict() and
condition_pt_dict() whenever they are needed; only their counts are logged.

Outputs (data/processed/): dict_drugs, dict_classes, dict_targets, dict_conditions (DrugCentral
part), dict_summary (counts per dictionary and source), dict_overlaps (keys shared between
dictionaries, counts only). Log: logs/dictionaries.log.
"""
from __future__ import annotations

import itertools
import re
import unicodedata

import pandas as pd

from src.ingest import rxnav
from src.ingest.common import PROCESSED, RAW, get_logger, start_logging

log = get_logger("dictionaries")

_TM = re.compile(r"[®™©]")
_DASH = re.compile(r"[‐‑‒–—―−]")
_QUOTE = re.compile(r"[‘’′`^]")  # FAERS writes "^" for an apostrophe ("PANCOAST^S TUMOUR")
_WS = re.compile(r"\s+")


def norm_key(s: str) -> str:
    """Matching key shared by the dictionaries and mention detection (step 2.3)."""
    s = unicodedata.normalize("NFKC", str(s))
    s = _QUOTE.sub("'", _DASH.sub("-", _TM.sub("", s)))
    return _WS.sub(" ", s).strip().lower()


# ---- curated aliases (version-controlled; each must resolve to an existing source name) ----
CLASS_ALIASES = {  # alias -> class name as written in DrugCentral
    "NSAIDs": "Nonsteroidal Anti-inflammatory Drug", "NSAID": "Nonsteroidal Anti-inflammatory Drug",
    "SSRIs": "Selective Serotonin Reuptake Inhibitors", "SSRI": "Selective Serotonin Reuptake Inhibitors",
    "SNRIs": "Serotonin and Norepinephrine Reuptake Inhibitor",
    "SNRI": "Serotonin and Norepinephrine Reuptake Inhibitor",
    "MAOIs": "Monoamine Oxidase Inhibitors", "MAOI": "Monoamine Oxidase Inhibitors",
    "MAO inhibitors": "Monoamine Oxidase Inhibitors",
    "ACE inhibitors": "Angiotensin Converting Enzyme Inhibitor",
    "ARBs": "Angiotensin 2 Receptor Blocker",
    "beta blockers": "Adrenergic beta-Antagonists", "beta-blockers": "Adrenergic beta-Antagonists",
    "PPIs": "Proton Pump Inhibitor", "TCAs": "Tricyclic Antidepressants",
    "statins": "HMG-CoA Reductase Inhibitor",
}
TARGET_ALIASES = {  # alias -> human gene symbol
    "P-gp": "ABCB1", "P-glycoprotein": "ABCB1", "Pgp": "ABCB1", "BCRP": "ABCG2",
    "OATP1B1": "SLCO1B1", "OATP1B3": "SLCO1B3", "OCT1": "SLC22A1", "OCT2": "SLC22A2",
    "OAT1": "SLC22A6", "OAT3": "SLC22A8", "MATE1": "SLC47A1", "MATE2-K": "SLC47A2",
    "BSEP": "ABCB11", "CYP3A": "CYP3A4|CYP3A5|CYP3A7|CYP3A43",
}
# British -> US spelling rules for MedDRA terms (FAERS and SIDER use British spelling)
US_SPELLING = [
    (r"oea\b", "ea"), (r"\boedem", "edem"), (r"oesoph", "esoph"), (r"oestr", "estr"),
    (r"foet", "fet"), (r"haem", "hem"), (r"aemia", "emia"), (r"anaes", "anes"), (r"paed", "ped"),
    (r"ischaem", "ischem"), (r"leukaem", "leukem"), (r"gynaec", "gynec"), (r"caem", "cem"),
    (r"tumour", "tumor"), (r"colour", "color"), (r"behaviour", "behavior"), (r"isation", "ization"),
    (r"ysed\b", "yzed"), (r"orrhoea", "orrhea"), (r"aesthe", "esthe"), (r"faec", "fec"),
]
_US = [(re.compile(a), b) for a, b in US_SPELLING]
COND_EXCLUDED_TYPES = {"T058", "T060", "T061", "T121", "T129", "T130"}
FDA_CLASS_TYPES = {"EPC", "MoA", "CS", "EXT"}


def _rows(entity_type, surface, norm_ids, norm_name, source, variant="", match_case="any"):
    return pd.DataFrame({"entity_type": entity_type, "surface": surface, "norm_ids": norm_ids,
                         "norm_name": norm_name, "source": source, "variant_rule": variant,
                         "match_case": match_case})


def collapse(df: pd.DataFrame) -> pd.DataFrame:
    """One row per (entity_type, key, norm_ids); sources and variant rules joined; the least
    restrictive match_case kept (an 'any' source beats a 'capitalised' one)."""
    df = df[df.surface.notna()].copy()
    df["key"] = df.surface.map(norm_key)
    df = df[df.key.str.len() >= 2]
    df["norm_ids"] = df.norm_ids.map(lambda v: tuple(sorted(set(v))))
    rank = {"any": 0, "capitalised": 1, "exact": 2}
    df["_r"] = df.match_case.map(rank)
    df = df.sort_values(["entity_type", "key", "norm_ids", "_r", "variant_rule", "source"])
    g = df.groupby(["entity_type", "key", "norm_ids"], sort=False)
    out = g.agg(surface=("surface", "first"), norm_name=("norm_name", "first"),
                sources=("source", lambda s: sorted(set(s))),
                variant_rules=("variant_rule", lambda s: sorted(set(s))),
                _r=("_r", "min")).reset_index()
    # an entry is a variant only if no source gives the form as written
    out["variant_rules"] = out.variant_rules.map(lambda v: [] if "" in v else v)
    out["match_case"] = out._r.map({v: k for k, v in rank.items()})
    out["n_ids_for_key"] = out.groupby(["entity_type", "key"]).key.transform("size")
    out["norm_ids"] = out.norm_ids.map(list)
    return out.drop(columns="_r")


# ---------------------------------------------------------------- dictionaries
def drug_dict() -> pd.DataFrame:
    rx = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    names = pd.read_parquet(PROCESSED / "rxnorm_ingredients.parquet").set_index("rxcui").name
    rx["ids"] = "rxcui:" + rx.ingredient_rxcui.astype(str)
    g = (rx.groupby(["name_raw", "source_rxcui", "source_tty"])
         .agg(ids=("ids", list), name=("ingredient_name", "first")).reset_index())
    a = _rows("DRUG", g.name_raw, g.ids, g.name, "rxnorm:" + g.source_tty,
              match_case=g.source_tty.map(lambda t: "capitalised" if t == "BN" else "any"))
    lab = pd.read_parquet(PROCESSED / "fda_labels.parquet",
                          columns=["spl_id", "ingredient_rxcui", "brand_name", "generic_name"])
    ids = lab.groupby("spl_id").ingredient_rxcui.agg(lambda s: ["rxcui:" + str(x) for x in s])
    first = lab.drop_duplicates("spl_id").set_index("spl_id")
    first = first.assign(ids=ids, name=first.ingredient_rxcui.map(names))
    b = _rows("DRUG", first.brand_name, first.ids, first.name, "fda_label:brand",
              match_case="capitalised")
    c = _rows("DRUG", first.generic_name, first.ids, first.name, "fda_label:generic")
    d = collapse(pd.concat([a, b, c, rxnav_drugs()], ignore_index=True))
    d["outside_prescribable"] = d.sources.map(lambda v: all(x.startswith("rxnav:") for x in v))
    return d


def rxnav_drugs() -> pd.DataFrame:
    """RxNorm IN, PIN, BN and MIN concepts that are not in the Prescribable files, from RxNav."""
    con = pd.read_csv(RAW / "rxnorm" / "rrf" / "RXNCONSO.RRF", sep="|", header=None, dtype=str,
                      usecols=[0, 11])
    pres = set(con[con[11] == "RXNORM"][0])
    allc = pd.DataFrame(rxnav._get("allconcepts.json", {"tty": "IN PIN BN MIN"})["minConceptGroup"]
                        ["minConcept"])
    out = allc[~allc.rxcui.isin(pres)].sort_values(["tty", "rxcui"])
    log.info("RxNav concepts IN/PIN/BN/MIN: %d; outside the Prescribable files: %d (%s)", len(allc), len(out),
             out.tty.value_counts().to_dict())
    rows, todo, unmapped = [], out[out.tty != "IN"], 0
    for r in out[out.tty == "IN"].itertuples():
        rows.append((r.name, ["rxcui:" + r.rxcui], r.name, "rxnav:IN", "any"))
    for i, r in enumerate(todo.itertuples(), 1):
        ings = rxnav.related(r.rxcui, "IN")
        if ings:
            rows.append((r.name, ["rxcui:" + x for x, _ in ings], ings[0][1], "rxnav:" + r.tty,
                         "capitalised" if r.tty == "BN" else "any"))
        else:
            unmapped += 1
        if i % 100 == 0 or i == len(todo):
            log.info("RxNav PIN/BN/MIN -> IN: %d / %d mapped; RxNav %s", i, len(todo), rxnav.stats)
    log.info("non-prescribable names kept: %d; PIN/BN/MIN with no ingredient: %d", len(rows), unmapped)
    df = pd.DataFrame(rows, columns=["surface", "norm_ids", "norm_name", "source", "match_case"])
    return _rows("DRUG", df.surface, df.norm_ids, df.norm_name, df.source, match_case=df.match_case)


def _number_variants(name: str) -> list[tuple[str, str]]:
    """Plural/singular of the last word, for class names ("Tricyclic Antidepressant(s)")."""
    words = name.split(" ")
    last = words[-1]
    if not last[-1:].isalpha() or len(last) < 4:
        return []
    if last.endswith("ies"):
        return [(" ".join(words[:-1] + [last[:-3] + "y"]), "singular")]
    if last.endswith("s") and not last.endswith("ss"):
        return [(" ".join(words[:-1] + [last[:-1]]), "singular")]
    if last.endswith("y") and last[-2:-1] not in "aeiou":
        return [(" ".join(words[:-1] + [last[:-1] + "ies"]), "plural")]
    return [(" ".join(words[:-1] + [last + "s"]), "plural")]


def class_dict() -> pd.DataFrame:
    pc = pd.read_parquet(PROCESSED / "drugcentral_pharma_class.parquet")
    keep = ((pc.class_source == "FDA") & pc.type.isin(FDA_CLASS_TYPES)) | (pc.class_source == "MeSH")
    log.info("pharmacologic class rows kept %d of %d; dropped by source/type: %s", keep.sum(),
             len(pc), pc[~keep].groupby(["class_source", "type"]).name.nunique().to_dict())
    pc = pc[keep].drop_duplicates(["class_source", "type", "name", "class_code"])
    pc["id"] = "dc_class:" + pc.class_source + ":" + pc.class_code.fillna(pc.name).astype(str)
    pc["src"] = "dc_class:" + pc.class_source + ":" + pc.type
    dc = pd.read_parquet(PROCESSED / "drugcentral_drug_class.parquet")
    log.info("DDI classes kept (is_group = 1): %d of %d", dc[dc.is_group == 1].drug_class_id.nunique(),
             dc.drug_class_id.nunique())
    dc = dc[dc.is_group == 1].drop_duplicates("drug_class_id")
    base = pd.concat([
        pd.DataFrame({"name": pc.name, "id": pc.id, "src": pc.src}),
        pd.DataFrame({"name": dc.class_name, "id": "dc_ddiclass:" + dc.drug_class_id.astype(str),
                      "src": "dc_ddiclass:" + dc.class_source})], ignore_index=True)
    parts = [_rows("DRUG_CLASS", base.name, base.id.map(lambda i: [i]), base.name, base.src)]
    var = [(v, rule, r.id, r.name, r.src) for r in base.itertuples()
           for v, rule in _number_variants(r.name)]
    v = pd.DataFrame(var, columns=["surface", "rule", "id", "name", "src"])
    parts.append(_rows("DRUG_CLASS", v.surface, v.id.map(lambda i: [i]), v.name, v.src, v.rule))
    by_name = base.groupby(base.name.map(norm_key)).agg(ids=("id", list), name=("name", "first"))
    al = []
    for alias, target in CLASS_ALIASES.items():
        k = norm_key(target)
        if k not in by_name.index:
            raise SystemExit(f"class alias {alias!r}: no class named {target!r}")
        al.append((alias, by_name.ids[k], by_name.name[k]))
    al = pd.DataFrame(al, columns=["surface", "ids", "name"])
    parts.append(_rows("DRUG_CLASS", al.surface, al.ids, al.name, "curated_alias", "alias"))
    return collapse(pd.concat(parts, ignore_index=True))


def target_dict() -> pd.DataFrame:
    t = pd.read_parquet(PROCESSED / "drugcentral_targets.parquet")
    t = t.drop_duplicates(["target_id", "target_name", "gene", "organism"])
    t["id"] = "dc_target:" + t.target_id.astype(str)
    parts = [_rows("TARGET", t.target_name, t.id.map(lambda i: [i]), t.target_name,
                   "dc_target:name")]
    h = t[(t.organism == "Homo sapiens") & t.gene.notna()]
    g = h.assign(sym=h.gene.str.split("|")).explode("sym")
    g = g[g.sym.str.len() >= 3]
    parts.append(_rows("TARGET", g.sym, g.id.map(lambda i: [i]), g.target_name, "dc_target:gene",
                       match_case="exact"))
    cyp = g[g.sym.str.fullmatch(r"CYP\d+[A-Z]\d+")]
    parts.append(_rows("TARGET", cyp.sym.str.replace(r"^CYP", "CYP ", regex=True),
                       cyp.id.map(lambda i: [i]), cyp.target_name, "dc_target:gene", "cyp_spacing",
                       match_case="exact"))
    al = []
    for alias, genes in TARGET_ALIASES.items():
        hit = h[h.gene == genes]
        if hit.empty:
            raise SystemExit(f"target alias {alias!r}: no human target with gene {genes!r}")
        al.append((alias, sorted(set(hit.id)), hit.target_name.iloc[0]))
    al = pd.DataFrame(al, columns=["surface", "ids", "name"])
    parts.append(_rows("TARGET", al.surface, al.ids, al.name, "curated_alias", "alias",
                       match_case="exact"))
    return collapse(pd.concat(parts, ignore_index=True))


def condition_dict() -> pd.DataFrame:
    i = pd.read_parquet(PROCESSED / "drugcentral_indications.parquet")
    drop = i.cui_semantic_type.isin(COND_EXCLUDED_TYPES)
    log.info("DrugCentral concepts kept %d of %d (procedures and substances dropped: %d)",
             i[~drop].concept_id.nunique(), i.concept_id.nunique(), i[drop].concept_id.nunique())
    i = i[~drop].drop_duplicates(["concept_id", "concept_name", "snomed_full_name"])
    ids = ("dc_concept:" + i.concept_id.astype(str)).map(lambda x: [x])
    a = _rows("CONDITION", i.concept_name, ids, i.concept_name, "dc_concept:name")
    s = i[i.snomed_full_name.notna()]
    b = _rows("CONDITION", s.snomed_full_name, ("dc_concept:" + s.concept_id.astype(str))
              .map(lambda x: [x]), s.concept_name, "dc_concept:snomed")
    return collapse(pd.concat([a, b], ignore_index=True))


def _pt_rows(entity_type: str, terms: pd.Series, source: str) -> pd.DataFrame:
    """Preferred terms plus US spellings; terms are shown in one case form (SIDER's if any)."""
    terms = terms.dropna()
    rows = [_rows(entity_type, terms, terms.map(lambda t: ["pt:" + norm_key(t)]), terms, source)]
    us = []
    for t in terms.drop_duplicates():
        v = t.lower()
        for rx, rep in _US:
            v = rx.sub(rep, v)
        if v != t.lower():
            us.append((v, t))
    us = pd.DataFrame(us, columns=["surface", "term"])
    rows.append(_rows(entity_type, us.surface, us.term.map(lambda t: ["pt:" + norm_key(t)]), us.term,
                      source, "us_spelling"))
    return pd.concat(rows, ignore_index=True)


def reaction_dict() -> pd.DataFrame:
    """In memory only (CLAUDE.md: no standalone MedDRA term list on disk)."""
    faers = pd.read_parquet(PROCESSED / "faers_reaction_totals.parquet").pt_name
    sider = pd.read_parquet(PROCESSED / "sider_side_effects.parquet").pt_name
    return collapse(pd.concat([_pt_rows("REACTION", faers, "faers_pt"),
                               _pt_rows("REACTION", sider, "sider_pt")], ignore_index=True))


def condition_pt_dict() -> pd.DataFrame:
    """SIDER indication terms as conditions. In memory only."""
    si = pd.read_parquet(PROCESSED / "sider_indications.parquet").pt_name
    return collapse(_pt_rows("CONDITION", si, "sider_indication_pt"))


# ---------------------------------------------------------------- precedence
def apply_precedence(dicts: dict[str, pd.DataFrame], log_it: bool = False) -> dict[str, pd.DataFrame]:
    """Identical keys: DRUG > DRUG_CLASS > CONDITION and REACTION. FDA chemical-structure classes
    include single substances ("Heparin", "Iron"), a singular variant can turn a class into a drug
    name ("Amphetamines" -> "amphetamine"), and some DrugCentral contraindication concepts are
    drugs ("Fluvoxamine"); in label text these strings name the drug. TARGET keys are not
    changed (e.g. "thrombin" stays both a drug and a target; context decides in step 2.4).

    RxNorm names outside the Prescribable subset only fill gaps: such an entry is dropped first
    when its key is held by any other dictionary, so "estrogens" stays a class and "hepatitis b
    virus" a reaction, as they were before these names were added."""
    out = dict(dicts)
    if "drugs" in out and "outside_prescribable" in out["drugs"]:
        d = out["drugs"]
        others = set().union(*(set(v.key) for k, v in out.items() if k != "drugs"))
        hit = d.outside_prescribable & d.key.isin(others)
        if log_it:
            log.info("precedence: %d drug entries outside the Prescribable subset (%d keys) yield to another "
                     "dictionary, e.g. %s", hit.sum(), d[hit].key.nunique(), sorted(set(d[hit].key))[:8])
        out["drugs"] = d[~hit].reset_index(drop=True)
    higher: set[str] = set()  # keys of DRUG, then DRUG_CLASS
    for name in ["drugs", "classes", "conditions", "condition_pts", "reactions"]:
        if name not in out:
            continue
        d = out[name]
        hit = d.key.isin(higher)
        if log_it and hit.any():
            log.info("precedence: %s loses %d entries (%d keys) to a higher dictionary, e.g. %s",
                     name, hit.sum(), d[hit].key.nunique(), sorted(set(d[hit].key))[:8])
        d = d[~hit].reset_index(drop=True)
        out[name] = d.assign(n_ids_for_key=d.groupby("key").key.transform("size"))
        if name in ("drugs", "classes"):
            higher |= set(d.key)
    return out


def load_all() -> dict[str, pd.DataFrame]:
    """All six dictionaries for mention detection: the four written tables plus the in-memory
    REACTION and SIDER-indication CONDITION dictionaries, with the precedence rule applied."""
    d = {n: pd.read_parquet(PROCESSED / f"dict_{n}.parquet")
         for n in ["drugs", "classes", "targets", "conditions"]}
    d["reactions"], d["condition_pts"] = reaction_dict(), condition_pt_dict()
    return apply_precedence(d)


# ---------------------------------------------------------------- report
def summarise(name: str, d: pd.DataFrame) -> list[dict]:
    rows = []
    src = d.explode("sources")
    for s, part in [("ALL", d)] + sorted(src.groupby("sources")):
        rows.append({"dictionary": name, "source": s, "entries": len(part),
                     "keys": part.key.nunique(),
                     "identifiers": part.norm_ids.map(tuple).explode().nunique()})
    only = d[d.sources.map(len) == 1].explode("sources").sources.value_counts().to_dict()
    multi = int((d.sources.map(len) > 1).sum())
    amb = d[d.n_ids_for_key > 1].key.nunique()
    var = d[d.variant_rules.map(bool)].explode("variant_rules").variant_rules.value_counts().to_dict()
    log.info("%s: %d entries, %d keys, %d identifiers; ambiguous keys (several identifiers) %d; "
             "entries from one source only %s, from several sources %d; variants %s; match_case %s",
             name, len(d), d.key.nunique(), rows[0]["identifiers"], amb, only, multi, var,
             d.match_case.value_counts().to_dict())
    return rows


def main() -> None:
    start_logging(log)
    dicts = {"drugs": drug_dict(), "classes": class_dict(), "targets": target_dict(),
             "conditions": condition_dict()}
    built = apply_precedence({**dicts, "reactions": reaction_dict(),
                              "condition_pts": condition_pt_dict()}, log_it=True)
    dicts = {n: built[n] for n in dicts}
    mem = {n: built[n] for n in ["reactions", "condition_pts"]}

    summary = []
    for name, d in {**dicts, **mem}.items():
        summary += summarise(name, d)
    for name, d in dicts.items():
        d.to_parquet(PROCESSED / f"dict_{name}.parquet", index=False)
    pd.DataFrame(summary).to_parquet(PROCESSED / "dict_summary.parquet", index=False)

    # source overlap inside the reaction dictionary (identifiers, not spellings)
    r = mem["reactions"]
    orig = r[~r.variant_rules.map(bool)]
    f = set(orig[orig.sources.map(lambda s: "faers_pt" in s)].norm_ids.str[0])
    s = set(orig[orig.sources.map(lambda s: "sider_pt" in s)].norm_ids.str[0])
    log.info("reaction terms: FAERS %d, SIDER %d, both %d, FAERS only %d, SIDER only %d",
             len(f), len(s), len(f & s), len(f - s), len(s - f))
    cp = set(mem["condition_pts"].norm_ids.str[0])
    log.info("SIDER indication terms %d, of which also reaction terms %d", len(cp), len(cp & (f | s)))
    dr = dicts["drugs"]
    op = dr[dr.outside_prescribable]
    log.info("drug entries outside the Prescribable subset: %d of %d (%d keys, %d ingredients); by source %s",
             len(op), len(dr), op.key.nunique(), op.norm_ids.explode().nunique(),
             op.explode("sources").sources.value_counts().to_dict())
    rxk = set(dr[dr.sources.map(lambda v: any(x.startswith("rxnorm:") for x in v))].key)
    lk = set(dr[dr.sources.map(lambda v: any(x.startswith("fda_label") for x in v))].key)
    log.info("drug keys: RxNorm %d, FDA label names %d, both %d, label-only %d",
             len(rxk), len(lk), len(rxk & lk), len(lk - rxk))

    # keys shared between dictionaries
    allk = {**dicts, "reactions": r, "condition_pts": mem["condition_pts"]}
    keys = {n: set(d.key) for n, d in allk.items()}
    ov = []
    for a, b in itertools.combinations(keys, 2):
        both = keys[a] & keys[b]
        ov.append({"dict_a": a, "dict_b": b, "shared_keys": len(both)})
        if both:
            ex = sorted(both, key=lambda k: (len(k), k))[:3] + sorted(both)[:3]
            log.info("shared keys %s / %s: %d (e.g. %s)", a, b, len(both), sorted(set(ex)))
    pd.DataFrame(ov).to_parquet(PROCESSED / "dict_overlaps.parquet", index=False)
    log.info("wrote dict_drugs, dict_classes, dict_targets, dict_conditions, dict_summary, "
             "dict_overlaps; reactions and SIDER-indication conditions kept in memory only")


if __name__ == "__main__":
    main()
