"""Phase 3 cleanup: flag DrugCentral contraindications carried over from combination products.

DrugCentral attaches contraindications to ingredients without naming the product label they came from,
so a combination product's contraindications reach every one of its ingredients (e.g. pioglitazone's
macular oedema on metformin, and metformin's lactic acidosis on pioglitazone). The rule, its sections
and its matching options are in config/term_filter.yaml (combination_carryover). A contraindication C
of drug A is flagged only when, for some partner B:
  1. A and B are ingredients of one RxNorm multi-ingredient concept (MIN; PIN parts mapped to their IN);
  2. B has the same DrugCentral contraindication (same Condition node);
  3. a name of C appears in the safety sections of B's single-ingredient FDA label (strict match);
  4. no name of C appears anywhere in A's single-ingredient FDA label (generous match).
Without a single-ingredient label for A or B the pair is not flagged and is counted as untestable.

Flag, never delete: every DrugCentral CONTRAINDICATED_IN edge gets combination_carryover (bool),
combination_partners (partner names), combination_products (MIN rxcui, name and brand names) and
combination_detail; confidence is unchanged. Re-running resets these properties first.
Log: logs/kg_combination_filter.log; report: kg/combination_filter.json.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict

import pandas as pd
import yaml

from src.ingest.common import PROCESSED, RAW, REPO_ROOT, get_logger, start_logging
from src.kg.common import KG, driver, write

log = get_logger("kg_combination_filter")
CONFIG = REPO_ROOT / "config" / "term_filter.yaml"
RRF = RAW / "rxnorm" / "rrf"

CONTRA_Q = """
MATCH (d:Drug)-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->(c:Condition)
RETURN x.edge_id AS edge_id, d.rxcui AS rxcui, d.name AS drug, c.condition_id AS condition_id,
       c.name AS condition, c.meddra_pt AS meddra_pt, c.dc_concept_ids AS dc_ids
"""
RESET_Q = ("MATCH ()-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->() SET x.combination_carryover = false, "
           "x.combination_partners = [], x.combination_products = [], x.combination_detail = [], "
           "x.combination_filter_version = $v")
EDGE_Q = ("UNWIND $rows AS r MATCH ()-[x:CONTRAINDICATED_IN {edge_id: r.edge_id}]->() "
          "SET x.combination_carryover = true, x.combination_partners = r.partners, "
          "x.combination_products = r.products, x.combination_detail = r.detail")


def norm(t: str) -> str:
    return " " + re.sub(r"\s+", " ", re.sub(r"[^a-z0-9]+", " ", str(t).lower())).strip() + " "


def rxnorm_combinations(rmap: dict, drugs: set) -> tuple[dict, dict]:
    """partners[A][B] = set of MIN rxcuis; products[MIN] = 'rxcui name [brands]'."""
    cols = "RXCUI LAT TS LUI STT SUI ISPREF RXAUI SAUI SCUI SDUI SAB TTY CODE STR SRL SUPPRESS CVF".split()
    c = pd.read_csv(RRF / "RXNCONSO.RRF", sep="|", header=None, names=cols, dtype=str, usecols=range(18))
    c = c[c.SAB == "RXNORM"]
    tty = c.drop_duplicates("RXCUI").set_index("RXCUI").TTY
    name = c[c.TTY.isin(["MIN", "BN", "IN", "PIN"])].drop_duplicates("RXCUI").set_index("RXCUI").STR
    rcols = "RXCUI1 RXAUI1 STYPE1 REL RXCUI2 RXAUI2 STYPE2 RELA RUI SRUI SAB SL DIR RG SUPPRESS CVF".split()
    r = pd.read_csv(RRF / "RXNREL.RRF", sep="|", header=None, names=rcols, dtype=str, usecols=range(16))
    r = r[(r.SAB == "RXNORM") & (r.STYPE1 == "CUI")].copy()
    r["t1"], r["t2"] = r.RXCUI1.map(tty), r.RXCUI2.map(tty)

    def pairs(a: str, b: str, rela: set | None = None) -> pd.DataFrame:
        x = r[(r.t1 == a) & (r.t2 == b)][["RXCUI1", "RXCUI2", "RELA"]].rename(columns={"RXCUI1": a, "RXCUI2": b})
        y = r[(r.t1 == b) & (r.t2 == a)][["RXCUI2", "RXCUI1", "RELA"]].rename(columns={"RXCUI2": a, "RXCUI1": b})
        z = pd.concat([x, y])
        return (z[z.RELA.isin(rela)] if rela else z)[[a, b]].drop_duplicates()

    pin_in = pairs("PIN", "IN", {"form_of", "has_form"}).groupby("PIN").IN.first().to_dict()
    parts = pd.concat([pairs("MIN", "IN").rename(columns={"IN": "part"}),
                       pairs("MIN", "PIN").assign(part=lambda d: d.PIN.map(pin_in))[["MIN", "part"]]]).dropna()
    parts["rxcui"] = parts.part.map(lambda x: rmap.get(x, x))
    parts = parts[parts.rxcui.isin(drugs)].drop_duplicates(["MIN", "rxcui"])
    brands = (pairs("MIN", "SCD").merge(pairs("SCD", "SBD"), on="SCD").merge(pairs("SBD", "BN"), on="SBD")
              .assign(bn=lambda d: d.BN.map(name)).groupby("MIN").bn.agg(lambda s: sorted(set(s.dropna()))))
    products = {m: f"{m} {name.get(m, '?')}" + (f" [{', '.join(brands[m])}]" if m in brands and len(brands[m]) else "")
                for m in parts.MIN.unique()}
    partners: dict = defaultdict(lambda: defaultdict(set))
    for m, g in parts.groupby("MIN"):
        ids = list(g.rxcui)
        for a in ids:
            for b in ids:
                if a != b:
                    partners[a][b].add(m)
    log.info("RxNorm MIN concepts with >= 2 ingredients in the graph: %d; drugs with a combination partner: %d; "
             "partner pairs (directed): %d", sum(parts.groupby("MIN").size() >= 2), len(partners),
             sum(len(v) for v in partners.values()))
    return partners, products


def main() -> None:
    start_logging(log)
    cfg = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
    cc, v = cfg["combination_carryover"], cfg["version"]
    qual, suf = re.compile(cc["a_strip_qualifiers"]), re.compile(cc["strip_suffixes"])
    rmap = pd.read_parquet(KG / "rxcui_map.parquet").set_index("rxcui_as_given").rxcui.to_dict()
    drugs = set(pd.read_parquet(KG / "drug_nodes.parquet").rxcui)
    partners, products = rxnorm_combinations(rmap, drugs)

    lab = pd.read_parquet(PROCESSED / "fda_labels.parquet")
    lab = lab[~lab.is_combination.astype(bool)].assign(rxcui=lambda d: d.ingredient_rxcui.map(lambda x: rmap.get(x, x)))
    if lab.rxcui.duplicated().any():
        raise SystemExit("more than one single-ingredient label per drug")
    a_text = {r.rxcui: norm(" ".join(str(getattr(r, s) or "") for s in cc["a_sections"])) for r in lab.itertuples()}
    b_text = {r.rxcui: norm(" ".join(str(getattr(r, s) or "") for s in cc["b_sections"])) for r in lab.itertuples()}
    log.info("single-ingredient FDA labels: %d", len(lab))

    dic = pd.read_parquet(PROCESSED / "dict_conditions.parquet").explode("norm_ids")
    surf = dic.groupby("norm_ids").surface.agg(lambda s: set(s)).to_dict()

    with driver() as d, d.session() as s:
        co = pd.DataFrame(s.run(CONTRA_Q).data())
        has = set(zip(co.rxcui, co.condition_id))
        names = {}
        for r in co.drop_duplicates("condition_id").itertuples():
            raw = {r.condition, r.meddra_pt} | set().union(*[surf.get(f"dc_concept:{i}", set()) for i in (r.dc_ids or [])])
            strict = {norm(suf.sub("", str(x).strip())) for x in raw if x}
            strict = {x for x in strict if len(x.strip()) >= 4}
            generous = strict | {norm(qual.sub("", x.strip())) for x in strict}
            names[r.condition_id] = (strict, {x for x in generous if len(x.strip()) >= 4})

        dname = co.drop_duplicates("rxcui").set_index("rxcui").drug.to_dict()
        status, rows = defaultdict(int), []
        for r in co.itertuples():
            bs = [b for b in partners.get(r.rxcui, {}) if (b, r.condition_id) in has]
            if not bs:
                continue
            status["candidate (a partner has the same contraindication)"] += 1
            strict, generous = names[r.condition_id]
            if r.rxcui not in a_text:
                status["not flagged: no single-ingredient label for A (untestable)"] += 1
                continue
            if any(n in a_text[r.rxcui] for n in generous):
                status["not flagged: A's own label mentions it (plausibly shared)"] += 1
                continue
            ok = [b for b in bs if b in b_text and any(n in b_text[b] for n in strict)]
            if not ok:
                status["not flagged: no partner label carries it independently"
                       if any(b in b_text for b in bs) else "not flagged: no single-ingredient label for B (untestable)"] += 1
                continue
            status["flagged"] += 1
            mins = sorted({m for b in ok for m in partners[r.rxcui][b]})
            rows.append({"edge_id": r.edge_id, "drug": r.drug, "condition": r.condition,
                         "partners": sorted(dname.get(b, b) for b in ok),
                         "products": [products[m] for m in mins],
                         "detail": sorted(f"{dname.get(b, b)} ({b}) via MIN {m}" for b in ok for m in partners[r.rxcui][b])})
        fl = pd.DataFrame(rows, columns=["edge_id", "drug", "condition", "partners", "products", "detail"])
        s.run(RESET_Q, v=v).consume()
        write(s, EDGE_Q, fl[["edge_id", "partners", "products", "detail"]], log, "combination_carryover flags")
        tot = s.run("MATCH ()-[x:CONTRAINDICATED_IN {source: 'DrugCentral'}]->() RETURN count(x) AS n, "
                    "sum(CASE WHEN x.combination_carryover THEN 1 ELSE 0 END) AS f").single()

    log.info("DrugCentral CONTRAINDICATED_IN edges %d; combination_carryover flagged %d (%.1f%%), %d drugs",
             tot["n"], tot["f"], 100 * tot["f"] / tot["n"], fl.drug.nunique())
    for k, n in status.items():
        log.info("  %-62s %d", k, n)
    by_partner = fl.explode("partners").partners.value_counts()
    log.info("partners most often the origin: %s", by_partner.head(15).to_dict())
    log.info("drugs with most flagged edges: %s", fl.drug.value_counts().head(15).to_dict())

    met = co[co.drug == "metformin"].sort_values("condition")
    fm = fl[fl.drug == "metformin"].set_index("edge_id")
    log.info("metformin: %d DrugCentral contraindications before, %d flagged, %d after", len(met), len(fm),
             len(met) - len(fm))
    for r in met.itertuples():
        if r.edge_id in fm.index:
            log.info("  FLAGGED  %s  <- %s", r.condition, "; ".join(fm.loc[r.edge_id, "detail"]))
        else:
            log.info("  kept     %s", r.condition)
    rev = fl[fl.partners.map(lambda p: "metformin" in p)]
    log.info("reverse direction (partner = metformin): %d edges on %d drugs; by condition %s", len(rev),
             rev.drug.nunique(), rev.condition.value_counts().to_dict())
    (KG / "combination_filter.json").write_text(json.dumps(
        {"version": v, "edges": tot["n"], "flagged": tot["f"], "status": dict(status),
         "by_partner": by_partner.to_dict(), "metformin_before": met.condition.tolist(),
         "metformin_flagged": fm.condition.tolist(), "reverse_metformin": rev[["drug", "condition"]].to_dict("records"),
         "flagged_rows": fl.to_dict("records")}, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", KG / "combination_filter.json")


if __name__ == "__main__":
    main()
