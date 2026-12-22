"""Phase 1, step 2: SIDER 4.1 drugs, side effects, frequencies and indications.

SIDER's drug_names.tsv keeps only the FIRST TOKEN of each drug name (no name
contains a space: "sodium" stands for cromolyn sodium and ten other drugs,
"methylene" for methylene blue and for medronic acid). Names are therefore not
the mapping key. The flat STITCH ID encodes a PubChem CID (CID1xxxxxxxx -> CID
xxxxxxxx, stereochemistry removed); the stereo STITCH IDs in column 2 of
meddra_all_se.tsv (CID0xxxxxxxx) are the stereo-specific PubChem CIDs.

Per PubChem record (flat CID, or one stereo CID), two independent routes:
  UNII route     UNII codes in the synonyms -> RxNav (all of RxNorm) -> IN
  synonym route  Title + all synonyms exact-matched against the RxNorm lookup
                 (single-ingredient names only). If nothing matches, RxNav exact
                 search (search=0) on the Title and the first RXNAV_SYNONYMS
                 name-like synonyms. A name with no exact hit is retried once with
                 trailing salt/ion/hydrate words stripped (common.SALT_SUFFIXES).
  Synonym decision:
    unanimous  all hits on one IN. An RxNav-only result needs the Title among its
               hits or >= 2 hits; otherwise it is a rejected single hit.
    majority   hits on several INs: the Title's IN is chosen if it has >= 2 hits
               and >= 2/3 of all synonym hits; otherwise synonyms_disagree.
  Record decision: UNIIs on >1 IN -> uniis_disagree; UNII IN != synonym choice ->
    unii_vs_synonym; otherwise the UNII and/or synonym IN is accepted. A result
    whose synonym support is only stripped names carries "_stripped".

Per drug:
  1. The flat CID and every stereo CID (!= flat) are decided separately.
  2. Stereo CIDs accepting different INs -> review (stereo_cids_disagree).
  3. Flat accepted: kept, unless the stereo CIDs agree on a different IN, which
     then wins ("_stereo_override"; flat result kept in flat_* columns).
     Flat disagreement: stays in review. Flat found nothing: stereo result is
     used ("_stereo"); if none, review candidates (approximateTerm / fuzzy) are
     generated, or, for an incomplete flat record, the truncated SIDER name plus
     the partial PubChem data (review_sider_name_only).
     The override is applied only if the SIDER name (lookup, else RxNav exact
     search) corroborates the stereo ingredient; otherwise the flat result is
     kept and stereo_override="reverted" is recorded.
  4. FORCE_REVIEW stitch ids go to review regardless.
  5. SIDER-name conflict check (last): if the truncated SIDER name exact-matches
     a single ingredient that differs from the accepted one, the drug goes to
     review (sider_name_conflict). The proposed ingredient is kept in proposed_*.
  6. Final route for drugs still unmapped: the truncated SIDER name itself, if it
     is not shared by >1 STITCH id, is not an element name (common.ELEMENTS) and
     exact-matches exactly one ingredient (lookup, else RxNav exact search).
     sider_name_exact: accepted only if no UNII/synonym result points elsewhere.
     sider_name_tiebreak: for disagreement drugs, accepted only if the SIDER
     name's ingredient is one of the disputed candidates.
  7. Manual decisions in data/manual/sider_decisions.csv are applied last
     (map_method="manual", or "excluded" for decision=exclude).
Review candidates are written to sider_fuzzy_review (sorted by the drug's
side-effect row count) and never accepted.
Ingredients outside the Prescribable lookup are kept with in_prescribable=False.

Drug universe: the 1,430 STITCH IDs in drug_names.tsv (in_drug_names=True).
STITCH IDs only in the indications file are mapped too, flagged in_drug_names=False.

Outputs (data/processed/): sider_drugs, sider_fuzzy_review, sider_side_effects,
                           sider_frequencies, sider_indications (.parquet)

Usage (from repo root):
    .venv\\Scripts\\python.exe -m src.ingest.sider
"""

from __future__ import annotations

import re

import pandas as pd
from rapidfuzz import fuzz, process

from src.ingest import pubchem, rxnav
from src.ingest.common import ELEMENTS, PROCESSED, RAW, get_logger, start_logging, norm_name, strip_salt

SIDER = RAW / "sider"
RXNAV_SYNONYMS = 10    # name-like synonyms sent to RxNav when the local lookup finds nothing
MAJORITY_MIN_HITS = 2  # majority rule: the Title's IN needs >= this many hits ...
MAJORITY_SHARE = 2 / 3  # ... and >= this share of all synonym hits
FUZZY_CUTOFF = 80      # rapidfuzz token_sort_ratio; lower candidates are not listed
FUZZY_TOP_K = 3
PARTIAL_SYNONYMS = 10  # name-like synonyms of an incomplete flat record listed for review
FORCE_REVIEW = {       # sent to review regardless of the mapping outcome
    "CID100000815": "kanamycin: UNII and synonym routes resolve to different RxNorm ingredients",
    "CID100003256": "monomycin: CID is erythromycin ethylsuccinate but SIDER name suggests paromomycin",
}
MANUAL = PROCESSED.parent / "manual" / "sider_decisions.csv"  # tracked in git; applied last
log = get_logger("sider")
rxnav.log = log
pubchem.log = log

# Synonyms that are registry codes rather than names (CAS, UNII, ChEMBL, ZINC, NSC, ...)
_CODE = re.compile(r"^(\d+-\d+-\d|UNII-|CHEMBL|ZINC|SCHEMBL|DTXSID|DTXCID|NSC|AKOS|MFCD|"
                   r"BRD-|HY-|CHEBI:|SR-|BDBM|KBio|Spectrum|Prestwick|Tox21|CAS-|EINECS|"
                   r"HMS\d|NCGC|BSPBio|SPBio|MLS\d|SMR\d|CCG-|BIDD|AB\d|s\d{3,})", re.I)

REVIEW_COLS = ["stitch_id", "sider_name", "pubchem_title", "review_reason", "candidate_source",
               "candidate_name", "candidate_ingredient_rxcui", "candidate_ingredient_name", "score"]


def read_tsv(name: str, cols: list[str]) -> pd.DataFrame:
    return pd.read_csv(SIDER / name, sep="\t", header=None, names=cols, dtype=str,
                       keep_default_na=False, quoting=3)


def stitch_to_cid(stitch_id: str) -> int:
    return int(stitch_id[4:])  # CID1/CID0 + 8 digits; e.g. CID100000085 -> 85


def name_like(s: str) -> bool:
    return len(s) <= 60 and not _CODE.match(s)


def incomplete(rec: dict) -> bool:
    return not rec.get("title") or not rec.get("synonyms")


class Mapper:
    def __init__(self, lookup: pd.DataFrame, shared_names: frozenset[str] = frozenset()):
        self.shared_names = shared_names  # normalised SIDER names used by >1 STITCH id
        single = lookup[lookup.n_ingredients == 1]
        self.single = dict(zip(single.name_norm, single.ingredient_rxcui))
        self.ing_name = dict(zip(lookup.ingredient_rxcui, lookup.ingredient_name))
        self.all_names = lookup.drop_duplicates("name_norm").name_norm.tolist()
        self.name_ings = lookup.groupby("name_norm").agg(
            rx=("ingredient_rxcui", lambda s: ",".join(sorted(set(s)))),
            nm=("ingredient_name", lambda s: " / ".join(sorted(set(s)))))

    def cand(self, source: str, name: str, rx: str | None, score=None) -> dict:
        return dict(candidate_source=source, candidate_name=name, candidate_ingredient_rxcui=rx,
                    candidate_ingredient_name=self.ing_name.get(rx) if rx else None, score=score)

    # ---------------- routes ----------------
    def _rxnav_ings(self, rxcuis: list[str]) -> set[str]:
        ings = set()
        for c in rxcuis:
            for rx, nm in rxnav.ingredients_of(c):
                ings.add(rx)
                self.ing_name.setdefault(rx, nm)
        return ings

    def unii_route(self, synonyms: list[str]) -> dict[str, list[str]]:
        hits: dict[str, list[str]] = {}
        for u in sorted({s[5:] for s in synonyms if s.startswith("UNII-")}):
            ings = self._rxnav_ings(rxnav.unii_rxcuis(u))
            if len(ings) == 1:
                hits.setdefault(ings.pop(), []).append(f"UNII-{u}")
        return hits

    def synonym_hits(self, names: list[str]) -> tuple[dict[str, list[tuple[str, bool]]], str | None]:
        """IN -> [(name, stripped?)]. Local lookup first; RxNav exact search only if it finds nothing."""
        hits: dict[str, list[tuple[str, bool]]] = {}
        for s in names:  # Title first, then synonyms in PubChem order
            n = norm_name(s)
            rx, stripped = self.single.get(n), False
            if not rx and strip_salt(n) != n:
                rx, stripped = self.single.get(strip_salt(n)), True
            if rx:
                hits.setdefault(rx, []).append((s, stripped))
        if hits:
            return hits, "synonym_lookup"
        for s in [n for n in names if name_like(n)][: RXNAV_SYNONYMS + 1]:
            ings, stripped = self._rxnav_ings(rxnav.exact_rxcuis(s)), False
            if not ings and strip_salt(s) != norm_name(s):
                ings, stripped = self._rxnav_ings(rxnav.exact_rxcuis(strip_salt(s))), True
            if len(ings) == 1:  # a multi-ingredient name is not evidence for one IN
                hits.setdefault(ings.pop(), []).append((s, stripped))
        return hits, ("synonym_rxnav" if hits else None)

    def decide(self, rec: dict) -> dict:
        """Both routes on one PubChem record -> status accepted / disagree / none."""
        title, syns = rec.get("title"), rec.get("synonyms") or []
        names = list(dict.fromkeys(([title] if title else []) + syns))
        U = self.unii_route(syns)
        H, s_method = self.synonym_hits(names)
        counts = {rx: len(v) for rx, v in H.items()}
        total = sum(counts.values())
        title_rx = next((rx for rx, v in H.items() if any(n == title for n, _ in v)), None)
        choice, rule, weak = None, None, {}
        if len(H) == 1:
            rx = next(iter(H))
            if s_method == "synonym_rxnav" and not (title_rx == rx or counts[rx] >= 2):
                weak = H
            else:
                choice, rule = rx, "unanimous"
        elif len(H) > 1 and title_rx and counts[title_rx] >= MAJORITY_MIN_HITS \
                and counts[title_rx] >= MAJORITY_SHARE * total:
            choice, rule = title_rx, "majority"

        d = dict(title=title, n_synonyms=len(syns), U=U, H=H, s_method=s_method, weak=weak,
                 unii_ingredients=",".join(sorted(U)) or None,
                 synonym_ingredients=",".join(sorted(H)) or None, synonym_choice=choice,
                 synonym_rule=rule, synonym_route=s_method,
                 n_unii_hits=sum(map(len, U.values())), n_synonym_hits=total,
                 n_choice_hits=counts.get(choice, 0) if choice else None,
                 synonym_hit_counts=";".join(f"{rx}:{c}" for rx, c in sorted(counts.items(), key=lambda kv: -kv[1])) or None,
                 status="none", rx=None, method=None, reason=None, matched_name=None, stripped=False)
        if len(U) > 1:
            d.update(status="disagree", reason="uniis_disagree")
        elif len(H) > 1 and choice is None:
            d.update(status="disagree", reason="synonyms_disagree")
        elif U and choice and set(U) != {choice}:
            d.update(status="disagree", reason="unii_vs_synonym")
        elif choice or U:
            rx = choice or next(iter(U))
            stripped = bool(choice) and all(st for _, st in H[choice])
            method = ("unii+" + s_method) if (U and choice) else (s_method if choice else "unii")
            d.update(status="accepted", rx=rx, stripped=stripped,
                     method=method + ("_stripped" if stripped else ""),
                     matched_name=H[choice][0][0] if choice else U[rx][0])
        return d

    def disagreement_cands(self, d: dict, tag: str = "") -> list[dict]:
        out = [self.cand(f"unii{tag}", " | ".join(v[:5]), rx) for rx, v in d["U"].items()]
        out += [self.cand(f"{d['s_method'] or 'synonym'}{tag}", " | ".join(n for n, _ in v[:5]), rx, score=len(v))
                for rx, v in d["H"].items()]
        return out

    # ---------------- review candidates ----------------
    def candidates(self, query, sider_name, labels=("title", "sider_name")) -> list[dict]:
        """approximateTerm + rapidfuzz candidates for drugs that no route mapped."""
        rows = []
        if query:
            for c in rxnav.approximate(query, max_entries=3):
                if c.get("rank") != "1":
                    continue
                for rx in sorted(self._rxnav_ings([c["rxcui"]])):
                    rows.append(self.cand(f"rxnav_approx({labels[0]})", c.get("name") or c["rxcui"],
                                          rx, float(c["score"])))
        for label, q in ((f"fuzzy({labels[0]})", query), (f"fuzzy({labels[1]})", sider_name)):
            if not q or label == "fuzzy(None)":
                continue
            for cand, score, _ in process.extract(norm_name(q), self.all_names, scorer=fuzz.token_sort_ratio,
                                                  limit=FUZZY_TOP_K, score_cutoff=FUZZY_CUTOFF):
                rows.append(dict(candidate_source=label, candidate_name=cand,
                                 candidate_ingredient_rxcui=self.name_ings.loc[cand, "rx"],
                                 candidate_ingredient_name=self.name_ings.loc[cand, "nm"],
                                 score=round(score, 1)))
        return rows

    def partial_cands(self, sider_name: str | None, flat: dict) -> list[dict]:
        """Incomplete flat record: SIDER name, partial PubChem data, and candidates from it."""
        title = flat.get("title")
        syns = [s for s in (flat.get("synonyms") or []) if name_like(s) and s != title][:PARTIAL_SYNONYMS]
        cands = []
        if sider_name:
            cands.append(self.cand("sider_name_truncated", sider_name, self.single.get(norm_name(sider_name))))
        cands += [self.cand("pubchem_title(flat)", title, None)] if title else []
        cands += [self.cand("pubchem_synonym(flat)", s, None) for s in syns]
        query, qlabel = (title, "flat_title") if title else ((syns[0], "flat_synonym") if syns else (None, None))
        if query:
            cands += self.candidates(query, None, labels=(qlabel, None))
        return cands

    def sider_name_ingredient(self, sider_name: str | None) -> tuple[str | None, str | None]:
        """Single IN for the truncated SIDER name: local lookup, else RxNav exact search (cached)."""
        if not sider_name:
            return None, None
        rx = self.single.get(norm_name(sider_name))
        if rx:
            return rx, "lookup"
        ings = self._rxnav_ings(rxnav.exact_rxcuis(sider_name))
        return (ings.pop(), "rxnav_exact") if len(ings) == 1 else (None, None)

    # ---------------- per drug ----------------
    def map_drug(self, stitch_id: str, sider_name: str | None, flat_rec: dict,
                 stereo: list[tuple[int, dict]]) -> tuple[dict, list[dict]]:
        fd = self.decide(flat_rec)
        sds = [(c, self.decide(r)) for c, r in stereo]
        st_acc = {}
        for c, d in sds:
            if d["status"] == "accepted":
                st_acc.setdefault(d["rx"], []).append((c, d))
        row = dict(stitch_id=stitch_id, pubchem_cid=stitch_to_cid(stitch_id), sider_name=sider_name,
                   stereo_cids=",".join(str(c) for c, _ in stereo) or None,
                   stereo_ingredients=",".join(sorted(st_acc)) or None,
                   flat_ingredient_rxcui=fd["rx"], flat_ingredient_name=self.ing_name.get(fd["rx"]) if fd["rx"] else None,
                   flat_map_method=fd["method"] or (f"disagree:{fd['reason']}" if fd["status"] == "disagree" else None),
                   ingredient_rxcui=None, ingredient_name=None, map_method=None, map_score=None,
                   matched_name=None, review_reason=None, proposed_ingredient_rxcui=None,
                   proposed_ingredient_name=None, stereo_override=None,
                   stereo_override_rxcui=None, stereo_override_name=None,
                   sider_name_rxcui=None, sider_name_source=None, route_ingredients=None,
                   sider_name_check=None)
        review: list[dict] = []

        def use(d: dict, suffix: str, cid: int | None = None):
            row.update({k: d[k] for k in ("unii_ingredients", "synonym_ingredients", "synonym_choice",
                                          "synonym_rule", "synonym_route", "n_unii_hits", "n_synonym_hits",
                                          "n_choice_hits", "synonym_hit_counts", "n_synonyms")})
            row.update(pubchem_title=d["title"], decided_on_cid=cid or row["pubchem_cid"])
            if d["status"] == "accepted":
                row.update(ingredient_rxcui=d["rx"], ingredient_name=self.ing_name.get(d["rx"]),
                           map_method=d["method"] + suffix, map_score=100.0, matched_name=d["matched_name"])

        if len(st_acc) > 1:
            use(fd, "")
            row.update(ingredient_rxcui=None, ingredient_name=None, map_score=None, matched_name=None,
                       map_method="review_disagreement_stereo", review_reason="stereo_cids_disagree")
            for rx, lst in st_acc.items():
                for c, d in lst:
                    review.append(self.cand(f"stereo_cid:{c}:{d['method']}", d["matched_name"], rx))
            if fd["status"] == "accepted":
                review.append(self.cand(f"flat:{fd['method']}", fd["matched_name"], fd["rx"]))
        elif fd["status"] == "accepted":
            if st_acc and next(iter(st_acc)) != fd["rx"]:
                c, d = next(iter(st_acc.values()))[0]
                sn_rx, sn_src = self.sider_name_ingredient(sider_name)
                row.update(stereo_override_rxcui=d["rx"], stereo_override_name=self.ing_name.get(d["rx"]),
                           sider_name_rxcui=sn_rx, sider_name_source=sn_src)
                if sn_rx == d["rx"]:  # the SIDER name corroborates the stereo ingredient
                    row["stereo_override"] = "accepted"
                    use(d, "_stereo_override", c)
                else:                 # not corroborated: keep the flat result
                    row["stereo_override"] = "reverted"
                    use(fd, "")
            else:
                use(fd, "")
        elif fd["status"] == "disagree":
            use(fd, "")
            row.update(map_method="review_disagreement", review_reason=fd["reason"])
            review += self.disagreement_cands(fd)
            for rx, lst in st_acc.items():  # stereo result shown to the reviewer, not applied
                review.append(self.cand(f"stereo_cid:{lst[0][0]}:{lst[0][1]['method']}", lst[0][1]["matched_name"], rx))
        elif st_acc:
            c, d = next(iter(st_acc.values()))[0]
            use(d, "_stereo", c)
        else:
            use(fd, "")
            st_dis = [(c, d) for c, d in sds if d["status"] == "disagree"]
            if st_dis:
                row.update(map_method="review_disagreement_stereo", review_reason=st_dis[0][1]["reason"])
                for c, d in st_dis:
                    review += self.disagreement_cands(d, tag=f"(stereo_cid:{c})")
            elif incomplete(flat_rec):
                reason = ("no_stereo_ids" if not stereo else
                          "no_stereo_record" if all(not r.get("title") and not r.get("synonyms")
                                                    for _, r in stereo) else "no_route_on_stereo")
                review = self.partial_cands(sider_name, flat_rec)
                row.update(map_method="review_sider_name_only" if review else "unmapped",
                           review_reason=reason if review else reason + "_and_no_candidates")
            else:
                review = [self.cand("synonym_rxnav_single_hit", " | ".join(n for n, _ in v), rx)
                          for rx, v in fd["weak"].items()]
                review += self.candidates(fd["title"], sider_name)
                reason = "no_route_flat_or_stereo" if stereo else "no_route_matched"
                row.update(map_method="review_fuzzy_only" if review else "unmapped",
                           review_reason=reason if review else reason + "_no_candidates")
            fz = [r["score"] for r in review if str(r["candidate_source"]).startswith("fuzzy")]
            row["map_score"] = max(fz) if fz else None

        # forced review, then SIDER-name conflict check (applied last)
        if row["ingredient_rxcui"]:
            sn_rx = self.single.get(norm_name(sider_name)) if sider_name else None
            reason = None
            if stitch_id in FORCE_REVIEW:
                reason = "forced_review"
            elif sn_rx and sn_rx != row["ingredient_rxcui"]:
                reason = "sider_name_conflict"
            if reason:
                review.append(self.cand(f"proposed:{row['map_method']}", row["matched_name"], row["ingredient_rxcui"]))
                if sn_rx:
                    review.append(self.cand("sider_name_truncated", sider_name, sn_rx))
                row.update(proposed_ingredient_rxcui=row["ingredient_rxcui"],
                           proposed_ingredient_name=row["ingredient_name"],
                           ingredient_rxcui=None, ingredient_name=None, map_score=None,
                           map_method="review_" + reason, review_reason=FORCE_REVIEW.get(stitch_id, reason))
        # ---- final route: the truncated SIDER name itself ----
        route_ings = {rx for d in [fd] + [d for _, d in sds] for part in (d["U"], d["H"], d["weak"]) for rx in part}
        row["route_ingredients"] = ",".join(sorted(route_ings)) or None
        if row["ingredient_rxcui"] is None and stitch_id in FORCE_REVIEW:
            # forced review applies whatever the route outcome (incl. disagreements)
            row.update(map_method="review_forced_review", review_reason=FORCE_REVIEW[stitch_id])
        elif row["ingredient_rxcui"] is None and row["map_method"] not in (
                "review_forced_review", "review_sider_name_conflict"):
            check, sn_rx, sn_src = self.sider_name_route(sider_name)
            disputed = row["map_method"].startswith("review_disagreement")
            if sn_rx and disputed:
                check = "accepted_tiebreak" if sn_rx in route_ings else "rejected:not_a_disputed_candidate"
            elif sn_rx and not route_ings <= {sn_rx}:
                check = "rejected:route_points_elsewhere"
            row.update(sider_name_check=check, sider_name_rxcui=sn_rx, sider_name_source=sn_src)
            if check.startswith("accepted"):
                row.update(ingredient_rxcui=sn_rx, ingredient_name=self.ing_name.get(sn_rx), map_score=100.0,
                           map_method="sider_name_tiebreak" if disputed else "sider_name_exact",
                           matched_name=f"{sider_name} [{sn_src}]", review_reason=None)
                review = []
        for r in review:
            r.update(stitch_id=stitch_id, sider_name=sider_name, pubchem_title=row.get("pubchem_title"),
                     review_reason=row["review_reason"])
        return row, review

    def sider_name_route(self, sider_name: str | None) -> tuple[str, str | None, str | None]:
        """Eligibility + single-ingredient exact match of the truncated SIDER name."""
        if not sider_name:
            return "rejected:no_sider_name", None, None
        n = norm_name(sider_name)
        if n in self.shared_names:
            return "rejected:shared_name", None, None
        if n in ELEMENTS:
            return "rejected:element_name", None, None
        sn_rx, sn_src = self.sider_name_ingredient(sider_name)
        if not sn_rx:
            return "rejected:no_single_exact_match", None, None
        return "accepted", sn_rx, sn_src


def check_join(table: pd.DataFrame, label: str, drugs: pd.DataFrame) -> pd.DataFrame:
    """Attach the mapping on the flat STITCH ID and log join counts."""
    in_names = table.stitch_id.isin(drugs.loc[drugs.in_drug_names, "stitch_id"])
    mapped = table.stitch_id.isin(drugs.loc[drugs.ingredient_rxcui.notna(), "stitch_id"])
    log.info("%s join: rows=%d, distinct drugs=%d; rows on drug_names ids=%d, on other ids=%d; "
             "rows on mapped drugs=%d (%d drugs)", label, len(table), table.stitch_id.nunique(),
             int(in_names.sum()), int((~in_names).sum()), int(mapped.sum()),
             table.loc[mapped, "stitch_id"].nunique())
    out = table.merge(drugs[["stitch_id", "ingredient_rxcui", "ingredient_name", "in_drug_names"]],
                      on="stitch_id", how="left", validate="many_to_one")
    assert len(out) == len(table) and out.in_drug_names.notna().all(), f"{label}: join lost rows"
    return out


def main() -> None:
    lookup = pd.read_parquet(PROCESSED / "rxnorm_name_lookup.parquet")
    prescribable = set(pd.read_parquet(PROCESSED / "rxnorm_ingredients.parquet").rxcui)

    # ---- raw SIDER tables (PT only) ----
    names = read_tsv("drug_names.tsv", ["stitch_id", "sider_name"])
    log.info("drug_names rows: %d, distinct stitch_id: %d; names containing a space: %d",
             len(names), names.stitch_id.nunique(), int(names.sider_name.str.contains(" ").sum()))

    se = read_tsv("meddra_all_se.tsv", ["stitch_id", "stitch_stereo", "umls_label",
                                        "meddra_type", "umls_cui", "pt_name"])
    stereo_of = se.groupby("stitch_id").stitch_stereo.agg(lambda s: sorted(set(s))).to_dict()
    log.info("meddra_all_se rows: %d (by meddra_type: %s)", len(se), se.meddra_type.value_counts().to_dict())
    se = (se[se.meddra_type == "PT"].drop_duplicates(["stitch_id", "umls_cui", "pt_name"])
          [["stitch_id", "umls_cui", "pt_name"]])
    log.info("side effects (PT, deduplicated drug x PT): %d, distinct PTs: %d", len(se), se.pt_name.nunique())

    fq = read_tsv("meddra_freq.tsv", ["stitch_id", "stitch_stereo", "umls_label", "placebo",
                                      "freq_desc", "freq_lower", "freq_upper", "meddra_type",
                                      "umls_cui", "pt_name"])
    log.info("meddra_freq rows: %d (by meddra_type: %s)", len(fq), fq.meddra_type.value_counts().to_dict())
    fq = fq[fq.meddra_type == "PT"].drop(columns=["meddra_type", "umls_label"]).drop_duplicates()
    fq["placebo"] = fq.placebo == "placebo"
    fq["freq_lower"] = pd.to_numeric(fq.freq_lower, errors="coerce")
    fq["freq_upper"] = pd.to_numeric(fq.freq_upper, errors="coerce")
    log.info("frequencies (PT, exact duplicates dropped): %d rows, %d drug x PT pairs, placebo rows: %d",
             len(fq), len(fq.drop_duplicates(["stitch_id", "pt_name"])), int(fq.placebo.sum()))

    ind = read_tsv("meddra_all_indications.tsv", ["stitch_id", "umls_label", "method",
                                                  "concept_name", "meddra_type", "umls_cui", "pt_name"])
    log.info("meddra_all_indications rows: %d (by meddra_type: %s)", len(ind),
             ind.meddra_type.value_counts().to_dict())
    ind = ind[ind.meddra_type == "PT"][["stitch_id", "umls_cui", "pt_name", "method"]].drop_duplicates()
    log.info("indications (PT): %d rows, %d drug x PT pairs; by method: %s", len(ind),
             len(ind.drop_duplicates(["stitch_id", "pt_name"])), ind.method.value_counts().to_dict())

    # ---- drug list: drug_names + indication-only ids ----
    extra = sorted(set(ind.stitch_id) - set(names.stitch_id))
    log.info("STITCH ids only in indications (in_drug_names=False): %d", len(extra))
    drug_ids = pd.concat([names.assign(in_drug_names=True),
                          pd.DataFrame({"stitch_id": extra, "sider_name": None, "in_drug_names": False})],
                         ignore_index=True)

    # ---- PubChem records: flat CIDs and all stereo CIDs ----
    stereo_cids = {s: [c for c in map(stitch_to_cid, stereo_of.get(s, [])) if c != stitch_to_cid(s)]
                   for s in drug_ids.stitch_id}
    all_cids = sorted({stitch_to_cid(s) for s in drug_ids.stitch_id} | {c for v in stereo_cids.values() for c in v})
    recs = pubchem.records(all_cids)
    log.info("PubChem: %d records (%s); drugs with >=1 stereo CID != flat: %d",
             len(recs), pubchem.stats, sum(bool(v) for v in stereo_cids.values()))

    nn = names.sider_name.map(norm_name)
    shared_names = frozenset(nn[nn.duplicated(keep=False)])
    log.info("SIDER names shared by >1 STITCH id: %d names (%d drugs)", len(shared_names), int(nn.isin(shared_names).sum()))
    mapper = Mapper(lookup, shared_names)
    rows, review_rows = [], []
    for i, (stitch_id, sider_name, in_dn) in enumerate(drug_ids.itertuples(index=False), 1):
        row, rev = mapper.map_drug(stitch_id, sider_name, recs[stitch_to_cid(stitch_id)],
                                   [(c, recs[c]) for c in stereo_cids[stitch_id]])
        row["in_drug_names"] = in_dn
        rows.append(row)
        review_rows += rev
        if i % 100 == 0 or i == len(drug_ids):
            log.info("mapped %d / %d drugs; RxNav %s", i, len(drug_ids), rxnav.stats)

    drugs = pd.DataFrame(rows)
    review = pd.DataFrame(review_rows, columns=REVIEW_COLS)

    # ---- manual decisions (applied after all routes) ----
    man = pd.read_csv(MANUAL, dtype=str, keep_default_na=False)
    log.info("manual decisions: %d rows from %s (%s)", len(man), MANUAL, man.decision.value_counts().to_dict())
    idx = drugs.set_index("stitch_id").index
    for r in man.itertuples(index=False):
        if r.stitch_id not in idx:
            raise ValueError(f"manual decision for unknown stitch_id {r.stitch_id}")
        i = drugs.index[drugs.stitch_id == r.stitch_id][0]
        prev = drugs.at[i, "map_method"]
        if not str(prev).startswith(("review", "unmapped")) and drugs.at[i, "ingredient_rxcui"] != r.rxcui:
            log.warning("manual decision overrides an automatic mapping: %s %s was %s -> %s",
                        r.stitch_id, r.sider_name, prev, r.ingredient)
        if r.decision != "exclude" and r.rxcui not in mapper.ing_name:
            log.warning("manual rxcui %s (%s) is not a known ingredient", r.rxcui, r.ingredient)
        if r.decision == "exclude":
            drugs.loc[i, ["ingredient_rxcui", "ingredient_name", "map_method", "map_score", "matched_name",
                          "review_reason"]] = [None, None, "excluded", None, None, f"excluded: {r.note}"]
            continue
        drugs.loc[i, ["ingredient_rxcui", "ingredient_name", "map_method", "map_score", "matched_name",
                      "review_reason"]] = [r.rxcui, r.ingredient, "manual", 100.0,
                                           f"{r.decision}: {r.note}", None]
    review = review[~review.stitch_id.isin(man.stitch_id)]

    # ---- review file: most side-effect rows first ----
    n_se = se.groupby("stitch_id").size()
    review = review.assign(n_side_effect_rows=review.stitch_id.map(n_se).fillna(0).astype(int))
    review = review.sort_values(["n_side_effect_rows", "stitch_id"], ascending=[False, True], kind="stable")
    drugs["in_prescribable"] = drugs.ingredient_rxcui.isin(prescribable).astype("boolean")
    drugs.loc[drugs.ingredient_rxcui.isna(), "in_prescribable"] = pd.NA

    # ---- stats (universe = in_drug_names) ----
    uni = drugs[drugs.in_drug_names]
    log.info("map_method counts (drug_names universe, n=%d): %s", len(uni), uni.map_method.value_counts().to_dict())
    log.info("map_method counts (indication-only ids, n=%d): %s", int((~drugs.in_drug_names).sum()),
             drugs[~drugs.in_drug_names].map_method.value_counts().to_dict())
    log.info("review_reason counts (universe): %s", uni.review_reason.value_counts().to_dict())
    m = uni[uni.ingredient_rxcui.notna()]
    log.info("stereo override candidates: %s", uni.stereo_override.value_counts().to_dict())
    log.info("mapped: %d / %d; in_prescribable=False: %d; _stereo_override: %d; _stripped: %d; majority rule: %d",
             len(m), len(uni), int((m.in_prescribable == False).sum()),  # noqa: E712
             int(m.map_method.str.contains("_stereo_override").sum()),
             int(m.map_method.str.contains("_stripped").sum()), int((m.synonym_rule == "majority").sum()))
    both = uni[uni.unii_ingredients.notna() & ~uni.unii_ingredients.str.contains(",", na=False)
               & uni.synonym_choice.notna()]
    agree = int((both.unii_ingredients == both.synonym_choice).sum())
    log.info("UNII vs synonym agreement where both give one IN: %d / %d (%.1f%%)",
             agree, len(both), 100 * agree / max(len(both), 1))
    shared = m.groupby("ingredient_rxcui").stitch_id.nunique()
    log.info("ingredient RxCUIs shared by >1 STITCH id: %d (covering %d drugs)",
             int((shared > 1).sum()), int(shared[shared > 1].sum()))

    # ---- side-effect tables keyed on flat STITCH id ----
    se = check_join(se, "side_effects", drugs)
    fq = check_join(fq, "frequencies", drugs)
    ind = check_join(ind, "indications", drugs)

    for f in ("sider_drugs", "sider_fuzzy_review", "sider_side_effects", "sider_frequencies", "sider_indications"):
        (PROCESSED / f"{f}.parquet").unlink(missing_ok=True)
    drugs.to_parquet(PROCESSED / "sider_drugs.parquet", index=False)
    review.to_parquet(PROCESSED / "sider_fuzzy_review.parquet", index=False)
    se.to_parquet(PROCESSED / "sider_side_effects.parquet", index=False)
    fq.to_parquet(PROCESSED / "sider_frequencies.parquet", index=False)
    ind.to_parquet(PROCESSED / "sider_indications.parquet", index=False)
    log.info("wrote sider_*.parquet to %s", PROCESSED)


if __name__ == "__main__":
    start_logging(log)
    main()
