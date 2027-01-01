"""Phase 6, step 6.1: draw the source sentences for the gold questions and write the writing sheets.

Questions are written by a person from source sentences (config/eval.yaml, docs/eval/question_guidelines.md);
this script only draws the sentences, in a fixed order, from the sources. It never reads the graph.

Pools (config/eval.yaml gold):
  seeds         the 30 Phase 2 sentences marked qa_seed = yes; drafts and annotations are not shown
  label_single  eligible label sentences (Phase 2 gold population), six section groups, drawn in random
                order per group and interleaved (rank 1 of every group, then rank 2, ...)
  label_multi   eligible sentences of four section groups containing a class- or enzyme-level marker word
                (fixed list in config/eval.yaml), same interleaving; sentences already on the single sheet
                are left out so that no sentence is offered twice
  ddi_single    DDIExtraction 2013 test split, positive pairs whose two entities are drugs or brands, one
                pair per sentence, random order
  ddi_multi     the same, with exactly one entity of type group
The 210 Phase 2 sample sentences are excluded from the label pools (the seeds are their own pool).

Outputs:
  data/processed/eval/gold_sheets/<pool>.csv    writing sheets (UTF-8 with BOM for Excel); gitignored
                                                 because they hold source text
  data/gold/phase6_draw_manifest.csv             pool, row order and source ids only; tracked
  data/gold/phase6_draw.json                     counts, seeds, config version; tracked
Re-runnable: the same config gives the same rows. It refuses to overwrite a sheet that has any filled
row (decision or question) unless --force, so written work is never lost.
Log: logs/eval_gold_draw.log.
"""
from __future__ import annotations

import argparse
import json
import re

import numpy as np
import pandas as pd
import yaml

from src.ingest.common import PROCESSED, REPO_ROOT, get_logger, start_logging

log = get_logger("eval_gold_draw")
CONFIG = REPO_ROOT / "config" / "eval.yaml"
SHEETS = PROCESSED / "eval" / "gold_sheets"
TRACKED = REPO_ROOT / "data" / "gold"
MIN_TOKENS, MAX_TOKENS = 4, 100          # Phase 2 gold population (src/extract/gold_sample.py)

# columns the writer fills (docs/eval/question_guidelines.md)
WRITE_COLS = ["decision", "skip_reason", "step", "question", "family", "subject_text", "subject_id",
              "object_text", "object_id", "polarity", "member_phrase", "member_rank", "member_text",
              "member_id", "second_sent_id", "notes"]


def load_cfg() -> dict:
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8"))


def eligible() -> pd.DataFrame:
    s = pd.read_parquet(PROCESSED / "label_sentences.parquet")
    s = s.sort_values(["spl_id", "section", "char_start"]).reset_index(drop=True)
    # neighbouring sentences in the same section, for context on the sheet
    grp = s.groupby(["spl_id", "section"]).text
    s["prev_text"], s["next_text"] = grp.shift(1), grp.shift(-1)
    clean = s[(s.kind == "sentence") & ~s.is_highlights & ~s.in_table & ~s.table_like & s.dup_of.isna()]
    el = clean[clean.n_tokens.between(MIN_TOKENS, MAX_TOKENS)].copy()
    log.info("label sentences %d; eligible (Phase 2 gold population) %d; by group %s", len(s), len(el),
             el.section_group.value_counts().to_dict())
    return el


def phase2_sample() -> tuple[set[str], pd.DataFrame]:
    man = pd.read_csv(TRACKED / "gold_manifest.csv")
    ann = json.loads((PROCESSED / "annotation" / "gold_first_annotation.json").read_text(encoding="utf-8"))
    seeds = [it for it in ann["items"] if it["sentence_fields"].get("qa_seed") == ["yes"]]
    seed_df = pd.DataFrame({"gold_item": [it["item_id"] for it in seeds], "sent_id": [it["sent_id"] for it in seeds]})
    return set(man.sent_id), seed_df


def interleave(df: pd.DataFrame, groups: list[str], stream: list[int], rows_per_group: int) -> pd.DataFrame:
    """Random order within each section group (one seeded stream, groups in config order), interleaved."""
    rng = np.random.default_rng(stream)
    parts = []
    for g in groups:
        sub = df[df.section_group == g].sort_values("sent_id")
        order = rng.permutation(len(sub))
        parts.append(sub.iloc[order].assign(group_rank=np.arange(1, len(sub) + 1)).head(rows_per_group))
    out = pd.concat(parts)
    out["group_pos"] = out.section_group.map({g: i for i, g in enumerate(groups)})
    return out.sort_values(["group_rank", "group_pos"]).drop(columns="group_pos").reset_index(drop=True)


def marker_re(markers: list[str]) -> re.Pattern:
    alts = [re.escape(m).replace(r"\ ", r"\s+") + r"s?" for m in markers]
    return re.compile(r"\b(?:" + "|".join(alts) + r")\b", re.I)


def label_rows(df: pd.DataFrame, pool: str, prefix: str) -> pd.DataFrame:
    out = pd.DataFrame({
        "qid": [f"{prefix}-{i:03d}" for i in range(1, len(df) + 1)],
        "pool": pool, "row": range(1, len(df) + 1),
        "section_group": df.section_group.values, "group_rank": df.get("group_rank", pd.Series([None] * len(df))).values,
        "label_drugs": df.ingredient_names.map(lambda v: "; ".join(v) if v is not None else "").values,
        "label_rxcuis": df.ingredient_rxcuis.map(lambda v: "; ".join(map(str, v)) if v is not None else "").values,
        "section": df.section.values, "subsection": df.subsection_title.fillna("").values,
        "sent_id": df.sent_id.values, "prev_text": df.prev_text.fillna("").values, "text": df.text.values,
        "next_text": df.next_text.fillna("").values})
    for c in WRITE_COLS:
        out[c] = ""
    return out


def ddi_rows(cfg: dict, key: str, prefix: str) -> pd.DataFrame:
    c = cfg["gold"][key]
    pairs = pd.read_parquet(PROCESSED / "ddi2013_pairs.parquet")
    ents = pd.read_parquet(PROCESSED / "ddi2013_entities.parquet").set_index("entity_id")
    sents = pd.read_parquet(PROCESSED / "ddi2013_sentences.parquet").set_index("sentence_id")
    p = pairs[(pairs.split.str.lower() == c["split"]) & pairs.ddi.astype(bool)].copy()
    p["t1"], p["t2"] = p.e1.map(ents.type), p.e2.map(ents.type)
    p["x1"], p["x2"] = p.e1.map(ents.text), p.e2.map(ents.text)
    if key == "ddi_single":
        ok = p.t1.isin(c["entity_types"]) & p.t2.isin(c["entity_types"])
    else:
        drugs = {"drug", "brand"}
        ok = ((p.t1 == c["group_entity"]) & p.t2.isin(drugs)) | ((p.t2 == c["group_entity"]) & p.t1.isin(drugs))
    p = p[ok].sort_values("pair_id")
    rng = np.random.default_rng(cfg["gold"]["streams"][key])
    p = p.iloc[rng.permutation(len(p))].drop_duplicates("sentence_id").head(c["rows"])
    log.info("%s: %d positive %s-split pairs qualify (%d sentences); %d rows written; types %s", key, int(ok.sum()),
             c["split"], p.sentence_id.nunique() if len(p) else 0, len(p), p["type"].value_counts().to_dict())
    out = pd.DataFrame({
        "qid": [f"{prefix}-{i:03d}" for i in range(1, len(p) + 1)], "pool": key, "row": range(1, len(p) + 1),
        "collection": p.collection.values, "sentence_id": p.sentence_id.values, "pair_id": p.pair_id.values,
        "entity1": p.x1.values, "entity1_type": p.t1.values, "entity2": p.x2.values, "entity2_type": p.t2.values,
        "ddi_type": p["type"].values, "text": p.sentence_id.map(sents.text).values})
    for col in WRITE_COLS:
        out[col] = ""
    out["family"] = "interaction"
    return out


def safe_write(df: pd.DataFrame, name: str, force: bool) -> None:
    path = SHEETS / f"{name}.csv"
    if path.exists() and not force:
        old = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
        if (old.get("decision", pd.Series(dtype=str)) != "").any() or (old.get("question", pd.Series(dtype=str)) != "").any():
            raise SystemExit(f"{path} has filled rows; not overwritten (use --force only if you mean to discard them)")
    df.to_csv(path, index=False, encoding="utf-8-sig")
    log.info("wrote %s (%d rows)", path, len(df))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="overwrite sheets even if rows are filled")
    args = ap.parse_args()
    start_logging(log)
    cfg = load_cfg()
    g = cfg["gold"]
    log.info("config %s, seed %s", cfg["version"], cfg["seed"])
    SHEETS.mkdir(parents=True, exist_ok=True)
    el = eligible()
    sampled, seed_df = phase2_sample()
    pool = el[~el.sent_id.isin(sampled)]
    log.info("excluding the %d Phase 2 sample sentences: %d eligible remain", len(sampled), len(pool))

    # seeds (all 30, in G-number order; neighbours from the full sentence table)
    allsent = pd.read_parquet(PROCESSED / "label_sentences.parquet").sort_values(["spl_id", "section", "char_start"])
    gs = allsent.groupby(["spl_id", "section"]).text
    allsent["prev_text"], allsent["next_text"] = gs.shift(1), gs.shift(-1)
    sd = seed_df.merge(allsent, on="sent_id", how="left")
    if sd.text.isna().any():
        raise SystemExit(f"seed sentences not found: {sd[sd.text.isna()].gold_item.tolist()}")
    seeds = label_rows(sd, "seeds", "SD").assign(gold_item=sd.gold_item.values)

    ls = interleave(pool, g["label_single"]["section_groups"], g["streams"]["label_single"],
                    g["label_single"]["rows_per_group"])
    single = label_rows(ls, "label_single", "LS")

    rx = marker_re(g["label_multi"]["markers"])
    mpool = pool[pool.section_group.isin(g["label_multi"]["section_groups"]) & pool.text.str.contains(rx)
                 & ~pool.sent_id.isin(set(ls.sent_id))]
    log.info("multi-step marker pool: %d sentences (by group %s)", len(mpool), mpool.section_group.value_counts().to_dict())
    lm = interleave(mpool, g["label_multi"]["section_groups"], g["streams"]["label_multi"],
                    g["label_multi"]["rows_per_group"])
    multi = label_rows(lm, "label_multi", "LM").assign(
        markers=lm.text.map(lambda t: ", ".join(sorted({m.group(0).lower() for m in rx.finditer(t)}))).values)

    ds, dm = ddi_rows(cfg, "ddi_single", "DS"), ddi_rows(cfg, "ddi_multi", "DM")

    for df, name in [(seeds, "seeds"), (single, "label_single"), (multi, "label_multi"), (ds, "ddi_single"),
                     (dm, "ddi_multi")]:
        safe_write(df, name, args.force)

    man = pd.concat([
        seeds[["qid", "pool", "row", "sent_id"]].rename(columns={"sent_id": "source_id"}),
        single[["qid", "pool", "row", "sent_id"]].rename(columns={"sent_id": "source_id"}),
        multi[["qid", "pool", "row", "sent_id"]].rename(columns={"sent_id": "source_id"}),
        ds[["qid", "pool", "row", "pair_id"]].rename(columns={"pair_id": "source_id"}),
        dm[["qid", "pool", "row", "pair_id"]].rename(columns={"pair_id": "source_id"})])
    man.to_csv(TRACKED / "phase6_draw_manifest.csv", index=False)
    info = {"config": cfg["version"], "seed": cfg["seed"], "streams": g["streams"],
            "eligible_label_sentences": len(el), "after_phase2_exclusion": len(pool),
            "multi_marker_pool": len(mpool), "rows": man.pool.value_counts().to_dict(),
            "single_rows_by_group": single.section_group.value_counts().to_dict(),
            "multi_rows_by_group": multi.section_group.value_counts().to_dict(),
            "targets": g["targets"]}
    (TRACKED / "phase6_draw.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
    log.info("draw summary: %s", info)


if __name__ == "__main__":
    main()
