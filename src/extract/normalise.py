"""Phase 2, step 2.4a: normalisation candidates for mentions without a dictionary identifier.

Input: label_mentions (step 2.3), rows with detected_by = "ner" (spans scispaCy found and no dictionary
matched) that are not suppressed. NER spans overlapping a dictionary span of another type are not
normalised (norm_status = "inside_other_type"): they are fragments the dictionary already read as part of
a longer term ("serotonin" in "serotonin syndrome", "alanine" in "alanine aminotransferase increased"). CHEMICAL spans are matched against the DRUG, DRUG_CLASS and TARGET
dictionaries, DISEASE spans against REACTION and CONDITION. Each distinct span string goes through a
cascade and stops at the first method that gives an answer:

  1 exact      norm_key(span) is a dictionary key.
  2 variant    a deterministic rewrite gives a dictionary key: plural -> singular ("seizures" ->
               "seizure"), the ABBREVIATIONS list ("DRESS" -> "drug reaction with eosinophilia and
               systemic symptoms"), or a word-order rule ("elevated INR" -> "INR increased" after
               abbreviation expansion). The rule is recorded.
  3 fuzzy      best rapidfuzz token_sort_ratio against the compatible keys (top 3 kept).
  4 embedding  nearest compatible keys by cosine similarity of SapBERT embeddings (top 3 kept).
               Model: cambridgeltl/SapBERT-from-PubMedBERT-fulltext at a pinned revision, [CLS]
               pooling as in the original SapBERT, weights cached in data/raw/models/.
Exact and variant matches are accepted (norm_status = "mapped"), then pass through the same
false-positive rules as dictionary mentions (mentions.RULES): a mapped mention a rule rejects gets
norm_status = "suppressed" and the rule name, so NER cannot bring back what the rules removed
("glucose" as a drug). Fuzzy and embedding results are
stored as candidates with their scores (norm_status = "candidate"): their acceptance thresholds are set
on the calibration half of the gold set (step 2.7), not chosen here. Steps 3 and 4 both run for every
string not resolved by 1-2, so the calibration can compare them.

Reaction terms and their embeddings are computed in memory only (no MedDRA list on disk).
Outputs (data/processed/): label_mention_norm (one row per NER-only mention: mention_id, norm_method,
norm_status, norm_ids, norm_key, variant_rule, fuzzy_* and emb_* candidates); norm_review.csv (distinct
strings by frequency with their best candidates). Log: logs/normalise.log.
"""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd
from rapidfuzz import fuzz, process

from src.extract.dictionaries import load_all, norm_key
from src.extract.mentions import apply_rules
from src.ingest.common import PROCESSED, RAW, get_logger, start_logging

log = get_logger("normalise")
SEED = 42
SAPBERT = "cambridgeltl/SapBERT-from-PubMedBERT-fulltext"
SAPBERT_REV = "090663c3ae57bf35ffe4d0d468a2a88d03051a4d"
TOPK = 3
GROUPS = {"CHEMICAL": ["drugs", "classes", "targets"], "DISEASE": ["reactions", "conditions", "condition_pts"]}
TYPE_OF = {"drugs": "DRUG", "classes": "DRUG_CLASS", "targets": "TARGET", "conditions": "CONDITION",
           "condition_pts": "CONDITION", "reactions": "REACTION"}

# Version-controlled abbreviation list: abbreviation -> expansion (must be a dictionary key after rewrite)
ABBREVIATIONS = {
    "alt": "alanine aminotransferase", "ast": "aspartate aminotransferase", "inr": "international normalised ratio",
    "dress": "drug reaction with eosinophilia and systemic symptoms", "nms": "neuroleptic malignant syndrome",
    "sjs": "stevens-johnson syndrome", "ten": "toxic epidermal necrolysis",
    "pml": "progressive multifocal leukoencephalopathy", "tma": "thrombotic microangiopathy",
    "ttp": "thrombotic thrombocytopenic purpura", "hus": "haemolytic uraemic syndrome",
    "dvt": "deep vein thrombosis", "mi": "myocardial infarction", "ards": "acute respiratory distress syndrome",
    "cdad": "clostridium difficile colitis", "pres": "posterior reversible encephalopathy syndrome",
    "hlh": "haemophagocytic lymphohistiocytosis", "ild": "interstitial lung disease",
    "tca": "tricyclic antidepressants", "tcas": "tricyclic antidepressants", "maoi": "monoamine oxidase inhibitors",
    "mdd": "major depression", "copd": "chronic obstructive pulmonary disease",
}
# word-order rules: (regex on the expanded key, replacement)
ORDER = [
    (re.compile(r"^(?:increased|elevated|raised|high|elevation of|increase in|increases in) (.+)$"), r"\1 increased"),
    (re.compile(r"^(?:decreased|reduced|low|lowered|decrease in|reduction in|reductions in) (.+)$"), r"\1 decreased"),
    (re.compile(r"^(?:prolonged|prolongation of) (.+)$"), r"\1 prolonged"),
    (re.compile(r"^(.+) prolongation$"), r"\1 prolonged"),
    (re.compile(r"^(?:abnormal) (.+)$"), r"\1 abnormal"),
]


def singular(word: str) -> list[str]:
    if len(word) < 4 or not word.endswith("s") or word.endswith("ss") or word.endswith("is"):
        return []
    if word.endswith("ies"):
        return [word[:-3] + "y"]
    if word.endswith(("ches", "shes", "xes", "ses")):
        return [word[:-2], word[:-1]]
    return [word[:-1]]


def variants(key: str) -> list[tuple[str, str]]:
    """Deterministic rewrites of a key, each with the rule that produced it."""
    out = []
    words = key.split(" ")
    exp = " ".join(ABBREVIATIONS.get(w, w) for w in words)
    if exp != key:
        out.append((exp, "abbreviation"))
    for base, tag in [(key, ""), (exp, "abbreviation+")]:
        w = base.split(" ")
        for s in singular(w[-1]):
            out.append((" ".join(w[:-1] + [s]), tag + "plural"))
        for rx, rep in ORDER:
            if rx.match(base):
                v = rx.sub(rep, base)
                out.append((v, tag + "word_order"))
                vw = v.split(" ")
                for s in singular(vw[0]) if len(vw) > 1 else []:
                    out.append((" ".join([s] + vw[1:]), tag + "word_order+plural"))
    seen, res = set(), []
    for v, r in out:
        if v not in seen and v != key:
            seen.add(v)
            res.append((v, r))
    return res


def load_sapbert():
    os.environ.setdefault("HF_HOME", str(RAW / "models"))
    os.environ.setdefault("HF_HUB_DISABLE_TELEMETRY", "1")
    os.environ.setdefault("HF_HUB_DISABLE_SYMLINKS_WARNING", "1")
    import torch
    from huggingface_hub import snapshot_download
    from sentence_transformers import SentenceTransformer, models
    torch.manual_seed(SEED)
    try:  # the pinned revision is downloaded once; later runs read the local copy without network calls
        path = snapshot_download(SAPBERT, revision=SAPBERT_REV, local_files_only=True)
    except Exception:
        path = snapshot_download(SAPBERT, revision=SAPBERT_REV)
    word = models.Transformer(path, max_seq_length=32)
    pool = models.Pooling(word.get_embedding_dimension(), pooling_mode="cls")
    return SentenceTransformer(modules=[word, pool], device="cpu")


def main() -> None:
    start_logging(log)
    dicts = load_all()
    M = pd.read_parquet(PROCESSED / "label_mentions.parquet")
    A = M[(M.detected_by == "ner") & ~M.suppressed]
    inside, N = A[A.overlaps_other_type], A[~A.overlaps_other_type]
    log.info("NER-only mentions: %d; inside a dictionary span of another type (not normalised): %d %s; "
             "to normalise: %d %s", len(A), len(inside), inside.ner_label.value_counts().to_dict(), len(N),
             N.ner_label.value_counts().to_dict())
    for a, exp in ABBREVIATIONS.items():
        if not any(norm_key(exp) in set(dicts[d].key) for d in dicts):
            raise SystemExit(f"abbreviation {a!r}: expansion {exp!r} is not a dictionary key")

    model = load_sapbert()
    log.info("SapBERT %s @ %s loaded ([CLS] pooling)", SAPBERT, SAPBERT_REV[:12])
    results = []
    for lab, names in GROUPS.items():
        voc = pd.concat([dicts[n].assign(entity_type=TYPE_OF[n]) for n in names], ignore_index=True)
        by_key = voc.groupby("key").agg(norm_ids=("norm_ids", lambda s: sorted({i for v in s for i in v})),
                                        types=("entity_type", lambda s: sorted(set(s))),
                                        name=("norm_name", "first"))
        keys = by_key.index.tolist()
        strings = sorted(set(N[N.ner_label == lab].text.map(norm_key)))
        log.info("%s: %d distinct span strings; vocabulary %d keys", lab, len(strings), len(keys))
        todo = []
        for i, k in enumerate(strings, 1):
            row = {"ner_label": lab, "norm_key": k}
            if k in by_key.index:
                row.update(norm_method="exact", norm_status="mapped", match_key=k)
            else:
                hit = next(((v, r) for v, r in variants(k) if v in by_key.index), None)
                if hit:
                    row.update(norm_method="variant", norm_status="mapped", match_key=hit[0], variant_rule=hit[1])
                else:
                    row.update(norm_method=None, norm_status="candidate")
                    todo.append(k)
            results.append(row)
            if i % 1000 == 0 or i == len(strings):
                log.info("  %s exact/variant pass: %d / %d strings", lab, i, len(strings))
        # fuzzy and embedding candidates for the rest
        log.info("  %s: %d strings need fuzzy and embedding candidates; encoding %d vocabulary keys", lab,
                 len(todo), len(keys))
        V = model.encode(keys, batch_size=256, normalize_embeddings=True, convert_to_numpy=True)
        Q = model.encode(todo, batch_size=256, normalize_embeddings=True, convert_to_numpy=True) if todo else None
        cand = {}
        for j, k in enumerate(todo):
            fz = process.extract(k, keys, scorer=fuzz.token_sort_ratio, limit=TOPK)
            sims = Q[j] @ V.T
            top = np.argsort(-sims)[:TOPK]
            cand[k] = {"fuzzy_keys": [f[0] for f in fz], "fuzzy_scores": [round(f[1] / 100, 4) for f in fz],
                       "emb_keys": [keys[t] for t in top], "emb_scores": [round(float(sims[t]), 4) for t in top]}
            if (j + 1) % 1000 == 0 or j + 1 == len(todo):
                log.info("  %s fuzzy/embedding: %d / %d strings", lab, j + 1, len(todo))
        for row in results:
            if row["ner_label"] == lab and row["norm_key"] in cand:
                row.update(cand[row["norm_key"]])
            mk = row.get("match_key") or (row.get("emb_keys") or [None])[0]
            if row["ner_label"] == lab and mk is not None:
                row["norm_ids" if row["norm_status"] == "mapped" else "emb_norm_ids"] = by_key.norm_ids[mk]
                row["types" if row["norm_status"] == "mapped" else "emb_types"] = by_key.types[mk]

    R = pd.DataFrame(results)
    out = N[["mention_id", "sent_id", "ner_label", "text"]].assign(norm_key=N.text.map(norm_key)).merge(
        R, on=["ner_label", "norm_key"], how="left")
    # the step 2.3 false-positive rules, applied to mapped mentions under their mapped type
    mp = out[out.norm_status == "mapped"]
    X = N.loc[N.mention_id.isin(mp.mention_id), ["mention_id", "sent_id", "span_start", "span_end"]].merge(
        mp[["mention_id", "match_key", "types"]], on="mention_id")
    X = X.explode("types").rename(columns={"types": "entity_type"}).assign(text=lambda d: d.match_key)
    D = M[(M.detected_by != "ner") & ~M.suppressed & (M.entity_type == "DRUG")]  # for the salt-name rule
    D = D[D.sent_id.isin(X.sent_id)][["mention_id", "sent_id", "span_start", "span_end", "entity_type", "text"]]
    u = pd.read_parquet(PROCESSED / "label_sentences.parquet", columns=["sent_id", "text"])
    Y = apply_rules(pd.concat([X, D], ignore_index=True), u[u.sent_id.isin(X.sent_id)].set_index("sent_id").text)
    hit = Y[Y.suppressed & Y.mention_id.isin(X.mention_id)].groupby("mention_id").rule.first()
    out.loc[out.mention_id.isin(hit.index), "norm_status"] = "suppressed"
    out["rule"] = out.mention_id.map(hit)
    log.info("mapped NER-only mentions suppressed by the step 2.3 rules: %d %s", len(hit), hit.value_counts().to_dict())
    out = pd.concat([out, inside[["mention_id", "sent_id", "ner_label", "text"]].assign(
        norm_key=inside.text.map(norm_key), norm_status="inside_other_type")], ignore_index=True)
    out.to_parquet(PROCESSED / "label_mention_norm.parquet", index=False)
    log.info("wrote label_mention_norm: %d mentions", len(out))
    log.info("norm_status: %s", out.groupby(["ner_label", "norm_status"]).size().to_dict())
    out = out[out.norm_status != "inside_other_type"]
    for lab, part in out.groupby("ner_label"):
        st = part.groupby(part.norm_method.fillna("candidate")).size().to_dict()
        rules = part[part.norm_method == "variant"].variant_rule.value_counts().to_dict()
        log.info("%s mentions by method: %s; variant rules %s", lab, st, rules)
        c = part[part.norm_status == "candidate"]
        if len(c):
            e = c.emb_scores.str[0]
            f = c.fuzzy_scores.str[0]
            log.info("%s candidates: %d mentions; top embedding score median %.3f (p10 %.3f, p90 %.3f); "
                     "top fuzzy score median %.3f; embedding and fuzzy agree on the top key: %d (%.1f%%)", lab,
                     len(c), e.median(), e.quantile(.1), e.quantile(.9), f.median(),
                     int((c.emb_keys.str[0] == c.fuzzy_keys.str[0]).sum()),
                     100 * (c.emb_keys.str[0] == c.fuzzy_keys.str[0]).mean())
    rev = (out.groupby(["ner_label", "norm_key"]).agg(
        n=("mention_id", "size"), norm_method=("norm_method", "first"), variant_rule=("variant_rule", "first"),
        match_key=("match_key", "first"), emb_key=("emb_keys", lambda s: s.iloc[0][0] if isinstance(s.iloc[0], (list, np.ndarray)) else None),
        emb_score=("emb_scores", lambda s: s.iloc[0][0] if isinstance(s.iloc[0], (list, np.ndarray)) else None),
        fuzzy_key=("fuzzy_keys", lambda s: s.iloc[0][0] if isinstance(s.iloc[0], (list, np.ndarray)) else None),
        fuzzy_score=("fuzzy_scores", lambda s: s.iloc[0][0] if isinstance(s.iloc[0], (list, np.ndarray)) else None))
        .reset_index().sort_values(["ner_label", "n"], ascending=[True, False]))
    rev.to_csv(PROCESSED / "norm_review.csv", index=False, encoding="utf-8")
    for lab, part in rev.groupby("ner_label"):
        log.info("%s most frequent strings: %s", lab, [
            (r.norm_key, r.n, r.norm_method or f"emb:{r.emb_key} {r.emb_score:.2f}" if r.emb_key else r.norm_method,
             r.match_key) for r in part.head(20).itertuples()])


if __name__ == "__main__":
    main()
