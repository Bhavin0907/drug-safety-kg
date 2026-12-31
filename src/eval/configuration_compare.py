"""Phase 6 preparation: compare the two graph configurations (full and pre_label; src/kg/common.py).

Claim tables (Phase 4, src/kg/scoring.py outputs claim_scores.parquet and claim_scores_pre_label.parquet),
per family:
  claims, claims with score > 0, claims new in the full graph (supported only through label edges),
  claims held by both with a higher / equal / lower score, claims scoring 1.0, and the top-100 sets
  (ties included) of the two configurations compared by Jaccard index.
Development questions (Phase 5, src/retrieval/hybrid.py --check under each configuration):
  claims by channel status (graph_and_text, graph_only, text_only), the share of graph-held claims with
  text support and the share of text-supported claims the graph holds, alpha and E, and per question how
  the status of each claim moved between the configurations.

Output: data/processed/eval/configuration_compare.json; log: logs/eval_configuration_compare.log.
Run after scoring.py and hybrid.py --check under both configurations.
"""
from __future__ import annotations

import json
from collections import Counter

import numpy as np
import pandas as pd

from src.ingest.common import PROCESSED, get_logger, start_logging
from src.kg.common import KG

log = get_logger("eval_configuration_compare")
RETRIEVAL = PROCESSED / "retrieval"
OUT = PROCESSED / "eval" / "configuration_compare.json"
KEY = ["family", "a_key", "b_key"]


def topset(x: np.ndarray, k: int) -> set[int]:
    thr = np.partition(x, len(x) - k)[len(x) - k]
    return set(np.flatnonzero(x >= thr - 1e-12).tolist())


def claim_tables() -> dict:
    full = pd.read_parquet(KG / "claim_scores.parquet")
    pre = pd.read_parquet(KG / "claim_scores_pre_label.parquet")
    out = {}
    for fam in sorted(full.family.unique()):
        f, p = full[full.family == fam], pre[pre.family == fam]
        m = f.merge(p[KEY + ["score"]], on=KEY, how="outer", suffixes=("", "_pre"), indicator=True)
        both = m[m._merge == "both"]
        d = both.score - both.score_pre
        u = m.reset_index(drop=True)
        sf, sp = u.score.fillna(0).to_numpy(), u.score_pre.fillna(0).to_numpy()
        tf, tp = topset(sf, 100), topset(sp, 100)
        out[fam] = {
            "claims": {"pre_label": len(p), "full": len(f)},
            "claims_score_gt_0": {"pre_label": int((p.score > 0).sum()), "full": int((f.score > 0).sum())},
            "new_in_full": int((m._merge == "left_only").sum()),
            "new_in_full_score_gt_0": int(((m._merge == "left_only") & (m.score > 0)).sum()),
            "only_in_pre_label": int((m._merge == "right_only").sum()),
            "held_by_both": len(both),
            "held_by_both_score_higher": int((d > 1e-12).sum()),
            "held_by_both_score_equal": int((d.abs() <= 1e-12).sum()),
            "held_by_both_score_lower": int((d < -1e-12).sum()),
            "score_eq_1": {"pre_label": int((p.score >= 1 - 1e-12).sum()), "full": int((f.score >= 1 - 1e-12).sum())},
            "top100_set_size": {"pre_label": len(tp), "full": len(tf)},
            "top100_jaccard": round(len(tf & tp) / len(tf | tp), 4),
        }
        log.info("%s: %s", fam, out[fam])
    return out


def shares(tot: Counter) -> dict:
    g = tot["graph_and_text"] + tot["graph_only"]
    t = tot["graph_and_text"] + tot["text_only"]
    return {"graph_held_with_text_support": round(tot["graph_and_text"] / g, 4) if g else None,
            "text_supported_held_by_graph": round(tot["graph_and_text"] / t, 4) if t else None}


def _ids(q: dict) -> list[tuple]:
    return [(c["family"], tuple(c["subject"]), tuple(c["object"])) for c in q["claims"]]


def dev_questions() -> dict:
    runs = {}
    for name, path in [("pre_label", RETRIEVAL / "hybrid_check_relinked_pre_label.json"),
                       ("full", RETRIEVAL / "hybrid_check_relinked.json")]:
        with open(path, encoding="utf-8") as f:
            runs[name] = json.load(f)
    out = {}
    for name, r in runs.items():
        tot = Counter({k: v for k, v in r["claims_by_status"].items() if k in ("graph_and_text", "graph_only", "text_only")})
        res = r["results"]
        out[name] = {"claims_by_status": dict(tot), "claims": sum(tot.values()), **shares(tot),
                     "questions_E_eq_0": sum(1 for x in res if x["E"] == 0),
                     "questions_without_claims": sum(1 for x in res if x["n_claims"] == 0),
                     "mean_alpha": round(float(np.mean([x["alpha"] for x in res])), 4),
                     "alpha_range": r["alpha_range"]}
        log.info("%s: %s", name, out[name])
    # how each claim's status moved (claims keyed by family, subject and object identifiers)
    def claims(r):
        return {(q["id"], c["family"], tuple(c["subject"]), tuple(c["object"])): c["status"]
                for q in r["results"] for c in q["claims"]}
    a, b = claims(runs["pre_label"]), claims(runs["full"])
    moves = Counter(f"{a.get(k, 'absent')} -> {b.get(k, 'absent')}" for k in sorted(set(a) | set(b)))
    out["status_moves_pre_label_to_full"] = dict(sorted(moves.items()))
    out["per_question"] = [{"id": p["id"], "alpha": [p["alpha"], f["alpha"]], "E": [p["E"], f["E"]],
                            "claims": [p["n_claims"], f["n_claims"]],
                            # same top claim: family, status, match, subject and object (scores may differ)
                            "top1_same": [t[:5] for t in p["top"][:1]] == [t[:5] for t in f["top"][:1]],
                            "top1_same_scores_too": p["top"][:1] == f["top"][:1],
                            "claims_displaced": len(set(_ids(p)) - set(_ids(f))),
                            "claims_added": len(set(_ids(f)) - set(_ids(p)))}
                           for p, f in zip(runs["pre_label"]["results"], runs["full"]["results"])]
    out["top1_same"] = sum(x["top1_same"] for x in out["per_question"])
    out["questions_with_displaced_claims"] = {x["id"]: [x["claims_displaced"], x["claims_added"]]
                                              for x in out["per_question"] if x["claims_displaced"] or x["claims_added"]}
    log.info("status moves: %s; top-1 claim unchanged in %d / %d questions; displaced / added claims %s",
             out["status_moves_pre_label_to_full"], out["top1_same"], len(out["per_question"]),
             out["questions_with_displaced_claims"])
    return out


def main() -> None:
    start_logging(log)
    rep = {"claim_tables": claim_tables(), "development_questions": dev_questions()}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(rep, indent=2, default=str) + "\n", encoding="utf-8")
    log.info("wrote %s", OUT)


if __name__ == "__main__":
    main()
