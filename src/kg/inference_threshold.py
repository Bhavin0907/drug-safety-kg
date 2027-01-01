"""Phase 4 (Novelty 2): where the inference penalty changes the interaction ranking qualitatively.

The sensitivity analysis (sensitivity .7) found the interaction top 20 almost unchanged for inference
penalties up to 0.70 and almost entirely replaced at 0.767 and above (one-at-a-time grid). This script
locates the change exactly and says which claims cross which: it re-scores the interaction claims of the
active graph configuration for every factor on a fine grid, with all other parameters at baseline, finds
every factor at which the top-k set (ties with the k-th score included) changes, and for each change lists
the claims that enter and leave with their evidence groups (source, inference or not, path confidence).

It also computes the analytic threshold at which a claim resting on one definite FDA-label class statement
(w_label x definite strength x membership confidence x f) equals a direct DrugCentral interaction at risk
level "significant" (w_DrugCentral x 0.7 x recency), from the stored edge confidences, so the two can be
compared.

Output: data/processed/kg/inference_threshold.json (tagged per graph configuration).
Log: logs/kg_inference_threshold.log. Read-only on the graph.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from src.ingest.common import get_logger, start_logging
from src.kg import paths as P
from src.kg import scoring as S
from src.kg.common import KG, configuration, driver, excluded_sources, tagged

log = get_logger("kg_inference_threshold")
GRID = np.round(np.arange(0.500, 0.9001, 0.001), 3)
K = 20


def topset(x: np.ndarray, k: int) -> np.ndarray:        # as src/kg/sensitivity.py
    thr = np.partition(x, len(x) - k)[len(x) - k]
    return np.flatnonzero(x >= thr - 1e-12)


def groups_of(t: S.ClaimTable, i: int, conf: np.ndarray, names: list[str], f: float) -> list[dict]:
    g = t.g
    items = np.flatnonzero(g.claim == i)
    out = []
    for it in items:
        s = g.start[it]
        e = g.start[it + 1] if it + 1 < len(g.start) else len(g.edge)
        pc = float(np.prod(conf[g.edge[s:e]]))
        out.append({"source": names[g.src[it]], "inference": bool(g.inference[it]), "edges": int(e - s),
                    "path_confidence_before_factor": round(pc, 4),
                    "path_confidence": round(pc * (f if g.inference[it] else 1.0), 4)})
    return sorted(out, key=lambda d: -d["path_confidence"])


def main() -> None:
    start_logging(log)
    log.info("graph configuration %s (excluded sources %s)", configuration(), excluded_sources())
    pcfg, scfg = P.load_config(), S.load_scoring()
    with driver() as d, d.session() as s:
        edges, tables, _ = S.build(s, pcfg, scfg)
        dc_sig = s.run("MATCH ()-[e:INTERACTS_WITH {source:'DrugCentral'}]->() WHERE e.evidence_rule CONTAINS 'Significant' "
                       "AND NOT e.evidence_rule CONTAINS 'Potentially' RETURN max(e.confidence) AS c").single()["c"]
        lab_def = s.run("MATCH (:Drug)-[e:INTERACTS_WITH {source:'FDA label'}]->(:DrugClass) WHERE e.evidence_rule = "
                        "'certainty:definite' AND coalesce(e.polarity,'affirmed') <> 'negated' RETURN max(e.confidence) AS c"
                        ).single()["c"]
        member = s.run("MATCH (:Drug)-[e:IN_CLASS {source:'DrugCentral'}]->(c:DrugClass) WHERE coalesce(c.is_group, 1) <> 0 "
                       "RETURN max(e.confidence) AS c").single()["c"]
    conf = edges.confidence.to_numpy(float)
    names = sorted(edges.source.unique())
    t = tables["interaction"]
    base_f = t.inference_factor
    analytic = dc_sig / (lab_def * member) if dc_sig and lab_def and member else None
    log.info("stored confidences: DrugCentral 'significant' interaction %s; definite label drug->class edge %s; "
             "class membership edge %s; analytic threshold f* = %s / (%s x %s) = %s",
             dc_sig, lab_def, member, dc_sig, lab_def, member, analytic)

    sets = [frozenset(topset(t.score(conf, inference_factor=f), K)) for f in GRID]
    changes = []
    for j in range(1, len(GRID)):
        if sets[j] != sets[j - 1]:
            lo, hi = float(GRID[j - 1]), float(GRID[j])
            ent, lev = sorted(sets[j] - sets[j - 1]), sorted(sets[j - 1] - sets[j])
            slo, shi = t.score(conf, inference_factor=lo), t.score(conf, inference_factor=hi)

            def desc(ix, f, sc):
                c = t.claims.iloc[ix]
                return {"a": c.a_name, "b": c.b_name, "shapes": c.get("shapes", ""), "score": round(float(sc[ix]), 5),
                        "groups": groups_of(t, ix, conf, names, f)}
            changes.append({"between": [lo, hi], "top_k_size": [len(sets[j - 1]), len(sets[j])],
                            "jaccard": round(len(sets[j] & sets[j - 1]) / len(sets[j] | sets[j - 1]), 4),
                            "entering": len(ent), "leaving": len(lev),
                            "entering_examples": [desc(i, hi, shi) for i in ent[:3]],
                            "leaving_examples": [desc(i, hi, shi) for i in lev[:3]],
                            "kth_score": [round(float(np.sort(slo)[::-1][K - 1]), 5),
                                          round(float(np.sort(shi)[::-1][K - 1]), 5)]})
            log.info("top-%d changes between f = %.3f and %.3f: %d enter, %d leave (Jaccard %.3f); k-th score %s",
                     K, lo, hi, len(ent), len(lev), changes[-1]["jaccard"], changes[-1]["kth_score"])
            for x in changes[-1]["entering_examples"]:
                log.info("    enters %s - %s  %.5f  %s", x["a"], x["b"], x["score"], x["groups"])
            for x in changes[-1]["leaving_examples"]:
                log.info("    leaves %s - %s  %.5f  %s", x["a"], x["b"], x["score"], x["groups"])
    rep = {"graph_configuration": configuration(), "baseline_factor": base_f, "k": K,
           "grid": [float(GRID[0]), float(GRID[-1]), 0.001],
           "stored_confidences": {"drugcentral_significant_interaction": dc_sig, "label_definite_drug_to_class": lab_def,
                                  "class_membership": member},
           "analytic_threshold": analytic, "top_k_changes": changes}
    tagged(KG / "inference_threshold.json").write_text(json.dumps(rep, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", tagged(KG / "inference_threshold.json"))


if __name__ == "__main__":
    main()
