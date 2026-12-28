# Phase 4: Uncertainty Propagation (draft, in progress)

This entry is written while Phase 4 is under way. It records design decisions as they are made, so that the reasons are captured at the time; the full entry (what was built, statistics, results tables, figures) is completed when the phase ends.

## Design decisions

### Interaction reasoning shapes: class analogy and shared target excluded

Path enumeration (step 4.4) admits only paths whose shape is listed in `config/paths.yaml`. Two shapes are enabled: the direct `INTERACTS_WITH` edge, and the class-mediated path Drug → DrugClass — DrugClass ← Drug (three edges), in which the source itself asserts the interaction between the two classes. Two further shapes were considered and excluded:

- **Class analogy** (Drug A shares a class with drug X, and X interacts with drug B; four edges).
- **Shared target** (Drugs A and B both act at the same target, such as a cytochrome P450 enzyme; two edges).

Class membership and shared targets predict an interaction only when they are the mechanism of that interaction, for example when both drugs are substrates of CYP3A4 and one of them inhibits it. The path does not establish this. A shared class such as *Anti-Bacterial Agents* says nothing about whether two of its members interact with a third drug, and the DrugCentral target records behind `TARGETS` are binding or activity measurements that do not record whether a drug is a substrate, an inhibitor or an inducer of the enzyme. The class-mediated shape is different in kind: its middle edge is a source assertion that the two classes interact, so the path carries an interaction claim, whereas the excluded shapes would manufacture one. The volume they would add is not small; for warfarin and rifapentine, the two enabled shapes give one path, and class analogy alone would add 89. Both shapes remain in the configuration file, disabled, so the decision is visible and can be revisited as an ablation.

### FAERS evidence strength from IC025

Since step 4.5 the evidence-strength component of a FAERS edge's confidence is computed from the lower 95% bound of the Bayesian information component, IC025, rather than from the lower 95% bound of the reporting odds ratio. The transform is

  evidence_strength = 1 − 2^(−IC025) when IC025 > 0, and 0 otherwise.

This transform is a design choice, not a derivation. It was chosen because it applies the earlier ROR rule, 1 − 1/L for a lower bound L > 1, to the shrunk ratio 2^IC025, so that the two rules differ only in the disproportionality estimate and not in the mapping, and it is bounded in [0, 1) and monotone in IC025. Other bounded monotone maps of IC025 are equally defensible, and nothing in the data selects this one. The ROR rule remains selectable in `config/confidence.yaml` (`function: one_minus_inverse_ror_lower`), so that the two can be compared in the ablations of Phase 6. ROR and PRR remain stored on every `REPORTED_WITH` edge. Measured on the current graph, the switch leaves 449,125 FAERS edges with positive evidence strength (482,806 under the ROR rule): 33,699 ROR-significant edges, with a median of 5 reports, fall to zero, 18 edges whose ROR is undefined gain evidence, and the mean FAERS edge confidence falls from 0.138 to 0.118.

### Two flags for implausible co-listing in FAERS

Step 4.6 flags FAERS edges on terms whose counts force several drugs to be co-listed on a large share of the term's reports (`report_cluster_suspected`; rule and limitation in `config/report_cluster.yaml` and in limitation 6 of the Phase 3 entry). The rule requires at least three such drugs on a term, because with two it mostly selects ordinary two-drug regimens. Rather than leave the two-drug cases unmarked, they carry a separately named flag, `two_drug_cooccurrence`, so that the confidence model can weight the two cases differently: a multi-drug cluster suggests a report series in which no single drug can be blamed, whereas a two-drug co-listing is most often a regimen whose reaction belongs to the pair. The two flags never fall on the same term. On the current graph `report_cluster_suspected` marks 679 edges (47 terms, 189 drugs) and `two_drug_cooccurrence` marks 26 edges (13 terms, 7 drugs); none of the 26 is term-flagged, all have IC025 > 0, and none is among the 20 pairs with the highest IC025 or the highest ROR. Twelve of the 13 two-drug terms are tacrolimus with mycophenolate or sugammadex with rocuronium; the thirteenth, omeprazole with esomeprazole on *nephrogenic anaemia*, is not a regimen. The thresholds (at least 100 reports on the term, forced co-listing on at least 20% of them, at least three drugs for a cluster) are provisional. Neither flag changes any count, statistic or confidence value.

### Source weights stay provisional; sensitivity analysis instead of calibration

The source weights (DrugCentral 0.9, SIDER 0.8, FAERS 0.5), the flag penalties and the absence factors are not calibrated. Calibration would need a labelled set of true and false drug safety claims large enough to fit them, and fitting them to the Phase 6 evaluation set would leak that set into the method. Instead, each parameter is varied over a plausible range (`config/sensitivity.yaml`), one at a time and jointly, and the effect on the ranking of claims and on the ablation conclusions is measured (step 4.9). If the rankings are stable across the ranges, the exact values matter little and the provisional choice is defensible; where they are not stable, the instability is reported as a finding.

### Data-quality flags as multiplicative penalties

Each data-quality flag multiplies the edge confidence by its own factor, set in `config/confidence.yaml`: `term_flagged` 0.5, `report_cluster_suspected` 0.5, `two_drug_cooccurrence` 0.8, `combination_carryover` 0.5 and `indication_overlap` 0.5. An edge with several flags receives the product of their factors. The edge confidence is therefore

  c(e) = w<sub>source</sub> × evidence strength × recency × flag factor × absence factor,

with every factor stored as a separate edge property beside the product, and the flags applied recorded on the edge (`flag_rule`). A flag lowers the weight of an edge; it never removes the edge, so a flagged fact can still be retrieved and its flag shown. The penalty values are provisional and are among the parameters varied in the sensitivity analysis. With the current graph, penalties fall on 24,973 FAERS edges (11,294 of them with positive confidence; the rest already score 0) and on 755 DrugCentral contraindications.

### Absence evidence: weak, by design

A FAERS edge with enough reports and no disproportionality is evidence against an adverse reaction, and so is an exact zero (a drug and a reaction that never appear together in FAERS). Such evidence lowers the confidence of claims about the same drug–reaction pair from other sources, currently SIDER side-effect edges, by a configurable factor of 0.9. A FAERS edge counts as absence evidence when it has at least three reports (the minimum used for PRR and ROR; Evans et al. 2001) and an information component at or below 0, meaning the pair is reported no more often than expected. Edges with a positive information component but a lower bound at or below 0 are underpowered rather than absent, and they count neither way.

The factor is deliberately weak because absence of a signal in spontaneous reporting is much weaker evidence than its presence. Spontaneous reporting systems such as FAERS receive reports for a small and variable fraction of adverse events; a systematic review estimated median under-reporting at 94% (Hazell and Shakir 2006, *Drug Saf* 29:385–396). Under-reporting is heavier for well-known, mild or delayed reactions, and for reactions that resemble the treated disease. A missing or non-disproportionate report count is therefore compatible with a real effect that is simply not reported, whereas a strong disproportionality is hard to produce without some real association or a reporting artefact (which the flags address). The FAERS edges themselves are unchanged: their evidence strength is already 0 when the information component's lower bound is at or below 0.

On the current graph, 25,217 SIDER edges meet the FAERS criterion and 3,493 are exact zeros, so 28,710 of the 132,462 SIDER edges are lowered. For most exact zeros, a zero is also what chance alone predicts: the expected count *n*<sub>drug</sub> *n*<sub>reaction</sub>/*N* has a median of 0.55, and only 1,182 of the 3,493 pairs have an expected count of at least 1. A minimum expected count can be set in the configuration (`min_expected`, currently 0, so every zero counts). Each lowered edge records which rule applied (`absence_rule`) and the FAERS evidence behind it (`absence_ref`).

### Path scoring

The confidence of a path is the product of the confidences of its edges, and the score of a claim is the noisy-OR over its evidence groups, S = 1 − ∏(1 − C(p<sub>g</sub>)). Each group is represented by its shortest path, and the groups come from the de-duplication of step 4.3: paths whose evidence traces to the same source records form one group, because noisy-OR assumes independent evidence. Three families of claims are scored (`src/kg/scoring.py`):
- drug–drug interactions, through the enabled interaction shapes;
- drug–reaction claims, through SIDER and FAERS edges;
- drug–condition contraindications.

For every claim, the scorer returns the groups, their path confidences and the paths they collapse, so a score can be traced back to its evidence. Scoring exposed one further case of non-independent evidence. DrugCentral lists some contraindications under two concepts that normalise to the same condition, such as *Epilepsy* and *Seizure disorder*, for 36 drug–condition pairs. Noisy-OR would have raised these pairs from 0.881 to 0.986 on a single source's assertion. The evidence identity of DrugCentral contraindications is now the source and the node pair (`@endpoints` in `config/paths.yaml`), so such edges count once.

## Results

### Claim scores at the provisional parameters (step 4.8)

| Family | Claims with score > 0 | More than one evidence group | Median score | Maximum |
|---|---|---|---|---|
| Interaction (Drug–Drug) | 16,188 | 3,336 | 0.567 | 0.983 |
| Adverse reaction (Drug–Reaction) | 524,433 | 108,142 (SIDER and FAERS) | 0.270 | 0.695 |
| Contraindication (Drug–Condition) | 19,214 | 0 | 0.881 | 0.881 |

Without de-duplication, 5,711 interaction claims would score higher, by up to 0.183, and 36 contraindication claims by up to 0.247. Interaction scores take only 41 distinct values, because DrugCentral's risk levels are categorical. The top-ranked interaction is sildenafil–isosorbide (0.983, three evidence groups); the top drug–reaction claims combine a SIDER side effect with a strong FAERS signal (sodium oxybate–cataplexy 0.695, canagliflozin–genital fungal infection 0.695).

### Sensitivity analysis (step 4.9)

Eleven parameters were varied: three source weights, five flag penalties and two absence factors. The analysis used 70 one-at-a-time settings (seven points per range) and 300 joint settings drawn uniformly over all ranges, with a fixed seed; 8 draws were rejected because they placed a curated source at or below FAERS. For every setting, the edge confidences were recomputed and every claim re-scored. Rankings were compared with the baseline by Spearman correlation over claims with a positive score, and by the Jaccard overlap of the top-*k* sets, in which claims tied with the *k*-th score are included.

| Family | Spearman (min / 5th pct / median) | Jaccard top-20 (5th pct / median) | Jaccard top-100 (5th pct / median) | Jaccard top-1000 (5th pct / median) |
|---|---|---|---|---|
| Interaction | 0.937 / 0.953 / 0.991 | 0.441 / 0.643 | 0.133 / 0.982 | 0.681 / 0.996 |
| Adverse reaction | 0.778 / 0.799 / 0.971 | 1.000 / 1.000 | 0.980 / 1.000 | 0.525 / 0.631 |
| Contraindication | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |

*Joint settings (n = 300).*

One-at-a-time variation identifies which parameter drives each change:

- **Contraindications** are stable for every parameter. Their scores take two levels (flagged or not), so any penalty below 1 gives the same ranking. Only ignoring the `combination_carryover` flag (penalty 1.0) changes the top set (Jaccard 0.962); the Spearman correlation is not informative for a two-level score.
- **Drug–reaction claims**: the top 20 and top 100 are stable across all ranges. Each of the baseline top 20 stays within one rank of its baseline position in every joint setting, and the top-100 overlap never falls below 0.923. Below the top, the ranking depends on the relative weights of FAERS and SIDER. Varying the FAERS weight from 0.2 to 0.7 lowers the Spearman correlation to 0.787 and the top-1000 overlap to 0.455; varying the SIDER weight lowers them to 0.977 and 0.637. The relative weight decides whether a SIDER-only claim outranks a FAERS-only claim. The flag penalties have smaller effects (`term_flagged`: Spearman ≥ 0.982, top-20 overlap ≥ 0.905), and the absence factors smaller still (Spearman ≥ 0.994, top sets unchanged).
- **Interaction claims** use only DrugCentral edges, so only the DrugCentral weight matters. For weights from 0.7 to 0.9, the top-100 overlap is at least 0.907. Above about 0.93 the top of the ranking reorganises (top-100 overlap 0.362 at 0.95 and 0.090 at 1.0), because noisy-OR saturates as edge confidences approach 1. At the baseline weight of 0.9, the number of evidence groups decides the top: 100 of the 107 claims in the top-100 set have three or more groups. At 1.0, two strong groups outrank three to six weaker ones, and 103 of the 122 claims in the set have exactly two groups. The top-20 overlap is low throughout (5th percentile 0.441), because the top-20 set consists of a few large blocks of tied scores that move as blocks.

### Ablation conclusions under parameter variation

Each ablation was re-run at every one of the 371 settings. Its effect is the share of the top-100 set that changes (1 − Jaccard), together with the Spearman correlation between the ablated and the full ranking.

| Family | Ablation | Effect on top 100, baseline (range) | Spearman, baseline (range) |
|---|---|---|---|
| Interaction | best path only (no noisy-OR) | 0.937 (0.493–0.937) | 0.939 (0.885–0.956) |
| Interaction | no de-duplication | 0.027 (0.000–0.096) | 0.994 (0.931–0.999) |
| Adverse reaction | best path only (no noisy-OR) | 1.000 (0.987–1.000) | 0.959 (0.953–0.997) |
| Adverse reaction | ROR instead of IC025 for FAERS | 0.230 (0.214–0.230) | 0.905 (0.899–0.952) |
| Adverse reaction | no flag penalties | 0.095 (0.020–0.095) | 0.979 (0.951–1.000) |
| Adverse reaction | no absence evidence | 0.000 (0.000–0.000) | 0.998 (0.979–1.000) |
| Contraindication | no flag penalties | 0.039 (0.000–0.039) | (not defined: all scores tie) |
| Contraindication | no de-duplication | 0.000 (0.000–0.001) | 0.983 (0.378–0.983) |

The ordering of the ablations by effect is the same in all 371 settings for all three families. Multi-path combination by noisy-OR changes the top of both multi-evidence rankings the most. The choice of FAERS statistic comes next for drug–reaction claims, then the flags. Absence evidence never reaches the top 100 drug–reaction claims, because a claim at the top has a FAERS signal, which by construction excludes FAERS absence evidence for the same pair; its effect is confined to SIDER-only claims. These effects are measured as rank agreement without ground truth; the Phase 6 ablations on the gold question set will reuse the same harness with retrieval metrics.

### Interpretation

The provisional values are defensible where the conclusions of this work rest. The top of the drug–reaction ranking, the contraindication ranking and the ordering of every ablation do not depend on them within the ranges tested. Two dependencies are findings rather than noise. First, the ranking of drug–reaction claims below the top few hundred depends on the ratio of the FAERS and SIDER weights, so any result that uses deep drug–reaction rankings (for example Recall@1000) must report that ratio. Second, the top of the interaction ranking is governed by a trade-off between the number of evidence groups and their strength, and this trade-off turns over as edge confidences approach 1. The trade-off is also exposed to a modelling assumption: noisy-OR treats class-level assertions from one curated database as independent once their source rows differ, which may overstate the evidence for pairs that sit in many DrugCentral classes.
