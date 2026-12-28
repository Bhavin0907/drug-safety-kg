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

A FAERS edge with enough reports and no disproportionality is evidence against an adverse reaction, and so is an exact zero (a drug and a reaction that never appear together in FAERS). Such evidence lowers the confidence of claims about the same drug–reaction pair from other sources, currently SIDER side-effect edges, by a configurable factor of 0.9. The rule distinguishes two situations that both give a FAERS edge an evidence strength of 0:

- **IC ≤ 0 (with at least three reports):** the pair is reported no more often than expected. This is absence evidence, and it lowers the other sources' claims about the pair.
- **IC > 0 but IC025 ≤ 0:** the pair is reported more often than expected, but there are too few reports to tell whether the excess is real. This is not absence evidence, and it counts neither way.

Only the first counts as absence evidence. The minimum of three reports is the one used for PRR and ROR (Evans et al. 2001).

The factor is deliberately weak because absence of a signal in spontaneous reporting is much weaker evidence than its presence. Spontaneous reporting systems such as FAERS receive reports for a small and variable fraction of adverse events; a systematic review estimated median under-reporting at 94% (Hazell and Shakir 2006, *Drug Saf* 29:385–396). Under-reporting is heavier for well-known, mild or delayed reactions, and for reactions that resemble the treated disease. A missing or non-disproportionate report count is therefore compatible with a real effect that is simply not reported, whereas a strong disproportionality is hard to produce without some real association or a reporting artefact (which the flags address). The FAERS edges themselves are unchanged: their evidence strength is already 0 when the information component's lower bound is at or below 0.

An exact zero counts only when a zero is informative. If the pair were reported at its expected rate *E* = *n*<sub>drug</sub> *n*<sub>reaction</sub>/*N*, a Poisson count would be zero with probability e<sup>−*E*</sup>. This falls to 5% only when *E* ≥ ln 20 ≈ 3.0, so exact zeros count as absence evidence only when *E* ≥ 3 (`min_expected`). For most zeros, a zero is what chance alone predicts: the median expected count of the 3,493 zeros is 0.55, and 413 reach the threshold. The threshold is varied from 1 to 5 in the sensitivity analysis. On the current graph, 25,217 SIDER edges meet the FAERS criterion and 413 are informative exact zeros, so 25,630 of the 132,462 SIDER edges are lowered. Each lowered edge records which rule applied (`absence_rule`) and the FAERS evidence behind it (`absence_ref`).

### Path scoring

The confidence of a path is the product of the confidences of its edges, and the score of a claim is the noisy-OR over its evidence groups, S = 1 − ∏(1 − C(p<sub>g</sub>)). Each group is represented by its shortest path, and the groups come from the de-duplication of step 4.3: paths whose evidence traces to the same source records form one group, because noisy-OR assumes independent evidence. Three families of claims are scored (`src/kg/scoring.py`):
- drug–drug interactions, through the enabled interaction shapes;
- drug–reaction claims, through SIDER and FAERS edges;
- drug–condition contraindications.

For every claim, the scorer returns the groups, their path confidences and the paths they collapse, so a score can be traced back to its evidence. Scoring exposed one further case of non-independent evidence. DrugCentral lists some contraindications under two concepts that normalise to the same condition, such as *Epilepsy* and *Seizure disorder*, for 36 drug–condition pairs. Noisy-OR would have raised these pairs from 0.881 to 0.986 on a single source's assertion. The evidence identity of DrugCentral contraindications is now the source and the node pair (`@endpoints` in `config/paths.yaml`), so such edges count once.

### Per-source cap

De-duplication removes copies of the same source row, but it does not stop one source from being counted many times through different rows. DrugCentral asserts many interactions at class level, and a drug pair that falls under several interacting class pairs collects one evidence group per class row. Under plain noisy-OR, these groups pushed scores above what any single DrugCentral assertion supports: sildenafil–isosorbide reached 0.983 from three DrugCentral groups, while a direct DrugCentral edge contributes at most 0.881. Class membership should not multiply one curator's assertion, because rows for a drug's many classes are one database's view, not independent evidence.

Each source's contribution to a claim is therefore capped (`config/scoring.yaml`). The groups of one source s combine by noisy-OR, and the result is capped at the confidence of s's strongest assertion edge for the claim:

  A<sub>s</sub> = min(1 − ∏<sub>g ∈ s</sub>(1 − C(p<sub>g</sub>)), max<sub>g ∈ s</sub> c(e<sub>g</sub>)),  S = 1 − ∏<sub>s</sub>(1 − A<sub>s</sub>),

where e<sub>g</sub> is the assertion edge of group g: the interaction edge of a class-mediated path, or the edge itself for a direct path. The cap is what a direct edge carrying that assertion would contribute, since membership edges are not part of it. Several class rows can still lift a class-only claim towards that level, but never above it. Evidence from different sources still combines by noisy-OR. Only interaction claims have several groups from one source, so only they are affected: 3,111 of 16,188 claims are lowered, by up to 0.436.

The change at the top of the interaction ranking is almost total. The top-100 sets with and without the cap (ties included; 108 and 107 claims) share 4 claims (Jaccard 4/211 = 0.019), all MAOI–ephedrine pairs. Without the cap, the top 107 were pairs with the most evidence groups: 100 had three to six groups, led by sildenafil–isosorbide, amiodarone–saquinavir and saquinavir–quinidine. With the cap, the top is 108 claims tied at 0.881, combinations of a monoamine oxidase inhibitor with an SSRI, SNRI, tricyclic antidepressant or indirectly acting sympathomimetic. DrugCentral marks these classes as *Contraindicated* with each other, the strongest risk level in the data, which only 9 class-level rows carry. The former leaders fall to their single strongest assertion (*Critical*, 0.793, rank 120). The interaction ranking now follows the strength of the source's assertion, not the number of classes a pair shares.

## Results

All results below use confidence configuration `provisional-2026-12-28.3` (exact zeros need *E* ≥ 3) and scoring configuration `scoring-2026-12-28` (per-source cap on).

### Claim scores at the provisional parameters (step 4.8)

| Family | Claims with score > 0 | More than one evidence group | Noisy-OR above best path | Median score | Maximum |
|---|---|---|---|---|---|
| Interaction (Drug–Drug) | 16,188 | 3,336 | 1,496 | 0.440 | 0.881 |
| Adverse reaction (Drug–Reaction) | 524,433 | 108,142 (SIDER and FAERS) | 57,154 | 0.270 | 0.695 |
| Contraindication (Drug–Condition) | 19,214 | 0 | 0 | 0.881 | 0.881 |

Interaction scores take few distinct values, because DrugCentral's risk levels are categorical. 7,749 claims score 0.342 (a single class-mediated *Significant* path) and 1,858 score 0.793 (a direct *Critical* assertion). The top 108, tied at 0.881, are the class-level *Contraindicated* MAOI combinations described above. The top drug–reaction claims combine a SIDER side effect with a strong FAERS signal (sodium oxybate–cataplexy 0.695, canagliflozin–genital fungal infection 0.695).

### Sensitivity analysis (step 4.9)

Twenty-four parameters were varied, over the ranges given in `config/sensitivity.yaml`:
- the three source weights;
- the five flag penalties;
- the two absence factors and the exact-zero threshold (*E* from 1 to 5);
- the five DrugCentral risk-level values, the five SIDER frequency-rule values and the default evidence strength (each about ±0.1);
- the recency half-life (5–20 years) and floor (0.2–0.9).

The evidence-strength values of TARGETS edges were not varied, because no scored claim uses them. The analysis ran 168 one-at-a-time settings (seven points per range) and 300 joint settings drawn uniformly with a fixed seed. Joint draws were rejected when a curated source weight fell at or below the FAERS weight (7 rejections). Within each evidence-strength rule table, the sampled values were reassigned in their baseline order, so that, for example, *Critical* never exceeds *Contraindicated*.

| Family | Spearman (min / 5th pct / median) | Jaccard top-20 (5th pct / median) | Jaccard top-100 (5th pct / median) | Jaccard top-1000 (5th pct / median) |
|---|---|---|---|---|
| Interaction | 0.914 / 0.953 / 0.991 | 0.906 / 0.991 | 0.906 / 0.991 | 0.864 / 0.993 |
| Adverse reaction | 0.769 / 0.784 / 0.934 | 1.000 / 1.000 | 0.904 / 1.000 | 0.426 / 0.603 |
| Contraindication | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |

*Joint settings (n = 300).*

**Interaction claims.** With the per-source cap, the DrugCentral weight no longer reorganises the top of the ranking: across its whole range (0.7–1.0) the top-100 overlap stays at or above 0.908, where without the cap it fell to 0.090. The ranking now depends on the DrugCentral risk-level values, and only at one point: when two levels become equal. Raising *Critical* to 1.0, the value of *Contraindicated*, merges the 1,858 *Critical* claims into the top tie (top-100 overlap 0.063). Lowering *Contraindicated* to 0.9, the value of *Critical* and *Avoid combination*, does the same (0.055). Any strictly ordered set of values within the ranges keeps the top set; one-at-a-time values short of equality give overlaps of 0.91 to 1.00. In the joint settings, where order is kept but levels can come close, the top-100 overlap fell below 0.5 in 1 setting of 300 (below 0.9 in 15), against 73 of 300 without the cap. The default evidence strength (the IN_CLASS membership edges) and the recency half-life change the ranking only slightly (Spearman ≥ 0.954; top-100 overlap ≥ 0.991).

**Drug–reaction claims.** The top 20 are stable: across the joint settings, no top-20 claim moves more than six ranks, and the first four never move. The depth of the ranking depends on the balance between SIDER and FAERS, which is set jointly by the SIDER weight, the FAERS weight and the recency terms. Since every SIDER edge is 11.2 years old, the recency floor acts as a second SIDER weight. Raising the floor from 0.5 to 0.9 lowers the Spearman correlation to 0.859 and the top-1000 overlap to 0.596, while floors below 0.5 change almost nothing (Spearman ≥ 0.996), because the decay value of 0.46 then applies instead. The recency half-life (top-1000 overlap ≥ 0.603) and the SIDER frequency-rule values (≥ 0.576) act through the same balance. The top-100 overlap falls below 0.9 in 15 joint settings. All of them combine a short half-life or a low floor with a SIDER weight that is low relative to FAERS, so that SIDER evidence counts for little. The effective ratio of a SIDER edge's weight to a FAERS edge's weight, w<sub>source</sub> × recency, explains most of the remaining variation. Most joint settings have a ratio above the baseline value of 0.81, and across them, rank agreement with the baseline falls as the ratio grows (Spearman correlation between the ratio and the agreement −0.88).

This ratio exposes a property of the provisional values. At the baseline it is already 0.81 (SIDER 0.8 × 0.5 = 0.40, against FAERS 0.5 × 0.989 = 0.49): after recency, a curated SIDER edge weighs less than a FAERS edge, although the source weights alone rank SIDER above FAERS. The recency floor therefore reverses the evidence ranking of CLAUDE.md for every SIDER edge, and the ranking constraint in the sensitivity analysis, which acts on source weights only, does not prevent it; 102 of the 300 joint settings have an effective SIDER weight below the FAERS weight.

**Absence evidence and flags.** The exact-zero threshold has no measurable effect on any ranking (Spearman ≥ 0.9999), because only 204 to 1,182 SIDER edges are affected across its range. The absence factors and the two-drug and contraindication flags have small effects (drug–reaction Spearman ≥ 0.994). `term_flagged` and `report_cluster_suspected` replace at most one of the top 20 drug–reaction claims (top-20 overlap ≥ 0.905). Contraindications are unaffected by every parameter except ignoring the `combination_carryover` flag (top-100 overlap 0.962).

### Ablation conclusions under parameter variation

Each ablation was re-run at every one of the 469 settings. Its effect is the share of the top-100 set that changes (1 − Jaccard), together with the Spearman correlation between the ablated and the full ranking.

| Family | Ablation | Effect on top 100, baseline (range) | Spearman, baseline (range) |
|---|---|---|---|
| Interaction | no per-source cap | 0.981 (0.202–0.984) | 0.982 (0.929–0.995) |
| Interaction | best path only (no noisy-OR) | 0.937 (0.001–0.968) | 0.963 (0.936–0.974) |
| Interaction | no de-duplication | 0.092 (0.000–0.977) | 1.000 (0.999–1.000) |
| Adverse reaction | best path only (no noisy-OR) | 1.000 (0.969–1.000) | 0.959 (0.954–0.999) |
| Adverse reaction | ROR instead of IC025 for FAERS | 0.230 (0.230–0.413) | 0.905 (0.899–0.953) |
| Adverse reaction | no flag penalties | 0.095 (0.020–0.131) | 0.979 (0.953–1.000) |
| Adverse reaction | no absence evidence | 0.000 (0.000–0.000) | 0.998 (0.979–1.000) |
| Contraindication | no flag penalties | 0.039 (0.000–0.039) | (not defined: all scores tie) |
| Contraindication | no de-duplication | 0.000 (0.000–0.000) | 1.000 (1.000–1.000) |

The ordering of the ablations by effect is the same in all 469 settings for drug–reaction claims and contraindications. For interactions it is the same in 436 of 469. In 31 of the other 33, the two largest effects (the per-source cap and noisy-OR) swap places; in the remaining two, de-duplication moves up the order. For interaction claims, the top-100 effect of an ablation can swing widely (de-duplication: 0.000 to 0.977), because the top set is one block of tied scores. A small score difference that splits or merges the block replaces most of the set, while the Spearman correlation hardly moves (de-duplication: ≥ 0.999). With the cap in place, de-duplication matters little for interactions: the cap already limits a source's repeated rows to its strongest assertion. Absence evidence never reaches the top 100 drug–reaction claims, because a claim at the top has a FAERS signal, which by construction excludes FAERS absence evidence for the same pair. These effects are measured as rank agreement without ground truth; the Phase 6 ablations on the gold question set will reuse the same harness with retrieval metrics.

### Changes from the first sensitivity run

The first run (11 parameters, 371 settings, no per-source cap, all exact zeros counted) found the interaction top 100 unstable under the DrugCentral weight: top-100 overlap 5th percentile 0.133, and 73 of 300 joint settings below 0.5. That instability came from noisy-OR saturating over many class rows from one source. The per-source cap removes it (5th percentile 0.906; 1 setting of 300 below 0.5). Adding the recency terms and the evidence-strength values widened the drug–reaction results (Spearman median 0.971 → 0.934; top-100 overlap 5th percentile 0.980 → 0.904). This reflects the larger parameter space, mainly the recency floor, not a change in the method.

### Interpretation

The provisional values are defensible where the conclusions of this work rest. Within the ranges tested, the following do not depend on them:
- the top of the drug–reaction ranking;
- the contraindication ranking;
- the top of the interaction ranking, as long as DrugCentral's risk levels keep distinct values;
- the ordering of the drug–reaction and contraindication ablations, and the ordering of the interaction ablations in 436 of 469 settings.

Two dependencies are findings rather than noise:
- **Deep drug–reaction rankings depend on the effective SIDER-to-FAERS weight ratio.** Any result that uses them (for example Recall@1000) must report the source weights and recency parameters. At the provisional values, the recency floor already places SIDER edges below FAERS edges, contrary to the intended evidence ranking. Either the floor or the SIDER weight should be revisited, or the ranking should be enforced on w<sub>source</sub> × recency rather than on w<sub>source</sub> alone.
- **The interaction ranking is categorical.** It is ordered by DrugCentral's risk levels, and its top-k sets are blocks of tied claims, so top-k metrics on interactions should be reported with ties made explicit.
