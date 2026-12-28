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

### Evidence ranking enforced on the effective source weight

The evidence ranking of the project (FDA label > curated sources > FAERS signal) is a constraint on the parameters. It is checked on the value that actually enters c(e): the effective source weight w<sub>source</sub> × recency, not w<sub>source</sub> alone (`evidence_ranking` in `config/confidence.yaml`). `confidence.py` checks the configured values and `sensitivity.py` excludes parameter settings that break the ranking. The distinction matters because recency is source-dependent: every SIDER edge is 11.2 years old and sits on the recency floor of 0.5, while FAERS and DrugCentral edges are months old. With the provisional values, a SIDER edge therefore weighs 0.8 × 0.5 = 0.40 and a FAERS edge 0.5 × 0.989 = 0.49. The raw weights rank SIDER above FAERS, but the effective weights rank it below, for every SIDER edge. The provisional configuration thus breaks the ranking it was meant to encode. Until new baseline values are chosen, `confidence.py` logs this as a warning (`on_violation: warn`) instead of stopping.

The inversion was found only because the recency floor had been added to the parameter set of the sensitivity analysis. Until then, the floor was treated as a fixed modelling detail, and the ranking constraint in the analysis had been checking the raw source weights: it was checking the wrong quantity and passed every setting it should have rejected. Varying the floor showed that it acts as a second SIDER weight, which led to the effective weights. This is a methodological argument for varying every parameter of the confidence model, not only those expected to matter: a parameter left out of a sensitivity analysis cannot reveal that it interacts with a constraint, and the constraint itself can silently test the wrong quantity.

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

The evidence-strength values of TARGETS edges were not varied, because no scored claim uses them. Within each evidence-strength rule table, the sampled values were reassigned in their baseline order, so that, for example, *Critical* never exceeds *Contraindicated*.

The joint analysis drew settings uniformly over all ranges with a fixed seed and kept the first 300 that respect the evidence ranking on the effective source weights. 163 of the 463 draws (35%) were rejected. Under the earlier constraint on raw weights, only 7 of 307 draws had been rejected, and 102 of the 300 joint settings of that run break the effective ranking. Because the provisional baseline itself breaks the effective ranking, so do 159 of the 168 one-at-a-time settings, which vary one parameter around it. Only 9 one-at-a-time settings are admissible: three for the FAERS weight, three for the recency floor, two for the half-life and one for the SIDER weight. Every ranking is still compared with the baseline ranking, and the summaries below use admissible settings only. The one-at-a-time results quoted for individual parameters are diagnostics: they show how a parameter acts, around a baseline that is not itself admissible.

| Family | Spearman (min / 5th pct / median) | Jaccard top-20 (5th pct / median) | Jaccard top-100 (5th pct / median) | Jaccard top-1000 (5th pct / median) |
|---|---|---|---|---|
| Interaction | 0.914 / 0.953 / 0.991 | 0.908 / 0.991 | 0.908 / 0.991 | 0.866 / 0.993 |
| Adverse reaction | 0.769 / 0.782 / 0.875 | 1.000 / 1.000 | 0.980 / 1.000 | 0.596 / 0.596 |
| Contraindication | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |

*Admissible joint settings (n = 300).*

**Interaction claims.** With the per-source cap, the DrugCentral weight no longer reorganises the top of the ranking: across its whole range (0.7–1.0) the top-100 overlap stays at or above 0.908 (one-at-a-time diagnostic), where without the cap it fell to 0.090. The ranking depends on the DrugCentral risk-level values only when two levels become equal. Raising *Critical* to 1.0, the value of *Contraindicated*, merges the 1,858 *Critical* claims into the top tie (top-100 overlap 0.063). Lowering *Contraindicated* to 0.9, the value of *Critical* and *Avoid combination*, does the same (0.055). Values short of equality give overlaps of 0.91 to 1.00. In the admissible joint settings, where order is kept but levels can come close, the top-100 overlap fell below 0.5 in 1 setting of 300 and below 0.9 in 14, against 73 of 300 below 0.5 without the cap. The effective-ranking constraint does not change these results, because interaction claims use DrugCentral edges only and DrugCentral sits far above FAERS (0.88 against 0.49).

**Drug–reaction claims.** The top of the ranking is more stable than in the unconstrained run. Across the admissible joint settings, no top-20 claim moves more than one rank, and the top-100 overlap falls below 0.9 in 4 settings (5th percentile 0.980), against 15 settings (5th percentile 0.904) without the effective constraint. The settings removed were the ones in which recency and the source weights made SIDER evidence count for least, the same inversion that the provisional baseline has. In the 4 settings that remain, the effective SIDER weight is high relative to FAERS, so strong SIDER claims rise into the top 100.

Below the top, the agreement with the baseline is lower than before: the Spearman median falls from 0.934 to 0.875, and the top-1000 overlap has a median of 0.596. This reflects the position of the baseline, not added instability. In every admissible setting the effective SIDER weight exceeds the FAERS weight (ratio 1.00 to 4.12, median 1.42), whereas at the baseline it is 0.81. Every admissible setting therefore sits on the other side of the ranking boundary from the baseline, and the deep ranking, which is ordered by this ratio, differs systematically from it. The one-at-a-time diagnostics show the mechanism. The recency floor acts as a second SIDER weight, because every SIDER edge sits on it: raising the floor from 0.5 to 0.9 lowers the Spearman correlation to 0.859 and the top-1000 overlap to 0.596, while floors below 0.5 change almost nothing, because the decay value of 0.46 applies instead. The FAERS weight, the SIDER weight, the half-life and the SIDER frequency-rule values act through the same ratio.

**Absence evidence and flags.** In the one-at-a-time diagnostics, the exact-zero threshold has no measurable effect on any ranking (Spearman ≥ 0.9999), because only 204 to 1,182 SIDER edges are affected across its range. The absence factors and the two-drug and contraindication flags have small effects (drug–reaction Spearman ≥ 0.994). `term_flagged` and `report_cluster_suspected` replace at most one of the top 20 drug–reaction claims (top-20 overlap ≥ 0.905). Contraindications are unaffected by every parameter except ignoring the `combination_carryover` flag (top-100 overlap 0.962), and they are identical to the baseline in every admissible joint setting.

### Ablation conclusions under parameter variation

Each ablation was re-run at every setting. Its effect is the share of the top-100 set that changes (1 − Jaccard), together with the Spearman correlation between the ablated and the full ranking. Ranges are taken over the 309 admissible settings (300 joint, 9 one-at-a-time); the baseline values are those of the provisional configuration.

| Family | Ablation | Effect on top 100, baseline (range) | Spearman, baseline (range) |
|---|---|---|---|
| Interaction | no per-source cap | 0.981 (0.130–0.984) | 0.982 (0.919–0.995) |
| Interaction | best path only (no noisy-OR) | 0.937 (0.372–0.968) | 0.963 (0.936–0.974) |
| Interaction | no de-duplication | 0.092 (0.000–0.977) | 1.000 (0.999–1.000) |
| Adverse reaction | best path only (no noisy-OR) | 1.000 (0.987–1.000) | 0.959 (0.958–0.999) |
| Adverse reaction | ROR instead of IC025 for FAERS | 0.230 (0.230–0.400) | 0.905 (0.908–0.953) |
| Adverse reaction | no flag penalties | 0.095 (0.039–0.113) | 0.979 (0.958–1.000) |
| Adverse reaction | no absence evidence | 0.000 (0.000–0.000) | 0.998 (0.979–1.000) |
| Contraindication | no flag penalties | 0.039 (0.039–0.039) | (not defined: all scores tie) |
| Contraindication | no de-duplication | 0.000 (0.000–0.000) | 1.000 (1.000–1.000) |

The ordering of the ablations by effect is the same in all 309 admissible settings for drug–reaction claims and contraindications. For interactions it is the same in 275 of 309 (89%). In 33 of the other 34, the two largest effects (the per-source cap and noisy-OR) swap places; in the remaining one, de-duplication moves to the top. For interaction claims, the top-100 effect of an ablation can swing widely (de-duplication: 0.000 to 0.977), because the top set is one block of tied scores. A small score difference that splits or merges the block replaces most of the set, while the Spearman correlation hardly moves (de-duplication: ≥ 0.999). With the cap in place, de-duplication matters little for interactions: the cap already limits a source's repeated rows to its strongest assertion. Absence evidence never reaches the top 100 drug–reaction claims, because a claim at the top has a FAERS signal, which by construction excludes FAERS absence evidence for the same pair. These effects are measured as rank agreement without ground truth; the Phase 6 ablations on the gold question set will reuse the same harness with retrieval metrics.

### Changes across the three sensitivity runs

1. **First run** (11 parameters, 371 settings, no per-source cap, all exact zeros counted, ranking checked on raw weights). The interaction top 100 was unstable under the DrugCentral weight: top-100 overlap 5th percentile 0.133, and 73 of 300 joint settings below 0.5. The cause was noisy-OR saturating over many class rows from one source.
2. **Second run** (24 parameters, 469 settings, per-source cap, exact zeros with *E* ≥ 3, raw-weight constraint). The cap removed the interaction instability (5th percentile 0.906; 1 setting below 0.5). Adding the recency terms and the evidence-strength values widened the drug–reaction results (Spearman median 0.934; top-100 overlap 5th percentile 0.904) and exposed the SIDER–FAERS inversion.
3. **Third run** (as the second, with the ranking constraint on effective weights). 163 of 463 joint draws and 159 of 168 one-at-a-time settings are excluded, including the baseline. The interaction results and the ablation conclusions are unchanged: the interaction ablation order holds in 89% of admissible settings, against 93% before. The drug–reaction top becomes more stable (top-100 overlap 5th percentile 0.980; top-20 moves at most one rank), and the lower deep agreement with the baseline (Spearman median 0.875) reflects the baseline lying outside the admissible region.

### Interpretation

Within the admissible region (parameter settings that respect the evidence ranking on effective weights), the following do not depend on the exact parameter values:
- the top of the drug–reaction ranking (top 20 within one rank; top-100 overlap at least 0.980 in 95% of settings);
- the contraindication ranking;
- the top of the interaction ranking, as long as DrugCentral's risk levels keep distinct values;
- the ordering of the drug–reaction and contraindication ablations in every admissible setting, and of the interaction ablations in 89% of them, the exceptions being a swap of the two largest effects.

Three points are findings rather than noise:
- **The provisional baseline lies outside the admissible region.** After recency, SIDER edges weigh less than FAERS edges (0.40 against 0.49), contrary to the intended evidence ranking. A baseline inside the region needs, for example, a recency floor of at least 0.62 (0.8 × 0.62 = 0.496), a SIDER weight of at least 0.99, or a FAERS weight of at most 0.40. Which one to use is an open decision. Until it is made, the one-at-a-time analysis is centred on an inadmissible point and serves only as a diagnostic.
- **Deep drug–reaction rankings depend on the effective SIDER-to-FAERS weight ratio.** Any result that uses them (for example Recall@1000) must report the source weights and recency parameters.
- **The interaction ranking is categorical.** It is ordered by DrugCentral's risk levels, and its top-k sets are blocks of tied claims, so top-k metrics on interactions should be reported with ties made explicit.
