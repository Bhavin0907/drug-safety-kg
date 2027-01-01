# Phase 4: Uncertainty Propagation (complete)

Phase 4 is complete at confidence configuration `provisional-2026-12-28.4` and scoring configuration `scoring-2026-12-28` (2026-12-29). The design decisions below were recorded as they were made, so that the reasons are captured at the time; the results that follow use the final configurations.

## Design decisions

### Interaction reasoning shapes: class analogy and shared target excluded

Path enumeration (step 4.4) admits only paths whose shape is listed in `config/paths.yaml`. Two shapes are enabled: the direct `INTERACTS_WITH` edge, and the class-mediated path Drug → DrugClass — DrugClass ← Drug (three edges), in which the source itself asserts the interaction between the two classes. Two further shapes were considered and excluded:

- **Class analogy** (Drug A shares a class with drug X, and X interacts with drug B; four edges).
- **Shared target** (Drugs A and B both act at the same target, such as a cytochrome P450 enzyme; two edges).

Class membership and shared targets predict an interaction only when they are the mechanism of that interaction, for example when both drugs are substrates of CYP3A4 and one of them inhibits it. The path does not establish this. A shared class such as *Anti-Bacterial Agents* says nothing about whether two of its members interact with a third drug, and the DrugCentral target records behind `TARGETS` are binding or activity measurements that do not record whether a drug is a substrate, an inhibitor or an inducer of the enzyme. The class-mediated shape is different in kind: its middle edge is a source assertion that the two classes interact, so the path carries an interaction claim, whereas the excluded shapes would manufacture one. The volume they would add is not small; for warfarin and rifapentine, the two enabled shapes give one path, and class analogy alone would add 89. Both shapes remain in the configuration file, disabled, so the decision is visible and can be revisited as an ablation.

### Drug-to-class shape (added 2027-01-01, before any Phase 6 gold question existed)

FDA-label relations loaded in Phase 2 step 2.8 include 2,406 interaction edges from a drug to a DrugClass ("strong CYP3A4 inhibitors", "NSAIDs"). No enabled shape traversed them. A third shape was therefore added (`config/paths.yaml`, paths .3): Drug A —INTERACTS_WITH— DrugClass ←IN_CLASS— Drug B, two edges, run in both orientations. It is of the same kind as the class-mediated shape: the source asserts the interaction at class level, and the path carries that assertion to each member; class membership comes from DrugCentral IN_CLASS edges. Class analogy and shared target remain excluded.

**Timing.** The shape was added on 2027-01-01 after the Phase 6 plan was approved and before any gold question was drawn or written (commit `1b8a802` precedes the sentence draw, `634b72c`). Multi-step label questions about classes would otherwise have been missed by the graph for structural reasons, and adding the shape after scoring them would have been tuning on the test set.

**Effect.** Graph-wide the shape adds 51,568 paths (24,762 and 26,806 in the two orientations). On the full graph, interaction claims rise from 20,112 to 57,374; the 37,262 new claims are supported only through this shape, 4,033 existing claims score higher, and none is lost or lowered. Adverse-reaction and contraindication claims are unchanged, and the pre-label claim table is identical to before (it holds no label edges). No claim reaches 1.0 (largest 0.99405). A claim resting on one definite label class statement scores 0.95 × 0.881 = 0.837 (the label edge times the DrugCentral membership edge), which is also the median of the new claims. This places class-level label inferences above many direct DrugCentral interaction claims (for example 0.617 at risk level "significant"). It follows from the propagation rule rather than from a choice made for this shape; whether an inference through class membership should rank above a direct curated assertion is recorded as an open question.

**Checks after the change.** The Phase 5 graph retriever re-scores all 174 of its development-question claims to the new table, the context packages are deterministic with no problems, and the test suite passes (24 tests). On the 34 development questions, 12 claims move from `text_only` to `graph_and_text` (10 before the shape).

**Sensitivity (sensitivity .6, confidence .6, paths .3).** No admissible setting gives an edge or a claim at 1.0. Adverse-reaction and contraindication conclusions are unchanged (ablation order in 482 of 482 settings). For interactions, the ablation order holds in 227 of 482 settings (432 with paths .2). The baseline order is now per-source cap, best path only, de-duplication, and the two largest effects are nearly equal (1 − Jaccard@100 of 0.921 and 0.883 at baseline). In 457 of the 482 settings these two stay first and second, and only their order changes; no single parameter drives the swap (largest correlation with it, 0.17 in absolute value, for the DrugCentral weight). The conclusion that both the cap and noisy-OR aggregation change the interaction ranking substantially holds; which of the two matters more does not.

### Inference penalty on class-inference paths (decision 2027-01-01, before the gold questions were written)

With the drug-to-class shape, a member drug reached through one definite label class statement scored 0.95 × 0.881 = 0.837, above a direct DrugCentral interaction at risk level "significant" (0.9 × 0.7 × 0.979 = 0.617). Class membership is strong evidence when the class is the interaction mechanism ("strong CYP3A4 inhibitors") and weak when it is a therapeutic grouping ("analgesics"), and the path cannot distinguish the two. This is the reasoning that kept the class-analogy shape disabled. A direct assertion about two named drugs is stronger evidence than an inference that covers every member of a class.

A penalty factor was therefore added to the path confidence of every interaction path that reaches a drug through a real class: the enabled inference shapes, class-mediated and drug-to-class. Membership of a single-drug class is an identity link and is not penalised. The factor is 0.7 (`config/confidence.yaml`, `inference_penalty`, confidence `.7`). It acts on paths, not on edges, so no stored c(e) changes. It puts a single-sentence class inference at 0.95 × 0.881 × 0.7 = 0.586, below the direct "significant" value. The condition holds for any factor below the threshold f\* = 0.70 / 0.95 = 0.737 (named below). The factor is varied over [0.5, 0.9] in the sensitivity analysis (sensitivity .7).

A penalty was preferred to a cap on class size. A cap discards real evidence about large classes. The penalty states something true of every inferred claim: it rests on membership, which may or may not be the mechanism.

**Claims.** Scores only fall, and no claim is added or removed. On the full graph 49,290 of the 57,374 interaction claims score lower; on the pre-label graph 10,533 of 16,188 (DrugCentral class-level rows are class inferences too). Adverse reactions and contraindications are unchanged.

| Interaction claims, full graph | p10 | p25 | Median | p75 | p90 | p99 | Largest (claims) | Top-100 set with ties |
|---|---|---|---|---|---|---|---|---|
| Before the penalty | 0.418 | | 0.837 | | 0.950 | | 0.99405 (21) | 612 |
| With the penalty | 0.293 | 0.469 | 0.586 | 0.685 | 0.909 | 0.981 | 0.99405 (17) | 479 |

By support, on the full graph:

| Support | Claims | Median | Largest |
|---|---|---|---|
| Direct edges only | 2,309 | 0.950 | 0.950 |
| Class-mediated DrugCentral paths only | 7,517 | 0.239 | 0.670 |
| Label drug-to-class paths only | 37,262 | 0.586 | 0.950 |

The largest tie blocks are 18,501 claims at 0.586 (one definite label class statement) and 13,390 at 0.469 (one possible-certainty statement). Single-sentence class inferences now sit below the direct "significant" value, as intended.

Several class statements about the same pair still combine by noisy-OR, up to the per-source cap. The cap is the confidence of the unpenalised label assertion edge, 0.95. So 4,812 claims supported only by class inference score above 0.617, with two to six statements each (median two). A typical case is ibuprofen–naproxen, where labels on both sides warn about "other NSAIDs". Of these, 96 reach the cap of 0.95. This is the intended combination of independent evidence (Novelty 2). The condition the penalty was set for concerns a single statement.

**Sensitivity (sensitivity .7; both configurations drew the same 300 joint settings, 489 admissible each).** No setting gives an edge or a claim at 1.0. The interaction ablation order holds in 394 of 489 settings on the full graph (81%). It held in 227 of 482 with the drug-to-class shape and no penalty, and in 432 of 482 before the shape. On the pre-label graph it holds in 439 of 489 (90%). The full-graph baseline order is again best-path-only, per-source cap, de-duplication (effects 0.889, 0.870, 0.072). Adverse-reaction and contraindication orders hold in all 489 settings in both configurations.

Varied alone, the penalty leaves the full-graph ranking almost unchanged up to 0.70 (Spearman ≥ 0.991, top-20 overlap ≥ 0.981). At 0.767 and above the top-20 overlap drops to 0.035 while Spearman stays at 0.969. The grid points 0.70 and 0.77 bracket two different thresholds. Both were located on a 0.001 grid with all other parameters at baseline (`src/kg/inference_threshold.py`, output `data/processed/kg/inference_threshold.json`). This was done on 2027-01-01, before any Phase 6 gold question existed.

*The threshold f\* = 0.737 for the inference penalty.* This is the point the penalty was set against. Let m = w_DrugCentral × recency_DrugCentral = 0.881, the confidence of a DrugCentral class-membership edge. A claim resting on one definite label class statement scores 0.95 × m × f. A direct DrugCentral interaction at risk level "significant" scores m × 0.7. The DrugCentral weight and recency cancel, so the two are equal at f\* = 0.70 / 0.95 = 0.7368, whatever value either parameter takes. Above f\*, the block of 18,501 single-statement drug-to-class claims moves as a whole above the 1,804 claims fixed at the "significant" value; below it, the block sits beneath them. Measured over all interaction claims, Spearman against the baseline falls from 0.999 to 0.975 between f = 0.736 and 0.737, and all 18,501 crossing claims are single-group drug-to-class claims. The crossing barely reaches the top of the ranking: it adds one claim to the top-20 set with ties (itraconazole–fentanyl), giving top-20 overlap 0.988. The baseline 0.7 lies below f\*, and the sensitivity range [0.5, 0.9] straddles it. As with s\* in Phase 2, f\* is a stated property of the configuration. One label class statement ranks below a direct curated "significant" interaction only while the penalty lies below the ratio of the "significant" strength to the label weight. Any recalibration of the penalty, the label weight or the DrugCentral risk-level strengths must say on which side of f\* it falls.

*The threshold f\*\* ≈ 0.762 is where the top-20 collapse happens.* The top-20 collapse is not the f\* crossing. At the baseline, the top 20 with ties consists of the 17 claims at 0.99405 and the whole tie block at 0.98964: a definite label edge plus a DrugCentral "avoid combination" or "critical" edge (0.9 × m = 0.793). The block has 462 claims at the baseline, and the set holds 479. Because the 20th position falls inside this block, the set shrinks to 20 as soon as three claims score above it. Three claims do so at f\*\*: tranylcypromine–desvenlafaxine, vortioxetine–isocarboxazid and fluvoxamine–isocarboxazid. Each has:

- a DrugCentral "avoid combination" or "critical" edge (0.793);
- a DrugCentral class-mediated path, which raises the DrugCentral cap to m;
- a direct label edge of lower certainty (0.95 × 0.8 = 0.76);
- one definite label class statement.

Their score, 1 − (1 − 0.76)(1 − 0.95 m f)(1 − m), equals the tie value 1 − (1 − 0.95)(1 − 0.9 m) at f\*\* = [1 − 0.05 (1 − 0.9 m) / (0.24 (1 − m))] / (0.95 m) = 0.7619.

Measured between f = 0.761 and 0.762:

| Measure | f = 0.761 | f = 0.762 |
|---|---|---|
| Claims entering the top 20 | | 3 |
| Claims leaving the top 20 | | 518 |
| Top-20 set size | 535 | 20 |
| Top-20 overlap with baseline | | 0.035 |
| Score of the three claims | | 0.9896441 (tie value 0.9896407) |
| Spearman against baseline | 0.975 | 0.975 |

The three claims clear the tie value by 3.4 × 10⁻⁶. The top-100 overlap moves only from 0.895 to 0.890, because the top-100 boundary still falls inside the block. Its earlier decline from 1.0 reflects claims joining the 0.98964 block at f = 0.717 (5), 0.737 (1), 0.747 (37) and 0.755 (13). f\*\* is therefore an effect of measuring top-k sets with ties, not a change in the evidence ordering. No claim's score falls, and 518 claims leave the set only because its boundary moves just above their shared value. For this parameter, top-20 overlap is not a reliable indicator of a qualitative change. Spearman locates the change, at f\*.

On the pre-label graph neither threshold exists: it has no label edges, so no label class statement and no 0.98964 block. Over [0.5, 0.9] the top-20 set changes once, by one entering claim at f = 0.829 (overlap 0.991).

### FAERS evidence strength from IC025

Since step 4.5 the evidence-strength component of a FAERS edge's confidence is computed from the lower 95% bound of the Bayesian information component, IC025, rather than from the lower 95% bound of the reporting odds ratio. The transform is

  evidence_strength = 1 − 2^(−IC025) when IC025 > 0, and 0 otherwise.

This transform is a design choice, not a derivation. It was chosen because it applies the earlier ROR rule, 1 − 1/L for a lower bound L > 1, to the shrunk ratio 2^IC025, so that the two rules differ only in the disproportionality estimate and not in the mapping, and it is bounded in [0, 1) and monotone in IC025. Other bounded monotone maps of IC025 are equally defensible, and nothing in the data selects this one. The ROR rule remains selectable in `config/confidence.yaml` (`function: one_minus_inverse_ror_lower`), so that the two can be compared in the ablations of Phase 6. ROR and PRR remain stored on every `REPORTED_WITH` edge. Measured on the current graph, the switch leaves 449,125 FAERS edges with positive evidence strength (482,806 under the ROR rule): 33,699 ROR-significant edges, with a median of 5 reports, fall to zero, 18 edges whose ROR is undefined gain evidence, and the mean FAERS edge confidence falls from 0.138 to 0.118.

### Two flags for implausible co-listing in FAERS

Step 4.6 flags FAERS edges on terms whose counts force several drugs to be co-listed on a large share of the term's reports (`report_cluster_suspected`; rule and limitation in `config/report_cluster.yaml` and in limitation 6 of the Phase 3 entry). The rule requires at least three such drugs on a term, because with two it mostly selects ordinary two-drug regimens. Rather than leave the two-drug cases unmarked, they carry a separately named flag, `two_drug_cooccurrence`, so that the confidence model can weight the two cases differently: a multi-drug cluster suggests a report series in which no single drug can be blamed, whereas a two-drug co-listing is most often a regimen whose reaction belongs to the pair. The two flags never fall on the same term. On the current graph `report_cluster_suspected` marks 679 edges (47 terms, 189 drugs) and `two_drug_cooccurrence` marks 26 edges (13 terms, 7 drugs); none of the 26 is term-flagged, all have IC025 > 0, and none is among the 20 pairs with the highest IC025 or the highest ROR. Twelve of the 13 two-drug terms are tacrolimus with mycophenolate or sugammadex with rocuronium; the thirteenth, omeprazole with esomeprazole on *nephrogenic anaemia*, is not a regimen. The thresholds (at least 100 reports on the term, forced co-listing on at least 20% of them, at least three drugs for a cluster) are provisional. Neither flag changes any count, statistic or confidence value.

### Source weights stay provisional; sensitivity analysis instead of calibration

The source weights (DrugCentral 0.9, SIDER 0.8, FAERS 0.5), the flag penalties and the absence factors are not calibrated. Calibration would need a labelled set of true and false drug safety claims large enough to fit them, and fitting them to the Phase 6 evaluation set would leak that set into the method. Instead, each parameter is varied over a plausible range (`config/sensitivity.yaml`), one at a time and jointly, and the effect on the ranking of claims and on the ablation conclusions is measured (step 4.9). If the rankings are stable across the ranges, the exact values matter little and the provisional choice is defensible; where they are not stable, the instability is reported as a finding.

### Evidence ranking enforced on the effective source weight

The evidence ranking of the project (FDA label > curated sources > FAERS signal) is a constraint on the parameters. It is checked on the value that actually enters c(e): the effective source weight w<sub>source</sub> × recency, not w<sub>source</sub> alone (`evidence_ranking` in `config/confidence.yaml`). `confidence.py` checks the configured values and `sensitivity.py` excludes parameter settings that break the ranking. The distinction matters because recency is source-dependent: every SIDER edge is 11.2 years old and sits on the recency floor of 0.5, while FAERS and DrugCentral edges are months old. With the provisional values, a SIDER edge therefore weighs 0.8 × 0.5 = 0.40 and a FAERS edge 0.5 × 0.989 = 0.49. The raw weights rank SIDER above FAERS, but the effective weights rank it below, for every SIDER edge. The provisional configuration thus broke the ranking it was meant to encode. The recency floor was then raised to 0.7 (next section), and since that change `confidence.py` stops if the configured values break the ranking (`on_violation: error`).

The inversion was found only because the recency floor had been added to the parameter set of the sensitivity analysis. Until then, the floor was treated as a fixed modelling detail, and the ranking constraint in the analysis had been checking the raw source weights: it was checking the wrong quantity and passed every setting it should have rejected. Varying the floor showed that it acts as a second SIDER weight, which led to the effective weights. This is a methodological argument for varying every parameter of the confidence model, not only those expected to matter: a parameter left out of a sensitivity analysis cannot reveal that it interacts with a constraint, and the constraint itself can silently test the wrong quantity.

### Recency floor 0.7

The recency floor is 0.7 (it was 0.5 in Phase 3). The floor exists so that curated facts that nothing has superseded are not erased by age alone. Drug safety knowledge does not decay fast enough for an 11-year-old curated association, such as a SIDER side effect taken from a product label, to be worth half of its original weight. A floor of 0.7 caps age-based discounting at 30%. It also clears the evidence-ranking constraint with margin: SIDER edges now weigh 0.8 × 0.7 = 0.56, against 0.49 for FAERS edges and 0.88 for DrugCentral edges. With the other values unchanged, any floor below about 0.62 would break the ranking. Every SIDER edge sits on the floor (decay alone would give 0.46 at 11.2 years), so the change raises all SIDER confidences by a factor of 1.4: side-effect edges now range from 0.252 to 0.560 (median 0.336), and SIDER indication edges are at 0.560.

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

All results below use confidence configuration `provisional-2026-12-28.4` (recency floor 0.7; exact zeros need *E* ≥ 3) and scoring configuration `scoring-2026-12-28` (per-source cap on).

### Claim scores at the provisional parameters (step 4.8)

| Family | Claims with score > 0 | More than one evidence group | Noisy-OR above best path | Median score | Maximum |
|---|---|---|---|---|---|
| Interaction (Drug–Drug) | 16,188 | 3,336 | 1,496 | 0.440 | 0.881 |
| Adverse reaction (Drug–Reaction) | 524,433 | 108,142 (SIDER and FAERS) | 57,154 | 0.317 | 0.776 |
| Contraindication (Drug–Condition) | 19,214 | 0 | 0 | 0.881 | 0.881 |

Interaction scores take few distinct values, because DrugCentral's risk levels are categorical. 7,749 claims score 0.342 (a single class-mediated *Significant* path) and 1,858 score 0.793 (a direct *Critical* assertion). The top 108, tied at 0.881, are the class-level *Contraindicated* MAOI combinations described above. The top drug–reaction claims combine a SIDER side effect with a strong FAERS signal (sodium oxybate–cataplexy 0.776, canagliflozin–genital fungal infection 0.776). Raising the recency floor from 0.5 to 0.7 left the top 20 and top 100 drug–reaction claims unchanged; it changed the top 1,000 (overlap 0.596) and moved the full ranking only moderately (Spearman 0.954 between the two configurations).

### Sensitivity analysis (step 4.9)

Twenty-four parameters were varied, over the ranges given in `config/sensitivity.yaml`:
- the three source weights;
- the five flag penalties;
- the two absence factors and the exact-zero threshold (*E* from 1 to 5);
- the five DrugCentral risk-level values, the five SIDER frequency-rule values and the default evidence strength (each about ±0.1);
- the recency half-life (5–20 years) and floor (0.2–0.9).

The evidence-strength values of TARGETS edges were not varied, because no scored claim uses them. Within each evidence-strength rule table, the sampled values were reassigned in their baseline order, so that, for example, *Critical* never exceeds *Contraindicated*.

The joint analysis drew settings uniformly over all ranges with a fixed seed and kept the first 300 that respect the evidence ranking on the effective source weights. 163 of the 463 draws (35%) were rejected. Under the earlier constraint on raw weights, only 7 of 307 draws had been rejected, and 102 of the 300 joint settings of that run break the effective ranking. The joint sample does not depend on the baseline, so it is the same before and after the change of floor. The one-at-a-time settings vary one parameter around the baseline. With the floor at 0.5, the baseline broke the ranking and only 9 of 168 one-at-a-time settings were admissible. With the floor at 0.7, the baseline is admissible and so are 160 of 168. The 8 excluded points are exactly those that cross the ranking boundary: recency floors of 0.55 and below (4), SIDER weights of 0.67 and below (2), and FAERS weights of 0.62 and above (2). All summaries below use admissible settings only.

| Family | Spearman (min / 5th pct / median) | Jaccard top-20 (5th pct / median) | Jaccard top-100 (5th pct / median) | Jaccard top-1000 (5th pct / median) |
|---|---|---|---|---|
| Interaction | 0.914 / 0.953 / 0.991 | 0.908 / 0.991 | 0.908 / 0.991 | 0.866 / 0.993 |
| Adverse reaction | 0.908 / 0.917 / 0.969 | 1.000 / 1.000 | 0.980 / 1.000 | 0.420 / 0.978 |
| Contraindication | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |

*Admissible joint settings (n = 300), compared with the baseline at recency floor 0.7.*

**Interaction claims.** These results do not depend on the recency floor or on the SIDER and FAERS parameters, because interaction claims use DrugCentral edges only. With the per-source cap, the DrugCentral weight no longer reorganises the top of the ranking: across its whole range (0.7–1.0), the top-100 overlap stays at or above 0.908, where without the cap it fell to 0.090. The ranking depends on the DrugCentral risk-level values only when two levels become equal. Raising *Critical* to 1.0, the value of *Contraindicated*, merges the 1,858 *Critical* claims into the top tie (top-100 overlap 0.063). Lowering *Contraindicated* to 0.9, the value of *Critical* and *Avoid combination*, does the same (0.055). Values short of equality give overlaps of 0.91 to 1.00. In the joint settings, where order is kept but levels can come close, the top-100 overlap fell below 0.5 in 1 setting of 300 and below 0.9 in 14, against 73 of 300 below 0.5 without the cap. The default evidence strength (the IN_CLASS membership edges) and the recency half-life change the ranking only slightly (Spearman ≥ 0.954; top-100 overlap ≥ 0.991).

**Drug–reaction claims.** The top is stable. Across the joint settings, no top-20 claim moves more than one rank and the first two never move. The top-100 overlap falls below 0.9 in 4 settings of 300 (5th percentile 0.980); in these, the effective SIDER weight is high relative to FAERS, so strong SIDER claims rise into the top 100. Centred on an admissible baseline, the deep ranking agrees with the baseline again: Spearman median 0.969 (0.875 against the floor-0.5 baseline) and top-1000 overlap median 0.978 (0.596). This confirms that the low agreement of the previous run measured the distance from an inadmissible baseline. The tail remains wide: the top-1000 overlap is below 0.6 in 61 of 300 settings (5th percentile 0.420). The parameters that rank most strongly with it across the joint settings are:
- the SIDER value for numeric frequencies without a placebo arm (|ρ| = 0.55);
- the FAERS weight (0.36);
- the SIDER value for frequencies above placebo (0.31).

Now that SIDER outweighs FAERS, SIDER's own frequency-rule values decide which SIDER-backed claims enter the top 1,000; one-at-a-time, they lower the top-1000 overlap to 0.534 and 0.582. The FAERS weight is the main driver of the full ranking (one-at-a-time Spearman ≥ 0.921; |ρ| = 0.63 with the joint Spearman). The recency floor, over its admissible range of 0.67–0.9, has a modest effect (Spearman ≥ 0.966, top-1000 overlap ≥ 0.969).

**Absence evidence and flags.** In the one-at-a-time settings, the exact-zero threshold has no measurable effect on any ranking (Spearman ≥ 0.9999), because only 204 to 1,182 SIDER edges are affected across its range. The absence factors and the two-drug and contraindication flags have small effects (drug–reaction Spearman ≥ 0.991). `term_flagged` and `report_cluster_suspected` replace at most one of the top 20 drug–reaction claims (top-20 overlap ≥ 0.905). Contraindications are unaffected by every parameter except ignoring the `combination_carryover` flag (top-100 overlap 0.962), and they are identical to the baseline in every joint setting.

### Ablation conclusions under parameter variation

Each ablation was re-run at every setting. Its effect is the share of the top-100 set that changes (1 − Jaccard), together with the Spearman correlation between the ablated and the full ranking. Ranges are taken over the 461 admissible settings (the baseline, 160 one-at-a-time and 300 joint).

| Family | Ablation | Effect on top 100, baseline (range) | Spearman, baseline (range) |
|---|---|---|---|
| Interaction | no per-source cap | 0.981 (0.130–0.984) | 0.982 (0.919–0.995) |
| Interaction | best path only (no noisy-OR) | 0.937 (0.001–0.968) | 0.963 (0.936–0.974) |
| Interaction | no de-duplication | 0.092 (0.000–0.977) | 1.000 (0.999–1.000) |
| Adverse reaction | best path only (no noisy-OR) | 0.987 (0.987–1.000) | 0.968 (0.958–0.999) |
| Adverse reaction | ROR instead of IC025 for FAERS | 0.230 (0.230–0.400) | 0.917 (0.908–0.953) |
| Adverse reaction | no flag penalties | 0.095 (0.020–0.113) | 0.982 (0.958–1.000) |
| Adverse reaction | no absence evidence | 0.000 (0.000–0.000) | 0.998 (0.979–1.000) |
| Contraindication | no flag penalties | 0.039 (0.000–0.039) | (not defined: all scores tie) |
| Contraindication | no de-duplication | 0.000 (0.000–0.000) | 1.000 (1.000–1.000) |

The ordering of the ablations by effect is the same in all 461 admissible settings for drug–reaction claims and contraindications. For interactions it is the same in 422 of 461 (92%). In 37 of the other 39, the two largest effects (the per-source cap and noisy-OR) swap places; in the remaining two, de-duplication moves up the order. For interaction claims, the top-100 effect of an ablation can swing widely (de-duplication: 0.000 to 0.977), because the top set is one block of tied scores. A small score difference that splits or merges the block replaces most of the set, while the Spearman correlation hardly moves (de-duplication: ≥ 0.999). With the cap in place, de-duplication matters little for interactions: the cap already limits a source's repeated rows to its strongest assertion. Absence evidence never reaches the top 100 drug–reaction claims, because a claim at the top has a FAERS signal, which by construction excludes FAERS absence evidence for the same pair. These effects are measured as rank agreement without ground truth; the Phase 6 ablations on the gold question set will reuse the same harness with retrieval metrics.

### Changes across the sensitivity runs

1. **First run** (11 parameters, 371 settings, no per-source cap, all exact zeros counted, ranking checked on raw weights). The interaction top 100 was unstable under the DrugCentral weight: top-100 overlap 5th percentile 0.133, and 73 of 300 joint settings below 0.5. The cause was noisy-OR saturating over many class rows from one source.
2. **Second run** (24 parameters, 469 settings, per-source cap, exact zeros with *E* ≥ 3, raw-weight constraint). The cap removed the interaction instability (5th percentile 0.906; 1 setting below 0.5). Adding the recency terms and the evidence-strength values widened the drug–reaction results (Spearman median 0.934; top-100 overlap 5th percentile 0.904) and exposed the SIDER–FAERS inversion.
3. **Third run** (ranking constraint on effective weights, floor still 0.5). 163 of 463 joint draws were excluded, and so were the baseline and 159 of 168 one-at-a-time settings. Interaction results and ablation conclusions were unchanged. The drug–reaction top became more stable (top-100 overlap 5th percentile 0.980), while deep agreement with the inadmissible baseline fell (Spearman median 0.875; top-1000 overlap median 0.596).
4. **Fourth run** (recency floor 0.7, the configuration reported above). The joint sample is unchanged (300 admissible of 463 draws). The baseline and 160 of 168 one-at-a-time settings are admissible, so the one-at-a-time analysis is usable again. Deep drug–reaction agreement returns (Spearman median 0.969; top-1000 overlap median 0.978). Interaction results, the drug–reaction top and the ablation conclusions are unchanged. What does change is which parameters drive the remaining tail: with SIDER above FAERS, SIDER's frequency-rule values, together with the FAERS weight, now decide the deep drug–reaction ranking.
5. **Later runs (2026-12-31, after Phase 2 step 2.8 loaded label edges).** Sensitivity .5 added the FDA-label certainty strengths; sensitivity .6 narrowed the curated weight ranges to below 1 (DrugCentral [0.7, 0.95], SIDER [0.6, 0.95]), so that no sampled source weight asserts a perfectly reliable source. The ranges change every draw, so the numbers above (sensitivity .4) are not reproduced exactly. On the pre-label graph under .6 the conclusions stand: the ablation order holds in 463 of 482 admissible settings for interactions and in all 482 for drug–reaction claims and contraindications. Results on both graph configurations are in `phase-2.md`, step 2.8.

### Interpretation

With the recency floor at 0.7, the baseline lies inside the admissible region (parameter settings that respect the evidence ranking on effective weights). Within that region, the following do not depend on the exact parameter values:
- the top of the drug–reaction ranking (top 20 within one rank; top-100 overlap at least 0.980 in 95% of settings);
- the contraindication ranking;
- the top of the interaction ranking, as long as DrugCentral's risk levels keep distinct values;
- the ordering of the drug–reaction and contraindication ablations in every admissible setting, and of the interaction ablations in 92% of them, the exceptions being a swap of the two largest effects.

Two points are findings rather than noise:
- **Deep drug–reaction rankings depend on parameters.** The full ranking depends mainly on the FAERS weight; the top 1,000 depends on SIDER's frequency-rule values (top-1000 overlap below 0.6 in a fifth of the joint settings). Any result that uses deep drug–reaction rankings (for example Recall@1000) must report the source weights, recency parameters and evidence-strength values.
- **The interaction ranking is categorical.** It is ordered by DrugCentral's risk levels, and its top-k sets are blocks of tied claims, so top-k metrics on interactions should be reported with ties made explicit.

## Open questions

- **Class-level inference above direct curated assertions** (resolved 2027-01-01): an inference penalty of 0.7 on class-inference paths (*Inference penalty on class-inference paths*). Still open: whether the penalty should depend on the kind of class (mechanism classes such as CYP inhibitors against therapeutic groupings), which would need a class-kind attribute that the graph does not yet hold.
