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
