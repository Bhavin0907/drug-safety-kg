# Phase 4: Uncertainty Propagation (draft, in progress)

This entry is written while Phase 4 is under way. It records design decisions as they are made, so that the reasons are captured at the time; the full entry (what was built, statistics, results tables, figures) is completed when the phase ends.

## Design decisions

### Interaction reasoning shapes: class analogy and shared target excluded

Path enumeration (step 4.4) admits only paths whose shape is listed in `config/paths.yaml`. Two shapes are enabled: the direct `INTERACTS_WITH` edge, and the class-mediated path Drug → DrugClass — DrugClass ← Drug (three edges), in which the source itself asserts the interaction between the two classes. Two further shapes were considered and excluded:

- **Class analogy** (Drug A shares a class with drug X, and X interacts with drug B; four edges).
- **Shared target** (Drugs A and B both act at the same target, such as a cytochrome P450 enzyme; two edges).

Class membership and shared targets predict an interaction only when they are the mechanism of that interaction, for example when both drugs are substrates of CYP3A4 and one of them inhibits it. The path does not establish this. A shared class such as *Anti-Bacterial Agents* says nothing about whether two of its members interact with a third drug, and the DrugCentral target records behind `TARGETS` are binding or activity measurements that do not record whether a drug is a substrate, an inhibitor or an inducer of the enzyme. The class-mediated shape is different in kind: its middle edge is a source assertion that the two classes interact, so the path carries an interaction claim, whereas the excluded shapes would manufacture one. The volume they would add is not small; for warfarin and rifapentine, the two enabled shapes give one path, and class analogy alone would add 89. Both shapes remain in the configuration file, disabled, so the decision is visible and can be revisited as an ablation.
