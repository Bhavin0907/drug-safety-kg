# Phase 2: Entity Extraction and Normalisation

*Draft covering steps 2.1 to 2.4a (2026-12-24) and 2.5 to 2.7 (2026-12-29: context attributes, relations, and their scores against the gold set and DDIExtraction 2013). Step 2.4b (normalisation cut-offs and ambiguity) is not yet built, and mention detection and normalisation are not yet scored on the gold set; those results go in the slots marked **[SLOT]**. Every number in this entry comes from the logged runs (`logs/*.log`) or the output tables in `data/processed/`. Extractor version for the mention and normalisation outputs: commit `41e48c8`.*

## What was built

Phase 2 turns the FDA label text collected in Phase 1 into located, typed and normalised entity mentions, each traceable to the label version, section and character span it came from. These mentions are the raw material for the label-derived edges of the knowledge graph (Phase 3), and their provenance fields (label set ID, version, effective date, extraction method and extractor version) are what Novelty 1 attaches to every edge. The pipeline is deliberately layered: a deterministic dictionary matcher built from the Phase 1 vocabularies supplies identifiers, a biomedical named-entity recogniser (scispaCy) is run independently as a recall check, and an embedding model (SapBERT) proposes identifiers only for what the dictionaries miss. A 210-sentence gold standard, drawn and set up for annotation in this phase, will score every layer.

| Step | Script | Purpose |
|---|---|---|
| 2.1 | `src/extract/label_sentences.py` | Label sections cut into headings, sentences and tables with exact character offsets |
| (gold) | `src/extract/gold_sample.py`, `src/extract/annotation_lookup.py` | Gold sample draw, Label Studio tasks, identifier lookup sheet for annotators |
| 2.2 | `src/extract/dictionaries.py` | Extraction dictionaries for drugs, drug classes, targets, conditions and reactions |
| 2.3 | `src/extract/ner_spans.py`, `src/extract/mentions.py`, `src/extract/recovery.py` | scispaCy pass; dictionary longest-match detection; agreement; false-positive rules; ablation of the non-prescribable drug names |
| 2.4a | `src/extract/normalise.py` | Normalisation cascade for mentions found only by scispaCy (exact, variant, fuzzy, SapBERT) |

**Environments.** scispaCy 0.6.2 requires numpy below 2.0, while the pipeline's pandas 3.1.2 requires numpy 2.0.2 or later, so the recogniser runs in a separate environment (`.venv-ner`, pinned in `requirements-ner.txt`: spaCy 3.7.5, scispaCy 0.6.2, model `en_ner_bc5cdr_md` 0.5.4 with its archive checksum) and exchanges data with the pipeline only through a Parquet file. The embedding model runs in the main environment on CPU (torch 2.16.0, sentence-transformers 6.3.0; pinned in `requirements.txt`). Label Studio 1.23.2 has its own environment (`requirements-annotation.txt`).

## Steps

### Step 2.1: Sentences, headings and tables from label sections

**Input.** The 1,019 FDA label rows of Phase 1 (one per ingredient) correspond to 1,018 distinct SPL documents (zinc and zinc chloride share one label); raw openFDA responses were found for all 1,018, which supply the HTML tables that the Phase 1 table does not keep.

**Segmentation.** Each section string is cut into units, which are headings (section titles, numbered subsection headings and the standard subsection headings of older labels) and sentences, by deterministic rules with no model. Sentence boundaries are a terminal punctuation mark followed by whitespace and an upper-case letter, digit, bullet or opening bracket, unless the preceding word is an abbreviation; bullets start a new sentence; a highlights cross-reference such as "( 5.1 )" stays with the sentence it ends. In openFDA text a numbered subsection heading runs straight into its first sentence ("7.1 Warfarin or Coumarin Derivatives Prolongation of PT…"); the heading is taken as the run of title-like words after the number, and the sentence begins at the capitalised word found by stepping back from the first ordinary lower-case word. Nothing is deleted or rewritten: every unit stores character offsets into the unmodified section string, and cross-references are kept in the text with their spans recorded so that later steps can ignore them.

**Flags instead of deletion.** Four kinds of text would otherwise be counted twice or read as prose, and each is flagged rather than removed: the highlights summary of current-format labels (sentences ending in a bare section reference, and the highlights box inside boxed warnings); HTML tables, which are parsed into rows and located in the flattened text by matching their cells in order; sections that hold their own text twice (openFDA sometimes stores a section once run together and once with line breaks); and the Drug Interactions text that older labels repeat inside Precautions.

**Counts (from `logs/label_sentences.log`).**

| Quantity | Value |
|---|---|
| Units | 125,423 (109,898 sentences, 11,010 headings, 4,515 titles) |
| Offset check | 0 mismatches; no overlapping units; 99.98% of non-space characters covered by a unit |
| Numbered subsection headings | 6,793 (5 unresolved); unnumbered headings 4,217 |
| Sentences in highlights | 8,069 |
| Sentences inside a located table / table-like outside one | 6,804 / 128 |
| Sentences repeating other text (`dup_of`) | 2,213 (Drug Interactions repeated in Precautions), 288 (section holding its own text twice) |
| Sentences outside highlights, tables and repeats | 92,495 |
| Sentence length (tokens) | median 19, 90th percentile 39, 99th percentile 103, maximum 975; 1,144 sentences longer than 100 tokens |
| Tables | 1,780 parsed, 1,587 located in the text (89.2%), 31,901 rows (26,877 in Adverse Reactions) |

| Section | Sentences | Section group | Sentences | Outside highlights, tables and repeats |
|---|---|---|---|---|
| Adverse reactions | 32,066 | Adverse reactions | 32,066 | 25,847 |
| Warnings and precautions (PLR) | 29,939 | Warnings (three sections) | 55,681 | 49,679 |
| Precautions (older format) | 17,007 | | | |
| Warnings (older format) | 8,735 | | | |
| Drug interactions | 12,302 | Drug interactions | 12,302 | 9,485 |
| Contraindications | 3,772 | Contraindications | 3,772 | 2,598 |
| Boxed warning | 3,690 | Boxed warning | 3,690 | 2,504 |
| Mechanism of action | 2,387 | Mechanism of action | 2,387 | 2,382 |

**Outputs.** `label_sentences` (headings and sentences with offsets, section, subsection and flags), `label_tables` (table rows); `logs/label_headings_sample.txt` (fixed-seed sample of heading splits for manual checking).

**Figures to include.** Sentences per section group, split into clean text, highlights, tables and repeats (stacked bars); the sentence-length distribution.

**Open questions.** Table rows (31,901, most of them adverse-reaction incidence tables) are not yet used for extraction; they carry reaction frequencies by arm that could become edge attributes in Phase 3.

### Gold standard and annotation set-up

**Population.** The gold set represents sentences that are outside highlights, tables and repeats and are 4 to 100 tokens long: 90,714 sentences (warnings 49,162; adverse reactions 24,878; drug interactions 9,378; boxed warning 2,479; contraindications 2,439; mechanism of action 2,378). Highlights and repeats are excluded because the same statements recur in the full text; the length limits remove heading fragments and flattened tables.

**Design.** Two groups are drawn with fixed seeds, each sampling stage using its own random stream so that changing one stage leaves the others' draws unchanged (`docs/annotation/guidelines.md`, §9).

| Group | Size | Draw | Used for |
|---|---|---|---|
| Stratified | 150 | 25 at random from each of the six section groups | All extraction scores; negation and certainty |
| Negation supplement | 60 | 30 drug-interaction and 30 adverse-reaction sentences containing a word from a fixed list (*no, not, without, neither, nor, absence, unchanged, did not, similar to placebo*), not in the stratified group | Negation and certainty only |
| Shared (subset of stratified) | 50 | At random from the stratified group | Inter-annotator agreement |

A random sample alone would contain too few negated statements to estimate negation recall, while a sample selected for negative wording would bias every other score; the overall extraction F1 is therefore computed on the stratified group only. The negation word list was fixed and saved before any negation rule was written, so the pipeline is not scored on sentences selected by its own rules.

**Boilerplate rule (pinned 2026-12-23).** Many labels repeat stock sentences that contain negation words but no relation ("Because these reactions are reported voluntarily from a population of uncertain size, it is not always possible…"). A sentence is boilerplate when its first 12 words, lower-cased and reduced to the letters a–z and spaces, are shared by sentences in 10 or more distinct labels, counted over all eligible sentences. The rule flags 8,456 eligible sentences (429 distinct openings) and is applied to the supplement pool only, so the stratified group keeps boilerplate in its natural proportion. It removed 13 of 1,904 drug-interaction candidates and 967 of 2,823 adverse-reaction candidates, leaving pools of 1,891 sentences (480 labels) and 1,856 sentences (627 labels). The removed sentences are saved beside the sample (`data/gold/negation_boilerplate_excluded.csv`). Each pool is ranked by one random draw and saved, so that a top-up of 20 sentences (10 + 10), if needed, is simply the next ranks.

**Sample.** 210 sentences from 185 labels (median 20 tokens, maximum 92). The stratified draw covers Warnings and Precautions 12, Precautions 9 and Warnings 4 within the warnings group. The 50 shared sentences come from all six groups (mechanism of action 13, boxed warning 10, adverse reactions 9, contraindications 8, drug interactions 6, warnings 4). 23 of the 150 stratified sentences contain a word from the negation list. The manifest of sampled sentences, the word list with the rule and seeds, and the excluded boilerplate are tracked in version control (`data/gold/`); the task files are not.

**Annotation scheme.** Annotators mark five entity types (DRUG, DRUG_CLASS, TARGET, REACTION, CONDITION), eight relation types (CAUSES, CONTRAINDICATED_IN, INTERACTS_WITH, METABOLIZED_BY, INHIBITS, INDUCES, TREATS, OUTCOME_OF) and, on every relation, polarity, certainty and (for interactions) significance and DDIExtraction 2013 interaction type. Because most label sentences do not name the drug the label is about, each task text is prefixed with a virtual "[LABEL DRUG]" mention, pre-marked by a prediction, which relations can attach to; gold offsets map back to the sentence by subtracting the 13-character prefix. A second pass assigns identifiers from a lookup sheet of 37,199 names (DRUG 25,314; TARGET 5,385; CONDITION 3,392; DRUG_CLASS 3,108), with reactions found through a search command so that no MedDRA term list is written to disk; mentions with no suitable identifier are marked NONE rather than forced onto the nearest term. The Label Studio configuration, an annotator how-to and a launcher with telemetry disabled are in `docs/annotation/`; a full import and export round trip of the 210 tasks was checked on a test instance. The guidelines are version 0.2, a draft pending review.

The lookup sheet was rebuilt before annotation began so that it matches the extraction dictionaries: it now includes the single-ingredient drug names outside the RxNorm Prescribable subset (11,260 names over 9,428 ingredient identifiers, 8,809 of them not otherwise in the sheet; 3,092 combination names are left out, as for Prescribable names), flagged `outside_prescribable`. Without them an annotator would have to mark a real but withdrawn or non-US drug as NONE. The build checks that indinavir (RxCUI 114289), saquinavir (83395) and Coumadin (warfarin, 11289) resolve by exact match (`logs/annotation_lookup.log`).

**Results to report after annotation.**

**Calibration / test split (drawn 2026-12-24, before annotation).** Two later steps make choices on annotated data: the acceptance cut-offs for fuzzy and SapBERT normalisation candidates (step 2.4b) and any tuning of the negation and certainty rules (step 2.5). Scores measured on the sentences used to make those choices would be optimistic, so the stratified group was split once into a calibration half and a test half (`src/extract/gold_split.py`, seed stream [42, 4], separate from the four sampling streams). Within each section group, the shared sentences and then the remaining sentences, each in random order, are assigned alternately to the two halves; three randomly chosen groups (boxed warning, drug interactions, warnings) start with calibration, so each half holds 75 sentences, 12 or 13 per section group. The double-annotated sentences fall 24 in calibration and 26 in test, and the stratified sentences containing a negation-list word 14 and 9. The 60 supplement sentences, and any later top-up, are assigned to `negation_test` and are never used for calibration; negation and certainty are reported on the stratified test half alone and on the test half plus the supplement. The split is tracked in version control (`data/gold/gold_split.csv`, with the rule, seed and counts in `gold_split.json`) and is not shown in the Label Studio tasks, which are unchanged. **No annotation had been made or seen when the split was drawn**: annotation had not started, no Label Studio project data existed in the project, and the only annotation ever created was a synthetic one on a throwaway Label Studio instance, made to test the import and export round trip.

**Reduced annotation set and sample-size caveat (decided 2026-12-24, before annotation).** To fit the schedule, only the 50 shared sentences are annotated (both annotators, so every gold sentence is double-annotated and adjudicated); the other 160 sampled sentences stay drawn in their saved order and are not redrawn. Because the 50 are a random subset of the stratified group, the scores remain unbiased estimates of performance on label text, but they are far less precise than the design intended:
- **Extraction** is scored on 26 test sentences, and pipeline choices are calibrated on 24, against 75 and 75 planned. Scores will be reported with confidence intervals (bootstrap over sentences), and per-section scores are not reported: section groups hold only 2 to 7 test sentences.
- **Negation and certainty** cannot meet the planned precision. No negation-supplement sentences are annotated, only 8 of the 50 sentences contain a negation-list word (4 calibration, 4 test), and not all of those are negated. The design asked for about 50 negated relations to estimate negation recall within roughly ±0.10. With fewer than ten, a recall of 0.8 would carry a 95% interval of roughly ±0.28 (normal approximation, *n* = 8), so negation and certainty are reported as counts with intervals rather than as headline scores.
- **Normalisation cut-offs** are still chosen on the 24 calibration sentences (decided 2026-12-24). A threshold set from judged examples, even a small number, is preferable to one chosen by inspection, and keeping the split keeps the 26 test sentences free of any tuning. The cut-offs are reported as provisional, each with a confidence interval for the precision and recall at which it was chosen.

All results from the gold set should be presented with this caveat. If annotation later extends beyond G050, it continues in the saved order under the same rules and split.

**How the first annotation was made (2026-12-27).** The first annotation of the 50 sentences was made in two ways. G001–G005 were annotated by the first annotator from scratch and then corrected against the guidelines. G006–G050 were pre-annotated by a large language model and reviewed by the first annotator, who accepted the pre-annotations without changes. No sentence of the first annotation is therefore fully unassisted.

*G001–G005: annotated from scratch, then corrected.* The model read the five saved annotations and listed departures from the guidelines, and the annotator decided which corrections to make. The accepted corrections were applied through the Label Studio API by a script that checks each annotation before writing, saves the original, and records each change (`src/extract/annotation_corrections.py`):
- G001: relation types set, a [LABEL DRUG] → reaction relation removed, the reaction-to-partner relation reversed and typed OUTCOME_OF, the interaction type changed from mechanism to effect, both occurrences of the label drug's name marked, and a trailing space trimmed;
- G002: a TARGET span shortened to the target name;
- G004: relation types set (INTERACTS_WITH twice), the interaction type changed from effect to mechanism, and a trailing space trimmed.

G003 and G005 were unchanged. The annotator then redrew G001's interaction from the named label drug (*torsemide*) rather than the [LABEL DRUG] marker.

*G006–G050: LLM pre-annotated, human-reviewed.* The model (Claude Opus 5.5, `claude-opus-5-5`) was given the annotation guidelines and, for each sentence, the text shown to annotators: label drug, section and subsection, and the target sentence with the sentences before and after it. It produced:
- mentions of the five types;
- per-mention attributes: polarity, certainty, interaction type, significance, and the *uncertain* flag with a note;
- typed relations;
- the question seed.

Normalisation identifiers were not pre-annotated; they belong to a separate second pass.

The pre-annotations are recorded by mention text rather than character offsets (`data/processed/annotation/llm_preannotation_spec.json`). A script (`src/extract/llm_preannotation.py`) computes the offsets and checks them against the guidelines' structural rules: no nested spans, relation types restricted to their allowed entity types, and attributes present exactly on relation objects. It then loads them into the existing Label Studio tasks as *predictions* (model version `llm_preannotation`). The model also marked each sentence as clear or *review first*, with a reason, where the guidelines did not clearly determine its choice.

After a first review, the annotator made five rulings on points the guidelines left open, and these were added to the guidelines (2026-12-27):
- endogenous substances are not DRUG mentions;
- a drug antagonising or binding a target is a target relation;
- boxed-warning titles are headings;
- "monitor for signs of X" asserts that the drug can cause X;
- interacting foods are DRUG mentions.

The pre-annotation was revised to follow them, which changed 10 of the 45 sentences. The revised version marks 13 sentences as review first and contains 134 mentions (8 flagged uncertain), 81 relations and 28 positive question seeds.

The annotator reviewed all 45 revised pre-annotations and accepted them as they stand. They were submitted as the annotator's annotations, unchanged, by a script (`src/extract/accept_predictions.py`). The script backs up each task first and checks that every stored annotation is identical to its prediction. Each annotation keeps a link to the prediction it came from (Label Studio's `parent_prediction`). The accepted annotations at first carried the model's 8 *uncertain* flags and 12 notes beginning "LLM:". The annotator had accepted those sentences, so the flags and notes were removed (2026-12-28, `src/extract/strip_llm_markers.py`, with a backup). They were in G007, G011, G013, G023, G044, G048 and G050, and are listed in the backup and in the pre-annotation review sheet. No mention, relation or other attribute was changed.

*Normalisation (second pass).* Identifiers are assigned in a sheet rather than in Label Studio's per-mention field (`src/extract/norm_sheet.py`):
- `export` writes one row per gold mention (144), sorted by type and text so that repeated strings are normalised together. The sheet was exported with no identifier filled. The identifiers were then assigned by a language model rather than by the annotator (below).
- The annotator looks each mention up with `src.extract.annotation_lookup` (the lookup sheet and the search command of guidelines §7) and fills in the identifier, or NONE with the closest candidate. Each distinct string is looked up once: `fill` copies a filled identifier to the empty rows of the same string and type, recording the source row, never overwriting a filled row and leaving a string's empty rows alone when its filled rows disagree. The 144 mentions comprise 131 distinct strings.
- Two normalisation rulings were added to the guidelines (2026-12-28). A target is identified by its human (*Homo sapiens*) DrugCentral entry unless the sentence concerns a non-human target. A shared-words span takes one identifier per concept, separated by semicolons.
- `import` applies the same fill and then checks every row: identifier format, compatibility with the mention type, presence in the lookup vocabularies, a note for NONE, and the mention unchanged since export. It also warns, without stopping, when a target identifier has no human entry. Only if every row passes does it write the identifiers into the annotations, so the Label Studio export remains the single gold record.

*Normalisation identifiers: assigned by a language model, without human verification (2026-12-29).* Normalising the 131 distinct strings by hand did not fit the schedule, so the identifiers were assigned by a language model (Claude) instead of the annotator (`src/extract/norm_prefill.py`):
- For each of the 131 strings the model searched the same lookup tool the guidelines prescribe for annotators (`src.extract.annotation_lookup`, guidelines §7). It followed the §7 rules: the human target entry, one identifier per concept for shared-words spans, and NONE with the closest candidate when nothing fits.
- Each choice was resolved against the lookup and recorded in the normalisation sheet. The record gives the search wording that produced the identifier (the mention itself, or an alternative wording such as "dyspnoea" for "Dyspnea"), its lookup rank and its score. A string is flagged *close* when the two top lookup candidates had different names and scores within 3 points, and *unsure* when the model judged the choice ambiguous. Of the 131 strings, 16 were assigned NONE. 86 identifiers were the top lookup result for the mention's own wording; the other 45 were found at a lower rank or through an alternative wording. 72 strings are flagged: 47 close, 38 unsure, some both.
- Every identifier passed the sheet's import checks (format, type compatibility, presence in the lookup vocabularies, a note for NONE). The only warning was for "DNA", whose sole DrugCentral entry is listed under *Mus musculus*. All 144 mentions were imported into the Label Studio annotations with `filled_from = llm_prefill`.
- **No independent human verification was performed.** No human assigned or checked any of these identifiers. A blind check was planned and abandoned before any string was filled: the annotator was to normalise a random sample of 30 strings without seeing the suggestions, with a cut-off of 27 of 30 set in advance. The draw (`norm_check.csv`, `norm_check_draw.json`) is kept, marked unused, and was never compared. The accuracy of the identifiers is therefore unmeasured.

*Limitation: normalisation has no independent reference.* The gold normalisation identifiers are the language model's choices, not human judgements. Any normalisation accuracy reported for the pipeline is agreement with the language model and has no independent reference. It may also be inflated, because the model chose from a string-matching lookup over the same vocabularies that the pipeline's dictionary and fuzzy normalisation use: an error both make in the same way counts as correct. The same applies to the normalisation cut-offs of step 2.4b: they are chosen on the calibration sentences against these identifiers, so they are tuned towards the language model's choices. This limitation applies to every normalisation figure in Phase 2 and must be carried into the limitations section of the paper. Mention detection, relation and attribute scores are not affected: they rest on the accepted annotation and its adjudication, described next.

*An independent reference is still obtainable (recorded 2026-12-29).* Two routes would turn the agreement figures of this phase into measured ones, and neither has been closed off:
- **The second annotator's pass on the 50 shared sentences** (guidelines §10). It is unassisted, since its task file contains no model output. After adjudication it gives a human reference for mentions, relations and attributes, and a measured error rate for the accepted LLM pre-annotation (the number of adjudication decisions that change it). As of 2026-12-29 the second annotator's Label Studio projects contain no annotations.
- **The 30-string normalisation check** (`data/processed/annotation/norm_check.csv`, seed 13). It is drawn and stored but unfilled. Filling it blind and running the comparison would measure the accuracy of the LLM-assigned identifiers on a random sample of the 131 strings, with a cut-off of 27 of 30 set before any comparison. The compare step was removed from `norm_prefill.py` when the check was abandoned; it would need to be restored from commit `a9722a4`.

Until one of these is done, every Phase 2 score against the gold set is reported as agreement with accepted LLM output, not as measured correctness.

*Independence from the evaluated system.* The pipeline scored by the gold set contains no language model (dictionaries, scispaCy and SapBERT), so the pre-annotations are not output of the system under evaluation, and the rule that annotators do not see pipeline output (guidelines §1) still holds. The second annotator's task file contains no model output, so the second annotation of all 50 sentences is unassisted.

**First-annotation totals (from `src/extract/accept_predictions.py --report-only`, 2026-12-27).** All 50 sentences have one submitted annotation. They contain:
- 144 mentions: DRUG 60, REACTION 48, DRUG_CLASS 18, TARGET 9, CONDITION 9 (plus the 50 pre-marked [LABEL DRUG] regions);
- 85 relations: CAUSES 46, INTERACTS_WITH 26, INHIBITS 5, CONTRAINDICATED_IN 5, OUTCOME_OF 2, TREATS 1;
- 30 sentences marked as question seeds (25 single-hop, 5 multi-hop), and 20 not.

*Limitation: model-derived first annotation.* For G006–G050 the first annotation is identical to the language model's output: the human contribution was review and acceptance, plus the five rulings that shaped the revision, not item-by-item correction. A reviewer who accepts a suggestion may pass over choices an unassisted annotator would have made differently (anchoring). This affects omissions most, since a missing mention is harder to notice than a wrong one, followed by span boundaries and attribute values. The edit rate between prediction and annotation is zero by construction and is not evidence of the pre-annotations' accuracy. Four consequences follow for reporting:

- for G006–G050, inter-annotator agreement is in effect agreement between the language model, as accepted by the first annotator, and an unassisted human. It should be reported separately for G001–G005 and G006–G050, noting that 5 sentences are too few to estimate agreement;
- the adjudicated gold standard, not the first annotation, is the reference for all scores, because the unassisted second annotation is the only independent check on the model-derived one;
- the number of adjudication decisions that changed a model-derived annotation should be reported as the measured error of the accepted pre-annotations;
- any later comparison with a language-model extractor (Work 2) must state that half of the gold set's double annotation originates from a language model.

> **[SLOT: annotation]** Annotation dates and annotators. Inter-annotator agreement on the 50 shared sentences, separately for G001–G005 and G006–G050: mention F1 (exact and overlapping spans), relation F1, Cohen's kappa for type, polarity, certainty and significance. Number of adjudicated disagreements, and how many changed the model-derived annotation of G006–G050 (by kind: added, deleted, span, type, attribute); guideline changes (with dates). Gold counts after adjudication.

**Negation size check (2026-12-29).** The 50 annotated sentences (all from the stratified group) contain **no negated relation**: all 85 relations of the first annotation are affirmed. No supplement sentence is annotated, so the combined count is also zero, far below the 50 the design needed. The 20-sentence top-up rule cannot help at this size and was not applied. Negation therefore cannot be scored on the gold set; it is scored only indirectly on DDIExtraction 2013 (Evaluation).

### Step 2.2: Extraction dictionaries

**Principle.** A dictionary maps surface forms to identifiers, and every mention later inherits the identifier and the source of the entry it matched. All entries share one matching key (Unicode NFKC, lower case, trademark signs removed, dashes and quotes unified, whitespace collapsed; FAERS's "^" spelling of the apostrophe is mapped to "'"), and each records its sources, any variant rule that produced it and a case rule: brand names must appear capitalised in the text (so "Today" the brand does not match "today"), and gene symbols and transporter aliases must match exactly.

**Sources.**

- *DRUG.* The Phase 1 RxNorm name lookup (ingredient, salt, brand and synonym names resolved to ingredient RxCUIs), the brand and generic names of each FDA label, and the RxNorm concepts outside the Prescribable subset (below).
- *DRUG_CLASS.* DrugCentral pharmacologic classes (FDA EPC, MoA, CS and EXT; MeSH pharmacological actions) and the DrugCentral interaction classes that are groups (47 of 1,280, such as "Strong CYP3A4 Inhibitors"). ChEBI roles (generic words such as "inhibitor"), FDA physiologic effects and FDA chemical/ingredient entries are left out; 8,091 of 16,344 class rows are kept. 16 curated aliases map common abbreviations and plurals to their classes (NSAIDs, SSRIs, SNRIs, MAOIs, ACE inhibitors, ARBs, beta blockers, PPIs, TCAs, statins).
- *TARGET.* DrugCentral target names and human gene symbols of three or more characters, with "CYP 3A4" spacing variants and 14 transporter aliases (P-gp to ABCB1, BCRP to ABCG2, CYP3A to its four genes and so on).
- *CONDITION.* DrugCentral indication and contraindication concepts and their SNOMED names, excluding procedures and substances (3,167 of 3,252 concepts kept), plus SIDER indication terms.
- *REACTION.* The MedDRA preferred terms that occur in FAERS or SIDER, with US spellings of British terms. As required by the project's licensing rule, the REACTION dictionary and the SIDER-indication part of CONDITION are rebuilt in memory whenever needed and never written out; only their counts are logged.

Every alias must name a class or target that exists in the source tables, and the script stops if one does not.

**Drugs outside the Prescribable subset.** The RxNorm Current Prescribable Content omits withdrawn and non-US drugs that labels still name in interaction and warning text (indinavir, saquinavir, Coumadin, guanethidine). The full RxNorm concept list from RxNav contains 27,403 ingredient, precise-ingredient, brand and multi-ingredient concepts, of which 14,418 are not in the Prescribable files (8,828 ingredients, 2,887 multi-ingredient concepts, 1,731 precise ingredients, 972 brands). Precise ingredients, brands and multi-ingredient concepts are mapped to their ingredients through RxNav (35 have none), and the resulting entries carry `outside_prescribable = True` when every source of the entry lies outside the subset, so that Phase 3 can include or exclude them and the drug universe remains exactly described. These names only fill gaps: an entry is dropped when its key is already held by another dictionary (23 entries, e.g. *acetylcholinesterase*, *biguanide*, *cholecystokinin*), so that adding them changes no existing class, target or reaction key. 14,352 drug entries (9,987 ingredients) come only from outside the subset.

**Precedence.** When the same key is in several dictionaries, DRUG takes precedence over DRUG_CLASS, and both over CONDITION and REACTION, because in label text such strings name the substance: FDA chemical-structure classes include single substances ("Heparin"), a singular variant can turn a class into a drug name ("Amphetamines"), and some DrugCentral contraindication concepts are drugs ("Fluvoxamine"). Classes lose 31 entries (26 keys), conditions 2 and reactions 4 under this rule. TARGET keys are left in both dictionaries (5 keys, e.g. *thrombin*, *plasminogen*), to be resolved by context.

**Counts (from `logs/dictionaries.log`).**

| Dictionary | Entries | Keys | Identifiers | Ambiguous keys (several identifiers) |
|---|---|---|---|---|
| DRUG | 30,429 | 30,396 | 14,717 | 32 |
| DRUG_CLASS | 2,269 | 1,954 | 1,141 | 269 |
| TARGET | 4,277 | 3,313 | 2,465 | 565 |
| CONDITION (DrugCentral) | 3,295 | 3,252 | 3,165 | 39 |
| CONDITION (SIDER indication terms) | 2,418 | 2,418 | 2,213 | 0 |
| REACTION | 15,739 | 15,739 | 14,417 | 0 |

Of the drug keys from the Prescribable lookup and the labels, 15,854 come from RxNorm and 1,347 from label brand and generic names, 1,151 of them in both, so 196 drug names are known only from a label. Reaction terms number 14,366 from FAERS and 4,250 from SIDER, 4,199 in both (10,167 FAERS only, 51 SIDER only); 1,322 reaction entries are US-spelling variants. Of the 2,213 SIDER indication terms, 2,094 are also reaction terms. Keys shared between dictionaries: conditions and reactions 740; DrugCentral conditions and SIDER indication terms 555; reactions and SIDER indication terms 2,285. These overlaps are expected (a disorder can be both an indication and an adverse reaction) and are resolved by section and context, not by the dictionaries.

**Outputs.** `dict_drugs`, `dict_classes`, `dict_targets`, `dict_conditions`, `dict_summary`, `dict_overlaps` (Parquet); reaction and SIDER-indication dictionaries in memory only.

**Figures to include.** Dictionary sizes by source (stacked bars), with the share of drug entries from outside the Prescribable subset; key overlaps between dictionaries (matrix).

### Step 2.3: Mention detection

**scispaCy pass.** The scispaCy model `en_ner_bc5cdr_md` (trained on the BioCreative V CDR corpus, entity types CHEMICAL and DISEASE) was run over every sentence and heading, with the tagger, parser, lemmatiser and attribute ruler disabled, since only the recogniser's spans are used. The pass covers 120,908 units in 1,002 labels and finds 266,743 spans (161,712 DISEASE, 105,031 CHEMICAL) in 91,545 units, with all offsets verified against the unit text. Drug interaction sections are dominated by CHEMICAL spans (27,657 against 4,262 DISEASE), adverse reaction sections by DISEASE spans (83,921 against 20,093).

**Dictionary pass.** Each unit is tokenised into runs of letters and digits and single punctuation characters, so that a match always begins and ends on a word boundary ("ALT" never matches inside "ALTERNATIVE") while punctuated names still match ("P-gp", "5-lipoxygenase"). Candidate keys are built from tokens exactly as dictionary keys are built, and the longest candidate found in any dictionary is taken, scanning left to right; a prefix set of 107,458 entries stops extending a candidate as soon as no key begins with it (54,021 keys in total). A span found in several dictionaries yields one row per entity type.

**Combining the passes.** CHEMICAL spans are compatible with DRUG, DRUG_CLASS and TARGET, and DISEASE spans with REACTION and CONDITION. A dictionary span overlapping a compatible scispaCy span is marked `detected_by = both` (with a flag for identical boundaries), otherwise `dictionary`; a scispaCy span overlapping no compatible dictionary span becomes a row with `detected_by = ner` and no identifier, to be normalised in step 2.4. Every row carries the label's provenance (set ID, SPL ID, version, effective date, label ingredients, format and combination flags), its location (section, subsection, unit flags, offsets into the unit and into the section, whether the span lies inside a cross-reference), the match (type, identifiers, dictionary sources, variant rule, case rule) and the extractor version (git commit).

**False-positive rules.** Rows are never deleted: a rule sets `suppressed = True` and records its name, so the decision stays auditable and can be reversed. Two kinds of rule are used. A *flat* rule applies where the string is never the intended entity in label text. A *context* rule applies where the string can be genuine, and suppresses it only in a context that rules it out. Each rule was chosen after reading a fixed-seed sample of the term in its sentences.

| Rule | Kind | Type | Suppressed / matches | Reason |
|---|---|---|---|---|
| `lab_analyte` (creatinine, glucose, potassium, uric acid, phosphorus) | flat | DRUG | 2,302 / 2,302 | A laboratory measurement, not a drug taken |
| `placebo` | flat | DRUG | 7,131 / 7,131 | A trial comparator; no fact is about placebo itself |
| `endogenous_substance` (serotonin, prolactin, aldosterone, …) | flat | DRUG | 617 / 617 | The body's own hormones and metabolites, named in mechanism text |
| `organism` (*Clostridioides difficile*, hepatitis B virus, …) | flat | DRUG | 116 / 116 | Listed in RxNorm for vaccines or allergen extracts; not drugs in label text |
| `acronym_clash` (DIAMOND, TIN) | flat | DRUG | 36 / 36 | A trial acronym and the abbreviation of tubulointerstitial nephritis |
| `nucleic_acid` | flat | TARGET (DNA), DRUG (RNA) | 220 / 220; 37 / 37 | Molecule classes, not specific targets or drugs |
| `generic_reaction` ("adverse reaction", "adverse event", …) | flat | REACTION | 2,230 / 2,230 | Category words that name no specific reaction |
| `death_history` | context | REACTION | 2 / 1,516 | Suppressed only inside a "history of" phrase |
| `pregnancy_not_outcome` | context | REACTION | 2,036 / 2,080 | A population ("use during pregnancy") unless the sentence is about contraceptive failure |
| `pah_not_gene` | context | TARGET | 85 / 86 | Pulmonary arterial hypertension unless phenylalanine hydroxylase is meant |
| `lead_verb` | context | DRUG | 892 / 893 | The verb ("may lead to") unless the sentence is about lead poisoning or chelation |
| `fiber_not_dietary` | context | DRUG | 3 / 8 | Nerve or muscle fibre unless dietary fibre, which can bind oral drugs, is meant |
| `salt_fragment` (acetate, citrate, …) | context | DRUG | 17 / 72 | Part of the preceding drug's name ("levomethadyl acetate"); alone it can be the substance itself |

In total 15,724 of 461,652 mention rows are suppressed. Several of the DRUG rules (placebo, lead, the endogenous substances, organisms and acronyms) became necessary only after the drug names from outside the Prescribable subset were added, and were written after inspecting the matches those names produced. After the rules, 2,285 DRUG mentions (270 distinct strings) are matched only through names outside the Prescribable subset, 1,791 of them also found by scispaCy; the most frequent are saquinavir (140), indinavir (130), grapefruit juice (97), paclitaxel protein-bound (92), tenofovir (61), gold (61), guanethidine (54) and tyramine (52).

**What the non-prescribable names add (ablation, `logs/recovery.log`).** To measure their contribution, the dictionary pass is run twice over the same units with the same matcher and rules: with the full drug dictionary, and without the entries outside the Prescribable subset. Because those entries only fill gaps, removing them leaves every other dictionary unchanged, and the run with them reproduces the dictionary rows of `label_mentions` exactly (392,196 unsuppressed rows), which the script checks.

| | All units | Clean sentences |
|---|---|---|
| DRUG spans identified only through non-prescribable names | 2,285 (270 strings) | 1,731 (255 strings) |
| … covering text no dictionary span covered without them | 2,066 | 1,556 |
| … of which scispaCy had found as a CHEMICAL span with no dictionary match | 1,584 | 1,214 |
| … replacing or extending a shorter match ("grapefruit" → "grapefruit juice") | 219 | 175 |
| Spans lost (a longer non-prescribable name, then suppressed, hides a shorter match) | 11 (CONDITION 5, REACTION 5, DRUG_CLASS 1) | 9 |

Of the 17,370 scispaCy CHEMICAL spans with no compatible dictionary match in the run without these names, 1,579 are covered by a recovered span. The lost spans are "tuberculosis" (6, hidden by the suppressed organism name "mycobacterium tuberculosis"), "influenza" (4) and "alkaloids" (1). Per-string counts are in `recovery_nonprescribable.csv`.

**Counts (from `logs/mentions.log`).** After suppression, 445,928 rows remain: 311,832 found by both passes, 80,364 by the dictionaries only and 53,732 by scispaCy only. Dictionary mentions by type, over all units and over "clean" sentences (outside highlights, tables and repeats):

| Type | Mentions (all units) | Clean sentences | Distinct strings | Identifiers | Mentions with several identifiers | Most frequent strings |
|---|---|---|---|---|---|---|
| REACTION | 139,289 | 101,129 | 3,561 | 3,522 | 0 | hypersensitivity, nausea, diarrhea, rash, vomiting |
| CONDITION | 128,643 | 93,128 | 1,964 | 2,414 | 54,280 | hypersensitivity, nausea, diarrhea, rash, bleeding |
| DRUG | 97,366 | 76,032 | 2,366 | 1,628 | 516 | ritonavir, alcohol, warfarin, aspirin, lithium |
| DRUG_CLASS | 21,405 | 16,927 | 559 | 439 | 6,711 | NSAIDs, corticosteroids, benzodiazepines, insulin |
| TARGET | 5,493 | 4,267 | 189 | 309 | 2,163 | CYP3A4, CYP3A, CYP2D6, prothrombin, ACE |

The dictionary produces 278,678 distinct spans, of which 115,556 are found in more than one dictionary, most often as both CONDITION and REACTION (44,226). Whether a disorder is an indication, a contraindicating condition or an adverse reaction depends on its section and sentence, and is settled in later steps.

**Agreement between the passes (clean sentences).**

| | CHEMICAL vs DRUG / DRUG_CLASS / TARGET | DISEASE vs REACTION / CONDITION |
|---|---|---|
| Dictionary spans | 96,948 | 113,160 |
| … also found by scispaCy | 70,703 (72.9%); identical boundaries 63,501 | 91,125 (80.5%); identical boundaries 76,572 |
| scispaCy spans | 79,377 | 123,030 |
| … overlapping a dictionary span | 69,892 (88.1%) | 89,852 (73.0%) |
| scispaCy only | 9,485 (1,597 strings); 1,549 inside a dictionary span of another type | 33,178 (5,032 strings); 700 inside a dictionary span of another type |
| Both / union | 66.4% | 62.3% |

The two passes are complementary rather than redundant. The dictionaries find drug classes, targets and gene symbols that scispaCy's CHEMICAL type covers poorly, and reaction terms that are not disease names ("QT prolongation", "INR increased"); scispaCy finds paraphrases and inflected forms the dictionaries lack. The most frequent scispaCy-only strings show three groups: inflections and synonyms of known terms (seizures, convulsions, confusion, weight gain, stroke, blurred vision), abbreviations (CDAD, DRESS, MDD, NMS, MPA, MMF), and recogniser errors ("1-800-FDA-1088", "be", "discontinue").

**Outputs.** `ner_spans` (scispaCy spans with model and library versions), `label_mentions` (one row per mention and type, with provenance, flags and rule), `ner_only_review.csv` (scispaCy-only strings by frequency with an example each), `recovery_nonprescribable.csv` (ablation, per string).

**Figures to include.** Dictionary and scispaCy overlap per entity group (Venn or bar); mentions per section and type (heat map); the false-positive rule table above.

### Step 2.4a: Normalisation of scispaCy-only mentions

**Method.** Mentions found only by scispaCy have no identifier. Each distinct string passes through a cascade that stops at the first method giving an answer: (1) *exact*: its key is a dictionary key of a compatible type; (2) *variant*: a deterministic rewrite gives a key, namely plural to singular, a version-controlled list of 23 clinical abbreviations (each expansion must itself be a dictionary key, or the script stops), or a word-order rule ("elevated INR" to "INR increased"); (3) *fuzzy*: the three best keys by rapidfuzz token-sort ratio; (4) *embedding*: the three nearest keys by cosine similarity of SapBERT embeddings. SapBERT (`cambridgeltl/SapBERT-from-PubMedBERT-fulltext`, revision `090663c3`, [CLS] pooling as in the original model) is a PubMedBERT encoder trained so that synonymous biomedical names lie close together, which makes it suited to linking paraphrases such as "confusion" to the preferred term "confusional state". Exact and variant matches are accepted. Fuzzy and embedding results are stored as ranked candidates with their scores and are not yet accepted, because their acceptance thresholds are to be set on annotated data rather than chosen by inspection; both are computed for every unresolved string so that the calibration can compare them.

Two safeguards were added after the first run. scispaCy spans lying inside a dictionary span of another type are not normalised, because they are fragments of a longer term the dictionary already read ("serotonin" in "serotonin syndrome", "alanine" in "alanine aminotransferase increased"). Mapped mentions also pass through the step 2.3 false-positive rules under their mapped type, so that the recogniser cannot reintroduce what the rules removed.

**Counts (from `logs/normalise.log`).** Of 53,732 scispaCy-only mentions, 3,249 lie inside a dictionary span of another type (CHEMICAL 2,394, DISEASE 855) and 50,483 are normalised.

| | CHEMICAL | DISEASE |
|---|---|---|
| Mentions normalised | 10,876 | 39,607 |
| Distinct strings | 1,680 | 5,253 |
| Vocabulary (compatible keys) | 35,658 | 18,363 |
| Mapped by exact key | 5 | 0 |
| Mapped by variant | 125 (abbreviation 81, plural 44) | 7,735 (plural 5,944, abbreviation 1,766, word order 25) |
| … of which suppressed by a step 2.3 rule | 3 | 115 |
| Accepted (mapped, not suppressed) | 127 | 7,620 |
| Candidates only | 10,746 | 31,872 |
| Top embedding score, median (10th–90th percentile) | 0.734 (0.544–0.947) | 0.867 (0.685–0.966) |
| Top fuzzy score, median | 0.750 | 0.769 |
| Fuzzy and embedding agree on the top key | 1,228 (11.4%) | 5,564 (17.5%) |

The 118 suppressed mappings are generic reaction words (114), endogenous substances (3) and one death in a history phrase. Among the most frequent unresolved strings (`norm_review.csv`), the top embedding candidate is often the intended term (confusion to *confusional state*, 0.933; blurred vision to *vision blurred*, 0.984; tumor to *neoplasm*, 0.920; diabetes to *diabetes mellitus*, 0.972), recogniser errors score low ("1-800-FDA-1088", 0.544; "discontinue", 0.636), but some plausible-looking scores are wrong (antacids to *anti-ulcer agent*, 0.653). The low agreement between the fuzzy and embedding top keys shows that the two methods capture different kinds of similarity, spelling versus meaning, which is why the choice between them is left to calibration.

**Outputs.** `label_mention_norm` (one row per scispaCy-only mention: status, method, variant rule, identifiers for accepted mappings, top-3 fuzzy and embedding candidates with scores and identifiers); `norm_review.csv` (distinct strings by frequency with their best candidates).

**Figures to include.** Distribution of top embedding scores by entity group; the cascade as a funnel (scispaCy-only mentions → inside another type / exact / variant / candidates).

> **[SLOT: normalisation cut-offs (step 2.4b)]** Number of gold mentions in the calibration sentences (24 of the 50 annotated; 75 planned) usable for calibration. Chosen acceptance rule (fuzzy, embedding or both) and cut-off(s) per entity group, with the criterion used to choose them (e.g. precision at or above a set level, then maximum recall). Precision and recall of accepted candidates on the calibration sentences at the chosen cut-off(s), with 95% intervals, labelled provisional (24 calibration sentences). Number of scispaCy-only mentions accepted at the cut-off(s). Policy for the ambiguous keys (DRUG 32, DRUG_CLASS 269, TARGET 565, CONDITION 39) and for spans with several entity types.

### Step 2.5: Context attributes

`src/extract/context.py` gives every mention the context attributes of the plan (§4) and guidelines §6, using rules in the style of ConText (Harkema et al. 2009). ConText finds trigger phrases in a sentence and applies each one to the mentions in its scope: forward, backward or both, within the trigger's clause, which ends at a termination term such as "but", "however" or a semicolon. Phrases that contain a negation word but deny nothing ("not recommended", "should not be administered", "no dose adjustment", "has not been studied") are matched first as pseudo-triggers and masked, which implements the guidelines' rule that "not" in advice is not negation. The trigger lists are a version-controlled configuration file (`config/context.yaml`) with a changelog.

Each mention receives:
- **polarity** (affirmed or negated) and the trigger that set it;
- **certainty**: definite by default, *possible* for hedges ("may", "can", "risk of", "monitor ... for signs of"), *unknown* for absent knowledge ("has not been studied", "cannot be ruled out"), which is not negation;
- **significance**, at sentence level, for interactions: *not_significant* ("no dose adjustment", "not clinically significant") outranks *significant* (avoid, contraindicated, dose change, monitor, caution);
- **placebo** when the sentence mentions placebo, **ar_context** (clinical trials, postmarketing or unspecified) from the adverse-reaction subsection heading, and **population** for a condition in "patients with X" that scopes a relation rather than being its object.

*Reaction or condition.* 113,160 spans are found in both the CONDITION and REACTION dictionaries. Their type is now set by section and context (plan §3), closing the open question of step 2.3: CONDITION in contraindications (2,930 spans) and after a population cue (4,936) or a treatment cue (460); REACTION in adverse reactions (68,543) and otherwise (41,538). The 358 DRUG/TARGET spans are TARGET when an enzyme or receptor word follows (12), DRUG otherwise (346).

*Which mentions enter.* Following the decision of 2026-12-29, only mentions with a deterministic identifier are used: dictionary matches (278,678 after type resolution) and scispaCy-only mentions matched by the exact or variant step of the cascade (7,747 mentions, 7,747 after type resolution). The 45,985 scispaCy-only mentions matched only by fuzzy or SapBERT candidates wait for the cut-offs of step 2.4b.

*Output.* `label_context.parquet`, 286,425 mentions: 4,331 negated; certainty definite 203,546, possible 78,405, unknown 4,474; 6,553 population conditions; 24,922 mentions in sentences that mention placebo. The most frequent negation triggers are "no evidence" (274), "did not affect" (187), "no effect" (183) and "did not alter" (165).

*Rule development.* Version 1 was written from the guidelines alone; on the 13 worked examples of guidelines §6 it gives the intended polarity and certainty for all 13. Version 2 made three changes after inspecting the calibration half only (24 sentences): "can be life-threatening or fatal" describes severity, not occurrence; "follow patients closely for signs of" is *possible* (the §5.2 monitor ruling); and a bare "monitor" in interaction advice no longer makes the statement possible, only "monitor ... for signs/symptoms of". The test half was not inspected.

### Step 2.6: Relations

`src/extract/relations.py` turns mentions into typed relations by section and sentence rules (plan §1, guidelines §5; `config/relations.yaml`, with changelog). The subject of most label sentences is the label drug, which the sentence usually does not name; a drug mention whose RxCUI is a label ingredient is the label drug, not a partner.

| Section | Rule |
|---|---|
| Adverse reactions, boxed warning, warnings, precautions | REACTION → CAUSES (label drug → reaction). A sentence that names a partner drug or class with combination wording is an interaction statement instead: INTERACTS_WITH (label drug ↔ partner) and OUTCOME_OF (reaction → nearest partner) |
| Contraindications | CONDITION (and REACTION re-typed as condition) → CONTRAINDICATED_IN; partner with combination wording → INTERACTS_WITH, `ddi_type` advise |
| Drug interactions | partner → INTERACTS_WITH, `ddi_type` from cues in the order advise > effect > mechanism > int; reaction → OUTCOME_OF, or CAUSES when no partner is named; TARGET with a verb cue → INHIBITS, INDUCES or METABOLIZED_BY |
| Mechanism of action | TARGET with a verb cue → INHIBITS, INDUCES or METABOLIZED_BY; subject the nearest drug or class before the cue, else the label drug |

Polarity, certainty and significance come from the object's step 2.5 attributes (for an interaction, the partner's), and population conditions are attached to the relation. Headings, titles and adverse-reaction table text are skipped (tables remain an open item, decision 2026-12-29). Version 2 of the rules, revised once on the calibration half, also drops mentions that guidelines §4.7 says are not mentions: those inside cross-references, a parenthetical abbreviation repeating the long form just before it ("Stevens-Johnson syndrome (SJS)"), and mentions in a boxed-warning title. In contraindications a partner counts as a contraindicated combination only with combination wording, and never as the object of "hypersensitivity to" ("hypersensitivity to tesamorelin or the excipients").

*Duplicates inside a label.* Evidence rows with the same label (set ID), relation type, subject identifiers, object identifiers and polarity collapse into one relation that lists every evidence span, so a fact stated in the highlights and again in the full text is one claim of one source (Novelty 1). 26,753 relations rest on more than one evidence row (at most 97).

*Counts.* 146,238 evidence rows in 105,217 sentences collapse into 77,682 relations in 987 labels (`label_relations.parquet`; evidence in `label_relation_evidence.parquet`).

| Relation | Affirmed | Negated | Total | Evidence rows |
|---|---|---|---|---|
| CAUSES | 55,102 | 575 | 55,677 | 103,056 |
| INTERACTS_WITH | 12,315 | 754 | 13,069 | 30,328 |
| OUTCOME_OF | 4,467 | 60 | 4,527 | 6,015 |
| CONTRAINDICATED_IN | 2,652 | 0 | 2,652 | 3,943 |
| INHIBITS | 802 | 56 | 858 | 1,379 |
| METABOLIZED_BY | 568 | 39 | 607 | 1,010 |
| INDUCES | 266 | 26 | 292 | 507 |
| **Total** | **76,172** | **1,510** | **77,682** | **146,238** |

Certainty of the relations: definite 60,970, possible 15,658, unknown 1,054. Interactions by `ddi_type`: advise 4,545, int 3,267, mechanism 2,767, effect 2,490; negation is most frequent among mechanism statements (358 of 2,767, "did not alter the pharmacokinetics"). Significance of interactions: significant 4,220, not significant 436 (154 of them negated), unspecified 8,413. 1,338 relations come from combination-product labels and are kept but flagged (decision 2026-12-29: not loaded as edges); 2,598 have an ambiguous object (several identifiers) and 661 an ambiguous subject.

CONTRAINDICATED_IN has no negated relation, as expected: contraindications assert, and "should not be administered" is advice, not negation.

### Step 2.8: Label relations in the graph

**Snapshot of the pre-label graph.** Phase 6 compares retrieval with and without label-derived edges, so the graph was preserved before any were loaded, in two independent ways (`src/kg/snapshot.py`). (1) A *manifest*, committed as `docs/kg/snapshots/pre_label_edges.json`, lists the relationship counts by source and type and the node counts by label, with two SHA-256 digests over all 1,197,022 relationships sorted by type and `edge_id`: one over the identifiers alone and one over a canonical JSON line per relationship holding its type, both end-node keys and every property (`bf8c814b…7f57` and `29426133…36f8`). (2) An online, compressed `neo4j-admin` backup of the database (Neo4j 2026.11 Enterprise), taken 2026-12-29T15:36:49Z, stored outside version control in `data/processed/kg/snapshots/pre_label_edges/` (1,054,669,888 bytes; its SHA-256 is in the manifest). The manifest was computed before and after the backup and was identical, so the graph did not change while it was taken. Because every label edge carries `source = "FDA label"`, the pre-label configuration is the live graph with that source filtered out; `snapshot.py verify` recomputes both digests under that filter and compares them with the manifest.

**Polarity guard, tested before loading.** A negated label relation ("no clinically significant interaction was observed") is stored as an edge with `polarity = "negated"`, so that the denial itself is evidence that can be retrieved and audited, but it must never be read as an assertion. Every query that reads relationships as claims now excludes negated edges through one shared condition (`src/kg/common.py`: `affirmed()` for one relationship, `AFFIRMED_PATH` for every relationship of a path; edges of other sources have no polarity and count as affirmed). It is applied in Phase 4 path enumeration (all path and interaction-shape queries), the edge universe and direct claim tables of the scoring step, the sensitivity analysis's edge load, the Phase 5 graph retriever's mechanism and near-match queries, and the context package's indicated-and-contraindicated check. The check is an automated test, not an inspection (`tests/test_negation_guard.py`, 15 tests, run with `pytest`), and it was committed before any edge was loaded:
- *static*: every Cypher string in `src/` that matches a relationship pattern must use the guard or be on an explicit allowlist that gives a reason (loaders and maintenance jobs that write properties on named non-label sources, the snapshot hash; two path-query fragments that are always completed by the guarded clause, a FAERS join onto an already guarded edge, and one read of the confidence-parameter label for a report); a new unguarded reader fails the suite, and a test shows that the checker reports a planted unguarded query;
- *behavioural*: inside a transaction that is always rolled back, test drugs, reactions, conditions and classes are joined by negated edges and affirmed control edges, including a negated class–class interaction in the middle of a 3-edge class-mediated path; the real query functions must return every control and no negated edge, and a mutation test shows that the same query with the guard removed does return the negated edge;
- *post-load*: every negated FDA-label edge of a type that paths traverse is absent from the paths between its own two endpoints.

Before loading, no edge in the graph had a polarity property, so the guard changed no Phase 4 or Phase 5 result.

**Loading (`src/kg/load_label.py`).** Each relation becomes one edge with `source = "FDA label"`, never merged with a curated or FAERS edge of the same pair (Novelty 1). Provenance on every edge: `source_ref` (SPL set ID), `spl_id`, label version, `source_date` (the label's effective date), `evidence_class = regulatory_label`, `extraction_method`, extractor and loader commits, rule IDs, evidence-sentence IDs and their count, sections, a highlights flag, and the step 2.5 attributes (polarity, certainty, placebo comparison, population conditions; for interactions `ddi_type`, significance and the RxCUI of the label that states it). Edges are created only between existing nodes. Drug–drug interactions are stored from the lower to the higher RxCUI, as the DrugCentral ingredient edges are. Three relation types new to the graph, INHIBITS, INDUCES and METABOLIZED_BY (Drug → Target), were added to the schema with the same required-property and identifier constraints as the others. OUTCOME_OF is not an edge type: an affirmed outcome ("increased risk of bleeding") is folded into the INTERACTS_WITH edge of the same label, partner and sentence as `outcome_pt_keys` (1,438 interaction edges carry at least one), because the outcome qualifies the interaction rather than standing as a separate claim about the partner.

Of 77,682 relations, 10,075 were not loaded, each for the first reason that applies:

| Reason | Relations |
|---|---|
| From a combination-product label (decision 2026-12-29) | 1,338 |
| An end maps to several identifiers | 3,102 |
| OUTCOME_OF (folded into interactions, not an edge) | 3,825 |
| Target relation whose subject is a class, not a drug | 61 |
| An end has no node in the graph | 1,749 |
| **Not loaded** | **10,075** |

The 1,749 relations without a node are 1,443 interactions whose partner is outside the graph's drug universe (most often alcohol, cyclosporine, "prothrombin", grapefruit juice, St. John's wort, ethinyl estradiol), 287 contraindications whose condition has no Condition node (275 MedDRA terms, 12 DrugCentral concepts), and 19 target relations of label drugs that have no Drug node.

67,607 edges were loaded from 960 labels (`docs/kg/label_load_counts.json`):

| Relationship | Endpoints | Affirmed | Negated | Edges |
|---|---|---|---|---|
| CAUSES | Drug → Reaction | 54,398 | 549 | 54,947 |
| CONTRAINDICATED_IN | Drug → Condition | 1,607 | 0 | 1,607 |
| INTERACTS_WITH | Drug – Drug | 7,116 | 553 | 7,669 |
| INTERACTS_WITH | Drug → DrugClass | 2,330 | 76 | 2,406 |
| INHIBITS | Drug → Target | 376 | 41 | 417 |
| INDUCES | Drug → Target | 149 | 17 | 166 |
| METABOLIZED_BY | Drug → Target | 367 | 28 | 395 |
| **Total** | | **66,343** | **1,264** | **67,607** |

The graph now holds 1,264,629 relationships. The 1,264 negated edges remain in the graph and in the provenance record, and the guard keeps them out of every claim.

**Data-quality flags on label contraindications.** Confidence applies two flag penalties to every CONTRAINDICATED_IN edge, so both flags must be set before scoring. `combination_carryover` is false on label edges by construction: relations from combination-product labels are not loaded at all. `indication_overlap` (the contraindicated condition is also an indication of the same drug) records the result of a check, so it is not set at load time. Label edges are loaded with the flag unset and `indication_overlap_status = "not_checked"`, so a check that has not run cannot be read as one that returned negative; the confidence step stops on an unset flag, and did so when run before the check. The check, applied with the same rule and the same DrugCentral indications as for DrugCentral contraindications (`term_filter.py --label-contraindications`), sets the flag on all 1,607 label contraindications with status `checked`. It flags 10 of them, each in a different drug and each on the same Condition node as an indication (for example acetazolamide and methazolamide in angle-closure glaucoma, eplerenone and nitroprusside in hypertensive disorder, pimozide in Tourette's syndrome). These are the label's statement and DrugCentral's disagreeing about one condition, or one concept covering a contraindicated and an indicated variant; the flag halves their confidence (penalty 0.5) and does not remove them.

**Edge confidence (config `provisional-2026-12-31.6`; PROVISIONAL, like every value in that file).** Label edges take w_source 0.95 (the top of the evidence ranking, below certainty; see *No edge and no claim is certain*) and an evidence strength from the certainty of the statement: definite 1.0, possible 0.8, unknown 0.5. The FAERS absence factor applies to label CAUSES edges as to SIDER's (8,952 edges with a non-disproportional FAERS pair, 48 with a qualifying exact zero). The confidence step was run for label edges only (`confidence.py --source "FDA label"`), so the other sources keep their stored values, and the ranking check still holds over all sources (effective weights: FDA label 0.950, DrugCentral 0.881, SIDER 0.560, FAERS 0.495). Label edge confidence ranges from 0.380 (an unknown-certainty contraindication with the indication-overlap penalty) to 0.950; the median of every label edge type is 0.950.

*No edge and no claim is certain (decision 2026-12-31).* The label weight was first set to 1.0 (`provisional-2026-12-29.5`). A weight of 1.0 asserts that a source is perfectly reliable, so a single definite label sentence produced certainty, c(e) = 1.0, and combining certainty with any further evidence leaves it unchanged: noisy-OR gives 1 − (1 − 1)·∏(1 − cᵢ) = 1 whatever the other sources say. On the full graph 4,194 interaction claims, 38,118 adverse-reaction claims and 1,370 contraindications tied at exactly 1.0, a claim supported by one label sentence became indistinguishable from one supported by a label, DrugCentral, SIDER and a FAERS signal, and the sensitivity analysis lost its stability (below). The ties were the symptom of that claim of perfect reliability, not an aggregation problem: noisy-OR behaved correctly on the value it was given. A claim at exactly 1.0 says that no further evidence could alter it, which no drug safety assertion warrants; labels are revised, and contraindications and warnings are added and withdrawn. The label weight was therefore lowered to 0.95 (`provisional-2026-12-31.6`; the label tier still ranks first, 0.95 against DrugCentral's 0.881), and the model now carries an invariant: no edge confidence and no claim score may equal 1.0. It holds by construction, because every source weight is below 1 and every other factor of c(e) is at most 1, and the per-source cap keeps scores far from the floating-point limit (each source contributes at most the confidence of its strongest edge, so at the baseline values the largest possible score is 1 − 0.05 × 0.119 × 0.44 × 0.505 ≈ 0.9987). It is also enforced: `confidence.py` refuses a source weight of 1 and any edge confidence of 1.0, `scoring.py` refuses any claim score of 1.0, `sensitivity.py` records the largest edge confidence and claim score over every setting, and `tests/test_no_certainty.py` checks the configuration, the stored edge confidences, the claim tables of both graph configurations, the sensitivity weight ranges and both sensitivity outputs (7 tests).

*Recency of label edges is 1 (decision 2026-12-31).* The recency term discounts evidence for the chance that newer knowledge has superseded it. A label is not such evidence: openFDA serves only the current version of each label set, and a label in force is the regulator's present position, whatever the date of its last revision. Its effective date (December 2019 to January 2027 in this corpus) says when the text last changed, not how far it lags current knowledge, so decaying on it would penalise a label for being stable. It would also contradict the evidence ranking: with the 10-year half-life, labels older than about one and a half years would fall below DrugCentral on w_source × recency, so the stated ranking FDA label > curated would hold for some labels and fail for others. Label edges therefore enter the decay with age 0 (`recency.current_version_sources`), and their effective date is kept as `source_date` for provenance and display.

This makes the recency term inert for the highest-weighted source, which is a property of the model and not a configuration detail. In c(e) = w_source × evidence_strength × recency × flag_factor × absence_factor, recency now varies only within the curated and FAERS tiers. It cannot reorder label edges among themselves, and the effective weight of label evidence is fixed at w_source = 0.95 whatever the half-life and floor are; those parameters move a label edge relative to another source's edge only through that other edge's recency. They therefore act only on DrugCentral (one date, recency 0.979), SIDER (one date, on the floor at 0.7) and FAERS (one release, 0.989). Because each of these sources has a single date, the term in practice acts as a per-source constant and not as a per-edge temporal signal. The temporal side of Novelty 1 is carried by the stored dates (`source_date` on every edge, and the label effective date as provenance), which a reader or Work 2 can inspect, more than by the decay. A per-edge recency signal would need sources whose records carry their own dates, such as FAERS counts split by receipt period; none is used.

**Snapshot verified after loading.** `snapshot.py verify` with label edges filtered out reproduced the manifest: 1,197,022 relationships, both digests identical. The pre-label configuration therefore remains exactly reproducible from the live graph, besides the backup. After the final load the full test suite passed (15 of 15, the post-load test included).

**Two graph configurations for Phase 6.** Phase 6 compares retrieval with and without the label tier, so the configuration is a switch rather than two code paths (`src/kg/common.py`). `full` is the live graph. `pre_label` leaves out every edge with `source = "FDA label"`, which is the graph of the snapshot manifest. The guard of every claim reader was generalised from polarity alone to one condition, `claim_edge()` / `claim_path()`: an edge is read as a claim when it is not negated and its source is in the active configuration. The configuration is chosen with the environment variable `KG_CONFIGURATION`. Every configuration-dependent output (Phase 4 claim tables and sensitivity analysis; the Phase 5 graph, hybrid, context and coverage checks; their logs) is written under a tagged name (`claim_scores_pre_label.parquet` and so on), so the two configurations never overwrite each other. The S_vector background distribution, which fixes the scale of the vector score, stays the one built from the pre-label claim table, so that both configurations are compared on one scale. The negation test suite gained a configuration test: under `pre_label` every label edge of the fixture disappears from every reader, and a SIDER control edge stays (16 tests).

The switch was checked against the outputs produced before label edges existed. Rebuilt under `pre_label`, the Phase 4 claim table is identical to the original (1,047,834 claims, every column equal). The Phase 5 hybrid check gives identical results on all 34 development questions, and all 34 context packages have the same digests as before. Under `full`, the scorer's internal checks pass (the single-claim scorer equals the graph-wide table on every checked pair), the graph retriever re-scores all 174 of its claims to the Phase 4 values, and the context packages are deterministic across processes (34 of 34).

**Claim tables, pre-label → full** (`data/processed/eval/configuration_compare.json`):

| Family | Claims | New in full | Held by both, score higher | Held by both, score lower |
|---|---|---|---|---|
| Interaction | 16,188 → 20,112 | 3,924 | 2,536 | 0 |
| Adverse reaction | 1,012,432 → 1,021,230 | 8,798 | 45,600 | 0 |
| Contraindication | 19,214 → 20,506 | 1,292 | 308 | 0 |

No claim disappears and none scores lower: label edges only add evidence, and noisy-OR can only rise. The new claims are supported only through label edges, and all of them score above 0.

*Claim-score distribution on the full graph (config .6).* No claim reaches 1.0. Quantiles over claims with a positive score:

| Family | Claims > 0 | p10 | p25 | Median | p75 | p90 | p99 | Largest score (claims holding it) | Claims ≥ 0.95 | Claims at exactly 0.95 | Top-100 set with ties |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Interaction | 20,112 | 0.342 | 0.342 | 0.617 | 0.799 | 0.950 | 0.990 | 0.99405 (17) | 4,329 | 2,457 | 503 |
| Adverse reaction | 537,832 | 0.090 | 0.192 | 0.334 | 0.435 | 0.737 | 0.980 | 0.98882 (1) | 38,118 | 8,105 | 100 |
| Contraindication | 20,506 | 0.881 | 0.881 | 0.881 | 0.881 | 0.881 | 0.994 | 0.99405 (230) | 1,447 | 1,140 | 230 |

With the label weight at 1.0, the top-100 sets with ties were 4,194, 38,118 and 1,370 claims, every one at 1.0. Now claims supported by more sources rank above claims supported by one label sentence: the largest score, 0.99405, is a DrugCentral edge (0.881) combined with a definite label edge (0.95). Exact ties remain, and the change does not remove them. Of claims ≥ 0.95, those at exactly 0.95 rest on definite label evidence alone (or on several label edges, which the per-source cap holds at one edge's value), and a weight below 1 does not separate them from each other. The other tie blocks come from the discrete rule values: 486 interaction claims tie at 0.98964 (a label edge with a DrugCentral "avoid combination" or "critical" edge), 18,160 contraindications at 0.881 (DrugCentral alone) and 230 at 0.99405 (DrugCentral and a definite label edge). Adverse reactions, whose FAERS evidence strength is continuous, have 448,732 distinct scores and no tie in the top 100. These ties record equal evidence under the rules, not saturation (see *Tie blocks are a property of the sources*). The per-source cap now lowers 3,575 interaction claims (2,487 at weight 1.0) and 7 contraindications (4).

*Tie blocks are a property of the sources (decision 2026-12-31).* The remaining ties are not a defect of the model. A source that rates every assertion of a kind at one level produces claims with identical evidence. DrugCentral records a contraindication without any grade, so every DrugCentral-only contraindication carries the same c(e) = 0.881. A definite label sentence carries no further strength information the rules can read, so every claim resting on one is at 0.95. DrugCentral interaction risk levels take five values, so claims combining a label edge with an "avoid combination" or "critical" DrugCentral edge all reach 0.98964. Within such a block the sources give no ground for preferring one claim to another, and the scores say exactly that. Ordering within a block is therefore arbitrary by design, and the ties are not broken: a tie-break (by number of sources, path count or name) would present an ordering that the evidence does not contain. Rankings report ties as ties (top-k sets include every claim tied with the k-th score). Where a retrieval cut-off falls inside a block, the graph retriever and the hybrid take its members in claim-key order, which serves reproducibility only and carries no meaning. Adverse reactions show the contrast: their FAERS evidence strength is continuous, and their top 100 has no tie.

*Sensitivity analysis (`sensitivity.json`, `sensitivity_pre_label.json`; sensitivity .6, confidence .6).* The source-weight ranges now stay below 1 by design (decision 2026-12-31): DrugCentral [0.7, 0.95] and SIDER [0.6, 0.95], previously [0.7, 1.0] and [0.6, 1.0]. The upper bound is the highest weight in the model, the label's, so no curated source is drawn above the label tier. With the old ranges the invariant held only because DrugCentral's and SIDER's recency happens to be below 1, and a sampled weight of 1.0 still asserted a perfectly reliable source. `sensitivity.py` now refuses a weight range that reaches 1, and the test suite checks the ranges (7 tests). At baseline the recomputed c(e) equals the stored confidence on every edge and the scores equal the claim table. No admissible setting produces an edge or a claim at 1.0 (largest edge confidence 0.95 on the full graph, 0.930 on the pre-label graph; largest claim score 0.9965). With DrugCentral's weight capped at the label's, the ranking constraint rejects the same draws in both configurations: each has 482 admissible settings (1 baseline, 181 one-at-a-time, 300 joint from 508 draws), and the 300 joint draws are identical, so the two configurations are compared on the same settings.

Order of the ablations by effect, settings that keep the baseline order:

| Family | Pre-label (.6) | Full, label weight 1.0 (.5) | Full, label weight 0.95 (.6) | Same 300 joint draws: pre-label / full (.6) |
|---|---|---|---|---|
| Interaction | 463 / 482 | 176 / 482 | 432 / 482 | 285 / 251 |
| Adverse reaction | 482 / 482 | 176 / 482 | 482 / 482 | 300 / 300 |
| Contraindication | 482 / 482 | 175 / 482 | 482 / 482 | 300 / 300 |

The weight-1.0 column is the earlier run (sensitivity .5, before the ranges were narrowed). None of its joint draws kept the baseline order, because every draw sets the definite-certainty strength below 1.0 and so breaks the tie block on which that order rested; the 176 settings that kept it were one-at-a-time settings that leave that strength at baseline. At 0.95 the stability is close to the pre-label graph's: adverse reactions and contraindications keep their order in every setting, and interactions in 90% (pre-label 96%). The baseline order itself is a property of the graph: for adverse reactions it is the pre-label order (best-path-only, ROR evidence, flags, absence). For interactions it becomes best-path-only, per-source cap, de-duplication (pre-label: cap, best-path-only, de-duplication), and for contraindications de-duplication before flags (pre-label: flags first), because label edges add evidence groups and duplicate assertions. The definite-certainty strength remains the most influential single parameter, through the tie blocks: one-at-a-time it lowers interaction Jaccard@20 to 0.032, because the interaction top 20 lies inside the 486-claim block.

*The threshold s\* ≈ 0.927 for definite-certainty strength.* For contraindications this parameter has a point where the qualitative ordering changes, not only the ranks. A contraindication resting on one definite label sentence scores w_label × s = 0.95 s; one resting on DrugCentral alone scores w_DrugCentral × recency_DrugCentral = 0.9 × 0.979 = 0.881. The two blocks (1,140 and 18,160 claims) are equal at s\* = 0.881 / 0.95 = 0.927. Above s\*, label-only contraindications rank above DrugCentral-only ones; below it, the whole label block falls beneath the DrugCentral block. The baseline (s = 1.0) lies above s\*, and the sensitivity range [0.9, 1.0] straddles it. One-at-a-time, Spearman stays at 1.000 for s ≥ 0.933 and drops to 0.089 at s = 0.917 and 0.900, with top-1000 overlap 0.016. In the joint draws, where the DrugCentral weight and recency also move s\*, the swap occurs in 2 of 300 (Spearman 0.089 in both, at least 0.884 in every other). s\* is therefore a stated property of the configuration: a definite label contraindication outranks an ungraded curated one only while the definite-strength value lies above the ratio of the two sources' effective weights, and any recalibration of either must say on which side it falls. The same comparison holds for the 65 DrugCentral-only interaction claims at 0.881 against the 2,457 label-only interactions at 0.95.

**Development questions, pre-label → full** (34 questions, 375 claims in both; diagnostic only, the gold question set is Phase 6's):

| | Pre-label | Full |
|---|---|---|
| `graph_and_text` / `graph_only` / `text_only` claims | 176 / 89 / 110 | 198 / 73 / 104 |
| Graph-held claims with text support | 66.4% | 73.1% |
| Text-supported claims the graph holds | 61.5% | 65.6% |
| Mean α (range) | 0.627 (0.365–0.810) | 0.666 (0.365–0.826) |
| Questions with E = 0 / with no claim | 4 / 1 | 4 / 1 |
| Top-ranked claim unchanged | | 29 of 34 |

Two mechanisms produce the change. First, 10 claims that only the text supported are now held by the graph (`text_only` → `graph_and_text`), and no `graph_only` claim gains text support: text support depends on passages, which the configuration does not change. Second, in five open-ended questions whose candidate lists are capped ("Which drugs cause QT prolongation?", "what does warfrin interact with", "Is placebo associated with headache?", "Which drugs should not be taken with simvastatin?", "What are the contraindications for metformin?"), 35 claims are displaced by 35 others that score higher through label edges (29 of them `graph_and_text`, 2 `graph_only`, 4 `text_only`); with the label weight at 1.0 the displaced claims were 55. E rises in 18 questions and falls in none, so α rises in the same 18 and shifts weight to the graph, which is what α(q) is designed to do with stronger graph evidence. E no longer saturates: it is at least 0.95 in 13 questions and at most 0.994 (at weight 1.0 it was exactly 1.0 in 11). Context-package markers change accordingly: `risk_level_disagreement` falls from 16 to 14 (10 at weight 1.0), because in the open interaction questions some DrugCentral claims with conflicting risk levels drop out of the 15-claim package. `indicated_and_contraindicated` rises from 3 to 5 and `absence_evidence` from 2 to 3. The graph retriever re-scores all 174 of its claims to the Phase 4 values, and the 34 context packages are deterministic with no problems.

As Phase 5 anticipated (*Label-derived edges are deliberately absent from the graph*), adding the label tier moves the channels towards each other: the share of text-supported claims the graph holds rises from 61.5% to 65.6%. The vector channel's exclusive evidence shrinks to 104 claims. This is the comparison Phase 6 reports with retrieval metrics on the gold question set.

## Evaluation

All extraction scores below are computed on the test half of the stratified gold group (26 annotated sentences of the 75 planned; see the sample-size caveat above), never on the calibration half. Negation and certainty are reported on the test half alone and on the test half plus the negation supplement.

> **[SLOT: mention detection]** Precision, recall and F1 per entity type, exact and overlapping spans, for dictionary only, scispaCy only (mapped to types), and the combined pipeline. Effect of the false-positive rules (with and without suppression).

> **[SLOT: normalisation]** Accuracy of identifiers for correctly detected mentions, per type and per cascade method (exact, variant, fuzzy, embedding); share of gold mentions annotated NONE and how often the pipeline correctly leaves them unmapped. Effect of including or excluding drug names from outside the Prescribable subset. **Limitation (2026-12-29):** the gold identifiers were assigned by a language model with no human verification, so these figures measure agreement with that model and have no independent reference. They may also overstate accuracy where the model and the pipeline share string-matching errors. State this alongside every normalisation figure and in the paper's limitations (see *Limitation: normalisation has no independent reference* above).

**DDIExtraction 2013 (step 2.7; `src/extract/ddi2013_score.py`).** DDIExtraction 2013 is an independent human-annotated reference, so these are measured scores; it covers drugs and interactions only. Neither the detector nor the rules were tuned on it. Its entity offsets are end-inclusive and were converted to end-exclusive (checked on all 18,442 continuous entities).

*Subtask 1: drug mention detection* (NER test set: 665 sentences, 686 entities: drug 351, group 155, drug_n 121, brand 59). *drug* and *brand* count as drug mentions, *group* as our DRUG_CLASS, and *drug_n* is scored for detection only (plan §2). Spans are matched one to one regardless of type.

| System | Match | All P / R / F1 | DrugBank F1 | MedLine F1 |
|---|---|---|---|---|
| Dictionary (step 2.3, with false-positive rules) | exact | 0.854 / 0.682 / 0.759 | 0.820 | 0.707 |
| | overlap | 0.887 / 0.708 / 0.788 | 0.852 | 0.734 |
| scispaCy CHEMICAL | exact | 0.705 / 0.637 / 0.669 | 0.749 | 0.613 |
| | overlap | 0.797 / 0.720 / 0.757 | 0.838 | 0.699 |
| Combined | exact | 0.743 / 0.816 / 0.778 | 0.858 | 0.720 |
| | overlap | 0.780 / 0.857 / 0.817 | 0.907 | 0.751 |

Combined recall by gold type (overlap): drug 0.960, drug_n 0.893, brand 0.729, group 0.645. Group mentions found by DRUG_CLASS spans specifically: 64 of 155 (0.413; DrugBank 0.600, MedLine 0.278). As in the label corpus, scispaCy adds recall (0.708 to 0.857) at a cost in precision, and class mentions are the weakest type.

*Subtask 2: interaction detection and typing, gold entities given* (DDI test set: 1,299 sentences, 5,716 pairs, 979 positive: effect 360, mechanism 302, advise 221, int 96). The step 2.6 interaction rule was applied to each pair: positive when both entities are in one clause, the sentence has interaction wording, and neither is in the scope of a step 2.5 negation trigger; the type comes from the step 2.6 cues.

| Collection | Pairs (positive) | Detection P / R / F1 | Classification P / R / F1 |
|---|---|---|---|
| All | 5,716 (979) | 0.217 / 0.873 / 0.347 | 0.181 / 0.728 / 0.289 |
| DrugBank | 5,265 (884) | 0.213 / 0.896 / 0.344 | 0.176 / 0.743 / 0.285 |
| MedLine | 451 (95) | 0.284 / 0.663 / 0.397 | 0.252 / 0.589 / 0.353 |

Per type (all, P / R / F1): advise 0.180 / 0.900 / 0.301; effect 0.178 / 0.653 / 0.279; mechanism 0.272 / 0.788 / 0.404; int 0.063 / 0.427 / 0.111. The rule has high recall and low precision. The low precision reflects a genuine limitation of subject-implied pairing, not an implementation fault. The rule was built for label sentences, whose subject is the implied label drug and whose named drugs are usually all partners of it, so it pairs every drug named in an interaction clause. DDIExtraction sentences name several drugs of which only some pairs interact, and pairing by clause cannot tell which. The implementation itself was checked: entity offsets align on all 18,442 continuous entities, and recall of 0.873 shows that the rule finds the interacting pairs it is designed to find. Raising precision needs a different method (a pair-level rule or model), not a correction of this one. The figure measures the rule's transfer to a different sentence style, not its accuracy on label text, which DDIExtraction cannot give.

*Negation, measured indirectly.* Of the 4,737 negative pairs, the rule without its negation condition marks 3,459 positive and with it 3,092: the negation triggers remove 367 false positives (10.6%) at the cost of 13 true positives. Detection precision rises from 0.201 to 0.217 and recall falls from 0.887 to 0.873.

**Relations and context attributes against the gold set (step 2.7; `src/extract/gold_score.py`).** The reference is the frozen first annotation (`gold_first_annotation.json`, SHA-256 recorded in each result file). **Every figure in this paragraph is agreement with accepted LLM output, not measured correctness**: the mentions, relations and attributes of G006–G050 are the accepted LLM pre-annotation, with no independent human check yet (*An independent reference is still obtainable*, above). Relations are compared per sentence as (type, subject, object), with the label drug as one end and character spans matched by overlap for the others; identifiers are not compared, so normalisation does not affect these scores. Rules were revised on the calibration half only; the scores below are from the test half, scored once with the rules frozen (context v2, relations v2).

| Split (sentences) | Relations (gold) | Precision [95% CI] | Recall [95% CI] | F1 |
|---|---|---|---|---|
| Test (26) | 36 | 0.913 [0.732, 0.976] | 0.583 [0.422, 0.729] | 0.712 |
| Calibration (24), for reference | 49 | 0.862 [0.694, 0.945] | 0.510 [0.375, 0.644] | 0.641 |

Test half by type (P / R / F1, true positives / predicted / gold): CAUSES 0.938 / 0.682 / 0.789 (15 / 16 / 22); INTERACTS_WITH 1.000 / 0.444 / 0.615 (4 / 4 / 9); CONTRAINDICATED_IN 1.000 / 1.000 / 1.000 (2 / 2 / 2); INHIBITS 0.000 / 0.000 / 0.000 (0 / 1 / 3). On the 21 matched test relations, polarity agrees 21 of 21, certainty 20 of 21 (0.952 [0.773, 0.992]), `ddi_type` 4 of 4 and significance 2 of 4. All gold relations are affirmed, so polarity agreement here says nothing about negation (Negation size check, above). Most missed relations on the calibration half trace to mention detection (for example "abuse, misuse, and addiction", "SGLT2", "beta-receptors" and "other potentially hepatotoxic drugs" were not detected), which step 2.6 cannot recover; detection was not changed in this step.

*G001–G005.* These five sentences were annotated by the first annotator from scratch and then corrected against the guidelines after a model review (above); their identifiers, like all others, were assigned by the LLM. They contain 2 gold relations in each half (calibration: 0 of 2 found, 1 predicted; test: 2 of 2 found, 3 predicted). Five sentences estimate nothing; the figures are given only so that the two parts of the gold set are reported separately.

**Relation recall is bounded by mention recall (step 2.8; `src/extract/gold_miss_causes.py`).** Each gold relation missed in step 2.7 was traced to its ends. Every end other than the label drug was looked up, by character overlap, among the mentions of its sentence: a step 2.5 mention the rules can use (*available*), a scispaCy-only mention with no accepted identifier (*NER-only*, waiting for the fuzzy and SapBERT cut-offs of step 2.4b), a mention removed by a false-positive rule, or nothing (*undetected*). Each miss is attributed to its weakest end. The reference is the same first annotation, so these are again agreement figures.

| Split | Gold | Missed | End undetected | End NER-only (step 2.4b) | Both ends available (rule miss) | Type not extracted (TREATS) |
|---|---|---|---|---|---|---|
| Test | 36 | 15 | 8 | 3 | 4 | 0 |
| Calibration | 49 | 24 | 17 | 4 | 2 | 1 |

On the test half, 11 of the 15 misses have an end that the relation rules never see; the rules themselves account for 4, three of them in one sentence (G046). Relation recall is therefore bounded by mention recall, not by the relation rules, and the binding gaps are the detection steps that were deferred. First, the 45,985 scispaCy-only mentions that have no deterministic identifier and wait for step 2.4b ("oral contraceptives", "hepatic dysfunction", "other potentially hepatotoxic drugs", "dibenzazepine derivatives"). Second, strings that neither pass detects ("abuse, misuse, and addiction", "SGLT2", "beta-receptors", "muscarinic receptors", "alpha 2-delta subunit", "dark urine"), mostly receptor and transporter names and reaction phrases outside the dictionaries. With every mention available, the rule misses alone would cap test recall at 32 of 36 (0.889); the measured 0.583 is held down by detection.

## Design decisions across the phase

- **Offsets, not rewritten text.** No step deletes or rewrites label text. Units, mentions and gold annotations all point into the unmodified section strings, so every extracted fact can be shown with the exact passage it came from, which is the evidence Novelty 1 attaches to an edge.
- **Flag and suppress, never delete.** Highlights, tables and repeated text are flagged at segmentation; false-positive mentions are suppressed with the name of the rule. Every exclusion can be counted, audited and reversed.
- **Context rules where a term can be genuine.** Flat exclusion is used only for strings that never denote the entity in label text; terms such as "death" and "pregnancy" are judged in their sentence.
- **Deterministic first, learned second.** Identifiers come from curated vocabularies by exact and rule-based matching; scispaCy is a recall check and SapBERT only proposes candidates. Learned components cannot silently add identifiers before their thresholds are calibrated on gold data.
- **Vocabulary scope recorded, not assumed.** Drug names from outside the RxNorm Prescribable subset are included for recall but marked, so the graph's drug universe can be stated exactly in either form.
- **Licensing.** No MedDRA term list is written to disk; reaction dictionaries and their embeddings exist only in memory.
- **Ties are not broken.** Claims with identical evidence under the rules tie exactly, and the ordering within a tie block is arbitrary by design (step 2.8, *Tie blocks are a property of the sources*). No edge or claim is certain: every source weight, and every weight in the sensitivity ranges, is below 1.
- **Reproducibility.** Fixed seeds per sampling stage; pinned model revisions and package versions; separate environments where library requirements conflict; the extractor's git commit on every mention row; remote lookups (RxNav, model weights) cached on disk.

## Open questions

- **Relation recall is bounded by detection.** 11 of 15 test misses (21 of 24 calibration) have an end with no usable mention (Evaluation). Step 2.4b, which accepts fuzzy and SapBERT identifiers for the 45,985 scispaCy-only mentions, is the next lever on relation recall; detection changes should be judged on Phase 2's own evaluation of detection (the mention-detection slot), not on relation scores.
- **DDIExtraction pairs.** Subject-implied pairing cannot tell which of several named drugs interact (subtask 2 precision 0.217). A pair-level rule (syntactic path between the two drugs) could be developed on the DDIExtraction training set and checked on its test set.
- **Drug–class interaction edges** (resolved 2027-01-01). A 2-edge shape Drug → DrugClass ← Drug now traverses the 2,406 label edges from a drug to a class; it was added before any Phase 6 gold question existed (`phase-4.md`, *Drug-to-class shape*).
- **Provisional label confidence.** The certainty-based evidence strengths (1.0 / 0.8 / 0.5) and the current-version recency rule are starting values chosen before calibration, like the rest of `config/confidence.yaml`; `sensitivity.py` follows the same rules and can vary them. Interactions marked not clinically significant (significance `not_significant`) are not down-weighted.
- **Partners outside the drug universe.** 1,443 interaction relations name a partner with no Drug node (alcohol, grapefruit juice, St. John's wort, and drugs such as cyclosporine, ethinyl estradiol and lopinavir that have no Drug node). Whether to add such partners as nodes is a Phase 3 schema decision. "prothrombin" mapped to an RxCUI and should be checked as a normalisation error.
- **Label ingredient mapped to "ammonia"** (found 2027-01-01). A triamcinolone acetonide injectable label (passage ids beginning `23b3dfe1-6de6-e847-e063-6294a90a3e7e`) has the ingredient RxCUI of ammonia. The Phase 1 label-to-ingredient mapping should be checked for this label and for others like it.
- **Recency carries no per-edge temporal signal.** Label edges have age 0 and every other source has a single date, so the decay acts as one constant per source (see *Recency of label edges is 1*). A per-edge signal would need dated records within a source.
- **Overwritten log.** Running the DDIExtraction mode of `ner_spans.py` on 2026-12-29 overwrote `logs/ner_spans.log` from the step 2.3 label run (the two modes then shared a logger; the DDI mode now has its own). The label output `ner_spans.parquet` is unchanged (266,743 entities), and the step 2.3 figures in this entry were written on 2026-12-24, before the log was overwritten; the scispaCy label run would have to be repeated to regenerate the log itself.

- **Entity type of multi-type spans.** 115,556 spans are found in more than one dictionary, mostly as both CONDITION and REACTION; the section-and-context rule that settles the type belongs to steps 2.5–2.6.
- **Longer suppressed names.** A longer name that is then suppressed can hide a shorter genuine mention (11 spans, e.g. "mycobacterium tuberculosis", suppressed as an organism, hides the condition "tuberculosis"). The matcher could fall back to the next-longest match when a span is suppressed.
- **Word-order variants.** For some strings the fuzzy token-sort score is 1.0 because only the word order differs ("blurred vision" and "vision blurred"); these could become a deterministic variant rule.
- **Size of the test half.** The test half holds 75 sentences, 9 of them containing a negation-list word, so test-half negation estimates will rest mainly on the supplement. Confidence intervals should be reported with every test-half score.
- **Tables.** Adverse-reaction tables (26,877 rows) are flagged but not yet extracted.
