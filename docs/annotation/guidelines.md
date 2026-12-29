# Annotation guidelines: FDA label sentences (Phase 2 gold set)

*Version 0.2, draft pending review (2026-12-23). Later changes are added with their date (§10).*

*2026-12-24: calibration / test split of the stratified group drawn before annotation (§9); you are not told which half a sentence is in.*

*2026-12-24: the lookup sheet now includes drug names outside RxNorm's Prescribable subset (withdrawn and non-US drugs such as indinavir, saquinavir, Coumadin), marked outside_prescribable (§7).*

*2026-12-28: normalisation rulings: human entries for targets, and one identifier per concept for shared-words spans (§7).*

*2026-12-27: five rulings from the first annotator, made after G001–G005 were annotated: endogenous substances are not DRUG mentions, and interacting foods are (§4.1); antagonising or binding a target is a target relation (§5.1); boxed-warning titles are headings (§4.7, §5.2); "monitor for signs of X" asserts that the drug can cause X (§5.2).*

*Changes since v0.1: worked examples separating advice from negated findings (§6.1); "no dose adjustment is needed" is affirmed, not_significant (§6.1); the sample and its negation supplement (§9); annotating in Label Studio, including the attribute_conflict flag (§11).*

## 1. Purpose

These guidelines define how to annotate a sample of about 210 sentences from FDA drug labels (§9). The annotations are the gold standard against which the Phase 2 extraction pipeline is scored: which mentions it finds, how it normalises them, which relations it extracts and whether it gets negation and certainty right. One annotator labels every sentence. A second annotator labels 50 of them independently, so that agreement between people can be reported.

The gold set measures the pipeline, so it must not be shaped by the pipeline. Annotate from the sentence alone. Do not look at pipeline output for these sentences until annotation and adjudication are finished.

## 2. What you see

Each item shows:

- the **label drug** (the ingredient the label is for, e.g. *romidepsin*) and its brand name;
- the **section** and, where present, the **subsection heading** (e.g. *Drug Interactions › 7.2 Drugs That Inhibit CYP3A4 Enzymes*);
- the **target sentence**, which is the only text you annotate;
- the sentence before and after it, for context only.

## 3. General rules

1. **Annotate what the sentence states, not what you know.** If a sentence says only "Monitor INR when co-administered with warfarin", do not add a bleeding reaction because you know warfarin causes bleeding.
2. **The section heading counts as part of the sentence.** A bare list under *Adverse Reactions* ("headache, pyrexia, and phlebitis") asserts that the label drug causes those reactions. A list under *Contraindications* asserts that the drug is contraindicated in those conditions.
3. **Annotate every occurrence.** If "warfarin" appears twice in the sentence, mark both.
4. **Spans are contiguous and do not nest.** Never mark a mention inside another mention.
5. **When unsure, mark it and flag it.** Tick *uncertain* and write a short note. A flagged guess is far more useful than a silent one.

## 4. Mentions

There are five mention types.

### 4.1 DRUG

A specific active substance, named by ingredient, salt, brand or common name.

- Include: *romidepsin*, *PANHEMATIN*, *atorvastatin calcium* (one span), *warfarin*, *rifampin*, *alcohol*, *St. John's wort*, *grapefruit juice*. Treat any substance the label handles as an interacting or causative agent as a DRUG; whether it has a drug identifier is decided later.
- **Foods and dietary agents that interact are DRUG mentions** (ruling 2026-12-27): *cheese*, *grapefruit juice*, *caffeine*, *alcohol*.
- Include the label drug's own name and brand name whenever they appear.
- Exclude: dosage forms and products without a substance (*tablets*, *the injection*), pronouns and generic references (*this drug*, *it*), and pharmacokinetic quantities (*AUC*, *Cmax*, *plasma concentrations*).
- **Endogenous substances are not DRUG mentions** (ruling 2026-12-27): *acetylcholine*, *serotonin*, *bradykinin* and other substances the body makes, named in the sentence as part of a mechanism. Do not mark them.

### 4.2 DRUG_CLASS

A group of drugs named by class, mechanism or effect.

- Examples: *NSAIDs*, *anticoagulants*, *coumarin derivatives*, *strong CYP3A4 inhibitors*, *MAO inhibitors*, *other drugs that prolong the QT interval*.
- Include modifiers that narrow the class (*strong*, *moderate*, *potent*), because the label's advice often depends on them: *strong CYP3A4 inhibitors* is one span.
- Because spans do not nest, *CYP3A4* inside *strong CYP3A4 inhibitors* is **not** marked separately as a TARGET.

### 4.3 TARGET

An enzyme, transporter, receptor or other molecular target mentioned on its own.

- Examples: *CYP3A4* in "romidepsin is a substrate of CYP3A4", *P-glycoprotein*, *OATP1B1*, *mu-opioid receptor*, *histone deacetylase*.
- Typically found in *Mechanism of Action* and *Drug Interactions*.

### 4.4 REACTION

An adverse outcome that the sentence attributes to a drug or a drug combination, or explicitly says it does not cause: a sign, symptom, laboratory abnormality or diagnosis.

- Examples: *headache*, *hepatotoxicity*, *QT prolongation*, *serotonin syndrome*, *elevated ALT*, *decreased platelet count*, *infusion site reactions*.
- Include **direction words** that define a finding (*increased*, *elevated*, *decreased*, *prolonged*): *elevated ALT* is one span.
- Exclude **severity, seriousness, outcome and frequency words** (*severe*, *serious*, *fatal*, *rare*, *common*): in "fatal hepatic failure", mark *hepatic failure*.
- A change in drug exposure is **not** a reaction. "Increased concentrations of romidepsin" is the content of a pharmacokinetic interaction (§5.3), not a REACTION.

### 4.5 CONDITION

A state the patient is in **before or independently of** the drug, which changes whether or how the drug is used, or which the drug treats.

- Examples: *severe hepatic impairment*, *pregnancy*, *breastfeeding*, *history of QT prolongation*, *uncontrolled hypertension*, *known hypersensitivity*, *myasthenia gravis*, *acute porphyria* (as an indication).
- Include **severity and qualifying words** for conditions, because contraindications often hinge on them: *severe hepatic impairment*, *uncontrolled hypertension*.
- Age groups and demographic descriptions (*pediatric patients*, *the elderly*, *females*) are **not** conditions. Do not mark them.

### 4.6 Reaction or condition?

The same word can be either. Ask one question: **is this state caused, or feared, as a result of the drug, or was it there before the drug?**

| Sentence | Mention | Type | Why |
|---|---|---|---|
| "Romidepsin can cause QT prolongation." | QT prolongation | REACTION | Caused by the drug |
| "Avoid in patients with a history of QT prolongation." | history of QT prolongation | CONDITION | Pre-existing |
| "Patients who develop hepatotoxicity should discontinue treatment." | hepatotoxicity | REACTION | Arises during treatment |
| "Contraindicated in patients with severe hepatic impairment." | severe hepatic impairment | CONDITION | Pre-existing |
| "Increased risk of bleeding in patients with thrombocytopenia." | bleeding / thrombocytopenia | REACTION / CONDITION | Bleeding is the risk; thrombocytopenia is the patient's state |
| "In patients with schizophrenia, the most common adverse reactions were somnolence and weight gain." | schizophrenia / somnolence, weight gain | CONDITION / REACTION | Study population versus effects |
| "Hypersensitivity reactions, including anaphylaxis, have occurred." | Hypersensitivity reactions; anaphylaxis | REACTION | Caused by the drug |
| "Contraindicated in patients with known hypersensitivity to romidepsin." | known hypersensitivity | CONDITION | Pre-existing |

### 4.7 Span details

- **Lists.** "nausea, vomiting and diarrhoea" gives three mentions.
- **Shared words.** "hepatic or renal impairment" is marked as one span; write the expanded concepts in the note ("hepatic impairment; renal impairment").
- **Abbreviations.** In "alanine aminotransferase (ALT)", mark only the long form. Mark a standalone abbreviation (*ALT increased*) as written.
- **Do not mark** section cross-references ("[see Warnings and Precautions (5.2)]", "( 7.1 )"), headings, doses or percentages.
- **Boxed-warning titles are headings** (ruling 2026-12-27). A title such as "WARNING: HYPERSENSITIVITY REACTIONS See full prescribing information for complete boxed warning" or "WARNING: POTENTIAL RISK OF MYOCARDIAL INFARCTION WITH LONG-TERM USE" gets no mentions and no relations, even when it names a risk; the risk is annotated in the body sentences that assert it (§5.2).

## 5. Relations

A relation links two mentions, or links a mention to the **label drug**. Most label sentences do not name the label drug ("Avoid co-administration with rifampin"). For these, use the virtual **[LABEL DRUG]** mention, which is available in every item. Annotate a relation only when the sentence, read with its section heading, asserts it.

### 5.1 Relation types

| Relation | From → to | Example |
|---|---|---|
| CAUSES | DRUG → REACTION | "Romidepsin can cause QT prolongation." |
| CONTRAINDICATED_IN | DRUG → CONDITION | "Contraindicated in patients with severe hepatic impairment." |
| INTERACTS_WITH | DRUG/CLASS ↔ DRUG/CLASS | "Avoid co-administration with rifampin." ([LABEL DRUG] ↔ rifampin) |
| METABOLIZED_BY | DRUG → TARGET | "Romidepsin is metabolized by CYP3A4." |
| INHIBITS | DRUG → TARGET | "Romidepsin inhibits histone deacetylase." |
| INDUCES | DRUG → TARGET | "Rifampin is a CYP3A4 inducer." |
| TREATS | DRUG → CONDITION | "Hemin is indicated for acute porphyria." |
| OUTCOME_OF | REACTION → DRUG/CLASS | The reaction that results from an interaction (§5.3) |

**A drug acting on a target is a target relation, not an interaction** (ruling 2026-12-27). When a sentence says that a drug antagonizes or binds a receptor or other TARGET ("trospium antagonizes the effect of acetylcholine on muscarinic receptors", "binds competitively to cholinergic receptors", "binding to the alpha 2-delta subunit"), annotate INHIBITS from the drug to the TARGET. Never use INTERACTS_WITH for it: that relation is only for two drugs or drug classes. Hedged mechanisms keep the relation and record the hedge in certainty ("binding ... may be involved" is possible).

A contraindicated **combination** ("contraindicated with strong CYP3A4 inhibitors") is INTERACTS_WITH with `ddi_type = advise`, not CONTRAINDICATED_IN. CONTRAINDICATED_IN is for conditions only.

### 5.2 Warnings that state a risk

Warnings usually state a risk without a causal verb: "Hepatotoxicity: cases of fatal hepatic failure have been reported." Annotate CAUSES from [LABEL DRUG] to each reaction. Record how certain the statement is with the attribute in §6.2, not by leaving the relation out.

**"Monitor for signs of X" asserts that the drug can cause X** (ruling 2026-12-27). "Monitor patients for signs and symptoms of neurological impairment" and "follow patients closely for signs of respiratory depression and sedation" are annotated CAUSES from the drug (or [LABEL DRUG]) to each reaction, certainty *possible*. Every occurrence gets its own relation, including a reaction that is named once as a risk and again as something to monitor. In an interaction sentence that names the partner drug, the reaction is linked to the partner with OUTCOME_OF instead (§5.3); when the partner is named only in another sentence, use CAUSES from the label drug.

Only the body of a boxed warning asserts its risks; its title is a heading (§4.7).

### 5.3 Interactions

Every INTERACTS_WITH relation gets a `ddi_type`, using the DDIExtraction 2013 definitions so that the two evaluations are comparable:

| ddi_type | Use when the sentence … | Example |
|---|---|---|
| mechanism | describes a pharmacokinetic change (absorption, metabolism, exposure, levels) | "Rifampin increased the concentrations of romidepsin." |
| effect | describes a clinical or pharmacodynamic effect of the combination | "Prolongation of PT and elevation of INR were observed with warfarin." |
| advise | gives a recommendation about the combination | "Avoid co-administration with rifampin." |
| int | states that an interaction exists, with no further detail | "Romidepsin interacts with warfarin." |

If a sentence fits several types, choose in the order **advise > effect > mechanism > int**. Mark advise whenever the sentence recommends something, even if it also describes the effect.

If the sentence names the reaction that the combination produces ("elevation of INR" above), mark it as a REACTION and link it to the **partner** drug with OUTCOME_OF. Do not add a separate CAUSES relation for it.

## 6. Attributes

Every relation carries the attributes below. A REACTION or CONDITION that has no relation (for example, a reaction mentioned only as occurring in the placebo group) carries them too.

### 6.1 Polarity: affirmed or negated

**Negated** when the sentence denies that the relation holds:

- "No interaction was observed with warfarin."
- "Romidepsin did not alter the pharmacokinetics of midazolam."
- "No clinically significant interaction was observed." (also set significance to *not_significant*, §6.3)
- "The incidence of nausea was similar to placebo." (add a note: *placebo*)

Everything else is **affirmed**, including warnings, advice and possibilities.

**The commonest trap: "not" in advice is not negation.** Polarity asks whether the sentence denies that the relation *exists*. Advice against a combination presupposes that the interaction exists, so the relation is affirmed even when the sentence contains "not". Compare:

| | "Co-administration of romidepsin with rifampin **is not recommended**." | "**No interaction was observed** when romidepsin was given with warfarin." |
|---|---|---|
| What the sentence claims | The combination is a problem, so avoid it | The combination was tested and nothing happened |
| Does the interaction exist? | Yes (that is why it is advised against) | No (the finding is the absence of an interaction) |
| Relation | INTERACTS_WITH ([LABEL DRUG] ↔ rifampin) | INTERACTS_WITH ([LABEL DRUG] ↔ warfarin) |
| ddi_type | advise | int |
| Polarity | **affirmed** | **negated** |
| Certainty | definite | definite |
| Significance | significant | unspecified |

Test: rewrite the sentence without the negative word. "Co-administration … is recommended" reverses the *advice* but still talks about the same interaction, so the "not" belongs to the advice, and the relation is affirmed. "An interaction was observed" reverses the *finding* itself, so the "not" belongs to the relation, and the relation is negated.

The same test settles these related phrasings:

| Sentence | Polarity | Why |
|---|---|---|
| "Do not use with strong CYP3A4 inducers." | affirmed (advise) | "Not" belongs to the advice |
| "Should not be administered to patients with severe hepatic impairment." | affirmed (CONTRAINDICATED_IN) | "Not" belongs to the advice |
| "Romidepsin did not alter the pharmacokinetics of midazolam." | negated (mechanism) | "Not" denies the finding |
| "No dose adjustment is needed when co-administered with omeprazole." | affirmed (advise), not_significant | "No" belongs to the recommendation, as in "is not recommended": the sentence advises no action and does not say whether an interaction exists. Same annotation as the variant that reports a measured change ("AUC increased 20%; no dose adjustment is needed", §6.3) |
| "The effect of ketoconazole on romidepsin has not been studied." | affirmed, certainty unknown | "Not" denies knowledge, not the interaction (§6.2) |

**"No dose adjustment" is deliberately not evidence of absence.** Only a sentence that denies the finding itself ("no interaction was observed", "did not alter") is marked negated. A recommendation that no action is needed is marked affirmed, not_significant, so that downstream it is never read as a label stating that the drugs do not interact.

### 6.2 Certainty: definite, possible or unknown

| Value | Typical wording | Example |
|---|---|---|
| definite | causes, occurred, was observed, increased, is contraindicated, list membership in the section | "Headache occurred in 12% of patients." |
| possible | may, can, might, potential, risk of, could, if … occurs | "Romidepsin may cause QT prolongation." |
| unknown | has not been studied, is unknown, cannot be ruled out, data are insufficient | "The effect of strong CYP2D6 inhibitors has not been studied." |

*Unknown* is not the same as *negated*. "Has not been studied" means nobody knows; it does not mean there is no interaction. Mark it affirmed, unknown.

Judge certainty from the sentence's wording only. Whether the text comes from clinical trials or post-marketing reports is recorded automatically from the subsection heading, so do not mark it.

### 6.3 Significance (INTERACTS_WITH only): significant, not_significant or unspecified

- **not_significant:** a change is described but called clinically unimportant. For example, "AUC increased by 20%; no dose adjustment is needed" is affirmed, not_significant. Also use it with negated for "no clinically significant interaction".
- **significant:** the sentence says the change matters, or gives advice because of it (avoid, reduce the dose, monitor).
- **unspecified:** the sentence does not say.

### 6.4 Population (optional)

If a relation holds only for a group named in the sentence ("increased risk of bleeding **in patients with thrombocytopenia**"), mark that CONDITION and link the relation to it in the *population* field.

## 7. Normalisation (second pass)

After mentions and relations are complete, assign each mention an identifier. Drugs, classes, targets and conditions are in the lookup sheet (`data/processed/annotation/lookup_sheet.csv`); reaction terms are found with the search command (`python -m src.extract.annotation_lookup search REACTION "<words>"`), because the project does not write out a list of MedDRA terms. Write identifiers in these forms: `rxcui:11289`, `dc_class:FDA:<code>` or `dc_ddiclass:<id>`, `dc_target:<id>`, `dc_concept:<id>`, `pt:<term>`, or `NONE`.

- DRUG: the RxNorm ingredient (RxCUI). The sheet also lists withdrawn and non-US drugs that are outside RxNorm's Prescribable subset (column *outside_prescribable* = True, e.g. indinavir, Coumadin → warfarin). Use them exactly like any other drug; do not write NONE for a real drug because it is old or not sold in the US.
- DRUG_CLASS and TARGET: the DrugCentral class or target. **For a TARGET, use the human (*Homo sapiens*) entry** (ruling 2026-12-28): DrugCentral lists many targets once per species (rat, cow, guinea pig and others), and the search shows the species in the *detail* column. Choose a non-human entry only when the sentence is about a non-human target, such as a bacterial or viral enzyme, and say so in the note.
- REACTION: the MedDRA preferred term, from the terms that occur in FAERS and SIDER.
- CONDITION: the DrugCentral concept, falling back to a preferred term.

**Where to enter identifiers (2026-12-28).** Use the normalisation sheet, not Label Studio's *norm_id* field: run `python -m src.extract.norm_sheet export`, fill in the *norm_id* column (and *norm_note* for NONE) of `data/processed/annotation/norm_sheet.csv`, save it as CSV UTF-8, and run `python -m src.extract.norm_sheet import`. The import checks every row and then writes the identifiers into the annotations. A shared-words span (§4.7) takes one identifier per concept, separated by "; " (ruling 2026-12-28), e.g. `dc_target:<id of the sodium channel>; dc_target:<id of the calcium channel>` for "sodium and calcium channel". A string that occurs more than once needs to be looked up only once: fill its first row and run `python -m src.extract.norm_sheet fill`, which copies the identifier to the empty repeats.

**Who assigned the identifiers in the 50 shared sentences (2026-12-29).** For G001–G050 the identifiers were not entered by an annotator. A language model chose them with the lookup tool, following the rules of this section, and they were imported without human verification (`src/extract/norm_prefill.py`; build log, Phase 2). If annotation continues beyond G050, the rules below still apply as written.

If nothing fits, write **NONE**. Do not pick the nearest term when it means something different. "Elevated liver enzymes" may match a term exactly, but if the closest available term is narrower (only one enzyme), write NONE and note the closest candidate. Unmappable mentions are expected and are part of what the gold set measures.

## 8. Phase 6 question seed (per sentence)

For each sentence, also answer one question: **could a pharmacist ask a factual question that this sentence answers?** Mark *qa_seed* = yes or no.

If yes, optionally write the question in a line, e.g. "Should romidepsin be co-administered with rifampin?". Also mark whether answering it needs only this sentence (*single-hop*) or a further fact from elsewhere (*multi-hop*), for example a question about romidepsin with ketoconazole needs the fact that ketoconazole is a strong CYP3A4 inhibitor. This lets the Phase 6 question set reuse these labels without reading them again.

## 9. The sample

The sentences come from the six label sections used in Phase 2: boxed warning, contraindications, warnings (both the current *Warnings and Precautions* and the older *Warnings* and *Precautions* sections), drug interactions, adverse reactions and mechanism of action. They are drawn with a fixed random seed in two groups:

| Group | Size | How it is drawn | What it is used for |
|---|---|---|---|
| `stratified` | 150 | 25 sentences from each of the six sections, chosen at random | All extraction scores (mentions, normalisation, relations), plus negation and certainty |
| `negation_supplement` | 60 (30 drug interactions, 30 adverse reactions) | Sentences from those two sections that contain negation-like wording, not already in the stratified group | Negation and certainty scores only |

**Why there are two groups.** A random sample of 150 sentences contains too few negated statements to score negation precisely, but a sample chosen for its negative wording would distort every other score. So the overall extraction F1 is computed on the stratified group alone, while negation and certainty are scored on both groups together, and the build log reports the two estimates separately.

**How supplement sentences are found.** A sentence qualifies if it contains any of: *no, not, without, neither, nor, absence, unchanged, did not, similar to placebo*. This word list was fixed before the pipeline's negation rules were written and is saved with the sample, so that the pipeline is not scored on sentences selected by its own rules. The list is deliberately broad: many qualifying sentences are not negated at all ("is not recommended" is affirmed advice, §6.1).

**Boilerplate is left out of the supplement (rule pinned 2026-12-23).** Many labels repeat stock sentences such as "Because these reactions are reported voluntarily from a population of uncertain size, it is not always possible…", which contain negation words but no relation. A sentence counts as boilerplate when its first 12 words (lower-cased, keeping only the letters a–z and spaces) are shared by sentences in 10 or more different labels, counted over all eligible sentences in the six sections. Boilerplate is removed from the supplement pool only (980 of the 4,727 qualifying sentences, almost all in adverse reactions), and the removed sentences are saved with the sample (`data/gold/negation_boilerplate_excluded.csv`). The stratified group keeps boilerplate, so it appears there in its natural proportion. The rule matches openings exactly, so reworded variants can still be drawn.

**Size check.** Negation recall needs about 50 negated relations to be estimated within roughly ±0.10. After annotation, the negated relations are counted first in the stratified group on its own (23 of its 150 sentences contain a word from the list), then in both groups together. Only if the combined count is below 50 are a further 20 supplement sentences (10 + 10) annotated; they are the next sentences in the saved random order of the pool. Both counts are reported in the build log.

**You will not be told which group a sentence belongs to.** Sentences from both groups are shuffled together, and every sentence is annotated in exactly the same way. Knowing that a sentence was chosen for its negative wording could push an annotator towards marking it negated.

**Calibration and test halves (drawn 2026-12-24, before any annotation).** The 150 stratified sentences are split into a calibration half (75) and a test half (75), balanced by section group and by shared status (`data/gold/gold_split.csv`, `src/extract/gold_split.py`). Pipeline settings that are chosen on annotated data, such as normalisation cut-offs and any tuning of negation rules, are chosen on the calibration half only; extraction scores are reported on the test half. The negation supplement (and any top-up) is never used for calibration: negation and certainty are reported on the stratified test half alone and on the test half plus the supplement. Annotation is the same for every sentence, and the split is not shown in Label Studio.

**Shared sentences.** The 50 sentences double-annotated by the second annotator are drawn at random from the stratified group, so that agreement reflects ordinary label text.

**Reduced annotation set (decided 2026-12-24, before annotation started).** To fit the schedule, annotation covers only the 50 shared sentences (G001–G050, the first 50 in the saved annotation order; task file `ls_tasks_shared.json`), not all 210. Nothing is redrawn or re-split:
- The 50 are a random draw from the stratified group, so the extraction scores remain unbiased; they are simply less precise. The calibration/test split stays as drawn: 24 calibration and 26 test sentences. Extraction scores are reported on the 26 test sentences, with confidence intervals.
- No negation-supplement sentences are annotated. Only 8 of the 50 contain a word from the negation list (4 calibration, 4 test), and several of those will not be negated, so the size check above (about 50 negated relations) cannot be met and the top-up rule does not apply. Negation and certainty are reported as counts with intervals, not as headline scores.
- Section groups hold 4 to 13 sentences each (2 to 7 in the test half), too few for scores per section.
- The second annotator labels the same 50, so every annotated sentence is double-annotated and adjudicated (§10).
- The remaining 160 sentences stay drawn in their saved order. If time allows, annotation continues from G051 under the same rules, and the full design above applies again.

## 10. Double annotation and adjudication

- The second annotator labels the 50 shared sentences **independently**: no discussion and no looking at the first annotator's work until both are finished.
- Agreement is reported as:
  - F1 between annotators for mentions (exact and overlapping spans) and for relations;
  - Cohen's kappa for type, polarity, certainty and significance on the items both annotators marked.
- Disagreements are then discussed and resolved, and the resolved version is the gold standard. Any rule clarified during discussion is added to these guidelines with the date, so the remaining sentences follow it. For this reason the 50 shared sentences are annotated first.

## 11. Annotating in Label Studio

Annotation is done in Label Studio, which runs locally in a web browser. Installation and first use are covered in the separate how-to (`label_studio_howto.md`); the interface is defined in `label_studio_config.xml`. This section says where each part of these guidelines appears on screen. *Checked on Label Studio 1.23.2: the server accepts the configuration, imports the tasks with the [LABEL DRUG] box pre-marked, and exports mentions, per-mention attributes, typed relations and the per-sentence fields. The on-screen positions below still need confirming on first use in a browser.*

| Guideline | On screen |
|---|---|
| Label drug, section, subsection (§2) | Header above the text |
| Context sentences (§2) | Grey text before and after the target sentence; not selectable |
| [LABEL DRUG] (§5) | The text "[LABEL DRUG]" at the start of the target sentence, pre-marked with the grey LABEL_DRUG label. Link relations to it; do not delete or move it, and do not use the LABEL_DRUG label yourself |
| Mentions (§4) | Choose a mention type from the buttons above the text, then drag over the words |
| Relations (§5) | Select the first mention, click the relation icon, then click the second mention; choose the relation type from the list on the arrow |
| Attributes (§6) | Fields that appear when a mention is selected: polarity, certainty, ddi_type, significance, the flags uncertain and attribute_conflict, population, norm_id, note |
| Normalisation (§7) | The *norm_id* field on the selected mention; look up identifiers with the lookup sheet and search command (§7) |
| qa_seed (§8) | Fields under the text, once per sentence: qa_seed, hop type, draft question |

**Attributes sit on mentions, not on arrows.** Label Studio lets a relation arrow carry only its type, so polarity, certainty, significance, ddi_type and population are entered on the relation's **object**: the mention the arrow points to, which is almost always the one that is not [LABEL DRUG]. In "No interaction was observed with warfarin", set *negated* on *warfarin*. If one mention is the object of two relations that need different attribute values, which should be rare, tick **attribute_conflict** on that mention, enter the values for the relation from [LABEL DRUG] (or, if neither relation involves it, the first relation in reading order), and write the other relation's values in the note, e.g. "rel 2 (ketoconazole → warfarin): negated, definite". Do not merge the two into one value. Every mention with attribute_conflict ticked is listed for adjudication, where the second relation's values are entered by hand, and the scoring treats the two relations separately.

**Offsets are recorded by the tool.** Drag exactly over the words of the span (§4.7). Do not include the trailing space or punctuation.

**Save each sentence before moving on** (*Submit*, or *Update* when revising), and use *Skip* only for a sentence that cannot be annotated at all (for example, a garbled table fragment), with a note saying why.

## 12. Quick checklist per sentence

1. Mark every DRUG, DRUG_CLASS, TARGET, REACTION and CONDITION (no nesting, no severity words on reactions).
2. Add the relations the sentence asserts, using [LABEL DRUG] where the drug is implied.
3. Set polarity, certainty and, for interactions, ddi_type and significance, on each relation's object mention (§11).
4. Flag anything uncertain, with a note; tick attribute_conflict where one mention needs two sets of attribute values.
5. Second pass: normalise each mention, or mark NONE.
6. Mark qa_seed.
