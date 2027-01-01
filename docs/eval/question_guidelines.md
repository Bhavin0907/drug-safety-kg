# Phase 6 question-writing guidelines (v1, 2027-01-01)

You write the gold questions and their answer keys. The evaluation scores retrieval against what you
write, so the rules below keep the gold set independent of the system.

## 1. Independence rules (never break these)

- Do not look at graph output, retrieval output, context packages or the development questions while
  writing. Use only the sheet, the source sentence, and the two tools in section 5.
- Do not ask a language model to write, rephrase or check a question or key.
- Write the question as a pharmacist or prescriber would ask it, in your own words. Do not copy the
  sentence. Use the drug names a clinician would use (a brand name is fine if that is how people ask).
- Do not check whether the graph "knows" the answer. A question exists because the source states the
  fact.

## 2. Which sentences become questions

Work down the sheet in row order. For each row, decide **accept** or **skip**.

Accept when all of these hold:
- A pharmacist could ask a factual question that this sentence answers.
- The fact is in scope: a drug–drug interaction, an adverse reaction, a contraindication, a warning
  about a reaction or condition, or a mechanism (target, enzyme or transporter).
- The question has one answer or a yes/no answer. No list questions ("which drugs cause X?").

Skip otherwise, and write a short reason in `skip_reason`:
- `no_fact`: boilerplate, dosing or administration, packaging, or study design;
- `out_of_scope`: an indication, pharmacokinetics without an interaction, or a lab value only;
- `list_only`: only a list question fits;
- `unclear`: you cannot tell what the sentence asserts;
- for multi-step rows only, `no_member`: see section 4.

Quotas: stop accepting from a section group once it reaches its quota (shown in the sheet header);
skip its remaining rows with `quota`. Stop the whole pool when its target is reached.

## 3. Single-step questions

The sentence alone answers the question.

> Sentence (dolutegravir label): "Coadministration with dofetilide is contraindicated…"
> Question: "Can a patient on dofetilide be started on dolutegravir?"

Fill the key:
- `family`: interaction, adverse_reaction, contraindication or mechanism. A warning about a reaction
  is adverse_reaction; a warning about a condition is contraindication.
- `subject_text` and `subject_id`: the drug the question is about (usually the label drug).
- `object_text` and `object_id`: the partner drug, reaction, condition or target.
- `polarity`: `affirmed`, or `negated` if the sentence denies the relation ("no clinically significant
  interaction"). Negated questions are allowed: the gold is still the sentence.

Identifiers, with the formats of the Phase 2 guidelines §7: `rxcui:<n>` for drugs, `pt:<term>` for
reactions, `dc_concept:<n>` or `pt:<term>` for conditions, `dc_target:<n>` for targets. Use `NONE` when
nothing fits, and put the closest candidate in `notes`.

## 4. Multi-step questions (multi pool, and multi-hop seeds)

The sentence states something about a class or an enzyme or transporter ("strong CYP3A4 inhibitors",
"NSAIDs", "drugs that prolong the QT interval"). Your question names one member drug instead, so
answering it needs a second fact: that the member belongs to the class or has the property.

1. Write the property as a short phrase that label text uses, for example `strong CYP3A4 inhibitor` or
   `NSAID`. Put it in `member_phrase`.
2. Run `python -m src.eval.gold_tool members "<member_phrase>" --qid <qid>`. It lists up to 10 sentences
   from other labels that contain the phrase, in a fixed random order for this question. Sentences that
   look as if they name a member (an example list, or "X is a …") come first.
3. Go down the list. Stop at the **first** sentence that names a member having the property at the
   level the source sentence needs ("strong" must be strong):
   - **An example list** ("strong CYP3A4 inhibitors (e.g., ritonavir, clarithromycin)"): the member is
     the first single drug in the list that is not named in the source sentence. Skip class names in
     the list ("azole antifungals") and combinations ("cobicistat-containing products").
   - **A description** ("ketoconazole is a strong inhibitor of CYP3A4"): the member is the drug
     described.

   Record:
   - `member_rank` (the [number]);
   - `member_text` and `member_id`;
   - `second_sent_id` (the id printed with that sentence).

   Sentences that name no member are simply passed; you need no note for them.
4. If none of the 10 sentences names a member, skip the row with `no_member`. Before skipping, you may
   try one other wording of the phrase (for example `CYP3A inhibitor`); the tool logs every call.
5. Write the question about the member:

> Sentence (romidepsin label): "Strong CYP3A4 inhibitors may increase romidepsin concentrations."
> member_phrase: `strong CYP3A4 inhibitor` → first sentence naming a member: "Examples of strong CYP3A4
> inhibitors include azole antifungals (e.g., itraconazole), …" → member: itraconazole.
> Question: "Is it safe to give itraconazole to a patient on romidepsin?"
> Key: interaction, subject romidepsin, object itraconazole; evidence: the romidepsin sentence and the
> example sentence.

## 5. Tools

- `python -m src.extract.annotation_lookup search DRUG "ketoconazole"`: identifier lookup (also REACTION,
  CONDITION, TARGET).
- `python -m src.eval.gold_tool members "<phrase>" --qid <qid>`: sentences naming members (section 4).
- `python -m src.eval.gold_tool status`: progress against the targets and quotas.
- `python -m src.eval.gold_tool validate`: checks every filled row; run it after each session and fix
  what it reports.

## 6. DDIExtraction rows

The sheet shows the sentence with the two annotated entities and the annotated interaction type; the key's
family is always interaction. You normalise the two names (`subject_id`, `object_id`) with the lookup and
write the question. For multi-step DDI rows one entity is a group ("azole antifungals"): follow section 4
to pick the member, and ask about the member. Skip a row if a name cannot be normalised (`NONE`) or the
annotation looks wrong to you (`unclear`, with a note).

## 7. Seed rows

These are the 30 Phase 2 sentences you marked as question seeds. The drafts are hidden: write the
question fresh. Set `step` to `single` or `multi` by the question you write (multi needs section 4).
