# Phase 6 plan: evaluation (draft for approval, 2027-01-01)

Nothing in this plan is built yet. Every number below is either taken from earlier phases' logs or is a
target or estimate, marked as such.

## 0. What Phase 6 must show, and the fixed constraints

Phase 6 measures whether the retrieval context (graph claims plus label passages) contains the evidence
for a drug safety question. It also measures what each novelty contributes. It does not generate or
judge answers (Work 2).

Fixed constraints (user, 2027-01-01, from the Phase 5 requirements):
1. Questions come from FDA label sentences and DDIExtraction 2013 sentences, never from the graph. The
   gold evidence is the source sentence or record the question was derived from.
2. At least one measure lets α act: a fixed context budget split between graph claims and passages,
   and a score threshold for inclusion. Per-question rank metrics are reported but do not test Novelty 3
   on their own.
3. Both graph configurations (`full`, `pre_label`) are evaluated with the existing switch.
4. MedCPT, BGE-base and BM25 are compared inside the pipeline (S_vector from each, background CDF
   recalibrated per model).
5. Target 150 questions, balanced single-step and multi-step (see section 7 on power).

Also from Phase 5: α is tuned on data disjoint from the data it is evaluated on, and the hand-set and
tuned values are both reported. The gold questions are written independently of the 34 development
questions.

## 1. Definitions

- **Single-step question.** Answered by one fact stated in one source sentence about the entities the
  question names. In graph terms this is one edge.
- **Multi-step question.** Answering it needs the source sentence plus a second fact from another
  source record. Typically the sentence states a class- or enzyme-level fact ("strong CYP3A4 inhibitors
  increase romidepsin exposure"), and the question names a member ("romidepsin with ketoconazole"). In
  graph terms this is two edges (mechanism: Drug → Enzyme ← Drug) or three (class-mediated). The gold
  evidence is both records.
- **Answer key.** Every question has a structured key written by a person:
  - the question family (interaction, adverse reaction, contraindication, mechanism);
  - subject and object identifiers (RxCUI, MedDRA PT name, condition or target id, or NONE with the
    text);
  - the gold evidence: the source sentence id (label) or the DDIExtraction sentence and pair id, plus
    the second record for multi-step questions;
  - the expected answer polarity: affirmed, or negated where the source denies the relation.

## 2. How questions are generated, and the manual work

No question is generated from the graph, and no language model writes questions, answer keys or
judgements (section 5). Sampling is scripted; writing the questions and keys is manual.

### 2a. Label-derived questions (target 100: 50 single-step, 50 multi-step)

- **Population.** The Phase 2 gold population definition, with the same six section groups: label
  sentences outside highlights, tables and repeats, 4 to 100 tokens. This excludes the 210 Phase 2
  sample sentences, apart from the question seeds (section 6).
- **Single-step pool.** A fresh stratified random draw (new seed stream), so many sentences per section
  group, ranked and saved. You take them in saved order and answer the guidelines §8 question for each:
  "could a pharmacist ask a factual question this sentence answers, within scope?" If yes, you write the
  question and its key; if no, you skip it. Skips are recorded, so the acceptance rate is reported. (In
  the Phase 2 sample, 30 of 50 were marked as seeds; we do not yet know the rate within scope.)
- **Multi-step pool.** A stratum of interaction, contraindication and warning sentences containing a
  word from a fixed list (inhibitor, inducer, CYP…, P-gp, substrate, and class words such as "MAO
  inhibitors" or "NSAIDs"). The list is written and committed before the draw, as the negation list
  was. This stratum is selected by wording, so results on it are reported separately.
- **Choosing the member drug (second hop).** The member is chosen by rule, not by you:
  - a seeded random choice among the members listed in one named external reference (the FDA table of
    CYP and transporter inhibitors, inducers and substrates for enzyme statements);
  - restricted to drugs with a label in the corpus.

  You then locate the second fact with a plain substring search over label sentences (a new script, not
  one of the evaluated retrievers). If that fact is in no label, the FDA table entry is recorded as the
  second record.
- **Writing rules (added to the guidelines before writing starts):**
  - write the question as a pharmacist would ask it, not by copying the sentence;
  - do not look at graph or retrieval output while writing;
  - questions with one answer or a yes/no answer only; no list questions ("which drugs cause X").

### 2b. DDIExtraction-derived questions (target 50: 25 single-step, 25 multi-step)

- Drawn from the **test split**, which earlier phases used only for scoring, never tuning. The training
  split stays free for a possible pair-level extraction rule.
- **Single-step.** A seeded draw of positive drug–drug pairs. The key comes from the human
  annotation: the pair and the DDI type. You normalise the two names with the lookup tool and write the
  question text.
- **Multi-step.** Pairs in which one entity is a group ("azole antifungals"), instantiated with a
  member by the same rule as 2a.
- **Limit.** DDIExtraction sentences are not in the passage index, so these questions are scored at the
  claim level only (section 4). Passage metrics use label questions only.

### 2c. Tools I build (scripted, logged, seeded)

- the samplers;
- a writing sheet with the lookup tool (guidelines §7);
- the member-selection rule;
- the substring search;
- a key validator. It checks identifier format, vocabulary membership and that the evidence ids exist.
  It never checks against the graph.
- a freeze step that hashes the gold set and commits its manifest.

### 2d. Your time (estimates, not measurements)

| Task | Items | Minutes each | Hours |
|---|---|---|---|
| Screening label sentences | ~170 | 0.5–1 | ~2 |
| Label single-step question and key | 50 | 3–4 | ~3 |
| Label multi-step question, key and second hop | 50 | 6–8 | ~6 |
| DDI single-step (key given; normalise and write) | 25 | 2–3 | ~1 |
| DDI multi-step | 25 | 5–6 | ~2.5 |
| **Core total** | | | **~14–15** |
| Optional: second person checks 30 keys | 30 | 3 | ~1.5 |
| Optional: pooled relevance judging (section 5) | ~40 questions × ~15 passages | 0.5 | ~5–6 |

## 3. Systems, baselines and what each isolates

Every system runs on both graph configurations; passage-only systems are unaffected by the switch and
run once. The vector channel of the hybrid runs with each of MedCPT, BGE-base and BM25 (in-pipeline
comparison).

| System | Isolates |
|---|---|
| BM25 only (passages) | Lexical retrieval without the graph: the floor any method must beat |
| Dense only: MedCPT, BGE-base (passages) | Semantic passage retrieval without the graph |
| Name match (reference row) | Phase 5 showed DDIExtraction retrieval is mostly lexical; this shows how much of the gold set is too |
| Graph only (α = 1) | The KG channel with propagation; what the vector channel adds |
| Fixed hybrid α = 0.5 | The hybrid without adaptivity: the Novelty 3 baseline |
| **Method: adaptive α(q), hand-set** | Phase 5 parameters, unchanged |
| **Method: adaptive α(q), tuned** | α tuned on disjoint folds (section 4), under the same hard constraints |

## 4. Measures

**Per-question (reported, not decisive for Novelty 3):**
- claim Recall@k (k = 1, 5, 10). A graph or text claim matches the key when family, subject and object
  identifiers match.
- passage Recall@k, MRR and nDCG@10 of the gold sentence (label questions only);
- multi-step: all-hops coverage, where both records are retrieved.

**Where α can act (primary for Novelty 3):**
- **Budget measure.** A fixed context budget of B items, where an item is a graph claim (scored
  α·S_graph) or a passage (scored (1 − α)·S_vector). The budget is filled by score, so α sets the
  split. Metric: gold-evidence coverage within B, meaning the gold claim or the gold sentence is in the
  context. B = 10 is fixed now by reasoning (below the 15-claim context package), and coverage is also
  reported as a curve over B = 1…20, so no single B is tuned.
- **Threshold measure.** Include every claim with fused S ≥ τ, with τ global across questions. Because α
  sets the level of S, it matters here. Metrics:
  - the curve of gold coverage against mean context size over a τ sweep, and its area;
  - one operating point with τ chosen on the tuning folds.
- **Context coverage** (CLAUDE.md): the share of questions whose final context package contains gold
  evidence.

**Tuning without a separate held-out split.** 150 questions are too few to set aside a fixed dev split
and still test. I propose 5-fold cross-fitting, stratified by source and step type:
- α parameters and τ are tuned on 4 folds and scored on the 5th, so every question is scored by
  parameters that never saw it;
- hand-set α is untuned and is scored on all 150.

This meets the "disjoint development split" requirement fold by fold. The alternative is a fixed 40/110
split, which costs test power.

**Statistics.** Paired bootstrap 95% intervals over questions (2,000 resamples, fixed seed). Three
primary comparisons are declared now, with Holm correction across them:
- **P1 (Novelty 3):** adaptive α vs fixed 0.5 on budget coverage at B = 10.
- **P2:** method vs the best single channel on context coverage, multi-step stratum.
- **P3:** full vs pre_label for the method, on DDI-derived questions (see section 8, item 6).

Everything else is secondary and reported with intervals, without significance claims.

## 5. Judging correctness without circularity

- **No language model judges anything.** Correctness is mechanical. A retrieved claim is correct if its
  identifiers match the human-written key. A retrieved passage is gold if it is the source sentence (or
  the second record). Both tests are exact and reproducible, and no model output enters them.
- **The key is human.** You write the key from the source, with the lookup tool, without seeing system
  output. It is frozen (hashed) before any system runs on it.
- **Residual shared-vocabulary risk.** Keys and pipeline use the same vocabularies (RxNorm, MedDRA PTs
  from FAERS/SIDER). A vocabulary error common to both counts as correct, the same caveat as Phase 2
  normalisation. A second person checking 30 keys (optional row in 2d) would measure key reliability.
- **What mechanical matching misses.** Other sentences that state the same fact are not gold, so
  passage recall counts only the source sentence and precision is not measurable. Optional pooled
  judging fixes part of this: top-5 from every system is pooled for about 40 questions, shuffled with
  the system hidden, and judged by you as "states the key fact: yes / no". It gives an estimate of how
  much gold-only scoring underestimates, not a replacement metric.

## 6. The question seeds from annotation

The annotation export holds **30** seeded sentences (25 single-hop, 5 multi-hop), not 24. Of these, 28
have a draft question. The drafts for G006–G050 were written by the language model and accepted in
review; G001 and G004 were marked by you and have no draft. I propose:

- **Use the sentences, not the drafts.** The seed sentences were drawn at random from the population,
  so they are legitimate sources. You write the question text and key fresh, because the drafts and the
  sentences' relation annotations are model output.
- **Screen them like any other candidate.** Some look out of scope (for example G010, an indication;
  G045, route of administration), and they go through the same screening.
- **Label their provenance.** They enter as a labelled subset: single-hop seeds to the single-step pool,
  multi-hop seeds (G001, G014, G027, G035, G047) to the multi-step pool. Results are reported with and
  without them, since you have seen the drafts.

If "24" refers to a particular subset, please say which.

## 7. Is 150 enough?

Probably not for the comparison that matters most. For paired yes/no outcomes (coverage), the smallest
difference detectable with 80% power at a 5% two-sided level is about 2.8 × √(p_d / n), where p_d is the
share of questions on which two systems disagree:

| Questions scored | p_d = 0.20 | p_d = 0.10 |
|---|---|---|
| 150 (cross-fitted) | 0.10 | 0.07 |
| 75 (one stratum) | 0.15 | 0.10 |
| 300 | 0.07 | 0.05 |

- **Large gaps** (graph vs dense on multi-step, full vs pre_label) are likely detectable at 150.
- **Adaptive vs fixed α** is the weak point. Phase 5 found α reordered only 4 of 34 development
  questions, so p_d may be well under 0.1, and an effect of a few points is not detectable at 150. The
  budget and threshold measures should raise p_d, but we cannot know by how much before running them.
- **Per-stratum results** (single vs multi, label vs DDI) are descriptive at 150.
- **Going to 300** costs about 14 more hours of your time at the rates in 2d. The cheapest increase is
  more DDI single-step questions, at ~2–3 minutes each, because their keys come from the existing human
  annotation. But they are interaction-only, scored at claim level only, and more lexical.

I suggest building 150 first, running P1 on the cross-fitted scores, and deciding on a second batch
before looking at any other result.

## 8. Ablations

**Fixed in Phase 5 (requirement 4), unchanged:**
- fixed 50/50 hybrid;
- α with only intent, only ĥ, or only E;
- h_g in place of ĥ;
- near-match claims removed;
- verbalised graph edges added to the vector index.

**Novelty 2, fixed in Phase 4 (sensitivity harness):** best path only (no noisy-OR), no de-duplication,
no per-source cap, no flag penalties, no absence evidence, ROR instead of IC025. I propose reporting
best-path-only as the Novelty 2 ablation and the others as secondary.

**Novelty 1: no ablation was fixed.** CLAUDE.md asks for one per novelty. I propose one, declared now,
before any gold exists: *provenance-collapsed*.
- Parallel edges of a pair and type are merged into one edge with the maximum confidence, one per
  fact.
- The per-source structure and the disagreement markers go with them.

This is a new addition, not from Phase 5. Approve it or drop it.

**Phase 5 open items, as declared variants (secondary):**
- support restricted to the claim's own drugs' labels (co-mention in tables);
- BM25 with stemming.

## 9. What the evaluation cannot measure

1. **Answer quality, faithfulness or hallucination.** There is no generator (Work 2).
2. **Evidence beyond the single source record.** Recall is recall of the source evidence. Precision,
   and the relevance of other passages, are unmeasured except in the optional pooled sample.
3. **Whether the facts are true.** The gold is what a label or DrugBank-era sentence says; labels can be
   wrong or outdated.
4. **Calibration of the confidences (Novelty 2).** No labelled set of true and false claims exists, so
   the scores are tested only through their ranking effects, not as probabilities.
5. **The graph's value for facts no label or DDIExtraction sentence states.** Constraint 1 makes
   questions exist only where those sources state the fact. Claims supported only by SIDER, DrugCentral
   or FAERS, and class-mediated inferences no source states, can never be gold. This is intended, but it
   means the graph is rewarded only for facts the text also holds.
6. **A clean full vs pre_label contrast on label questions.** Label edges were extracted from the same
   sentences the questions come from. On label questions the full graph's gain partly measures Phase 2
   extraction recall on the question's own sentence. DDI questions are free of this, hence P3 uses them.
7. **Real question wording.** One person writes from the sentence in view, so wording leans towards the
   source. That favours BM25 and name match. Reported: lexical overlap between question and gold
   sentence, with metrics by overlap tertile.
8. **List-question completeness, negation at scale, temporal behaviour.** List questions are excluded.
   Negated facts appear only at their natural rate (zero in the 50 Phase 2 gold sentences). Recency is
   inert (Phase 2).
9. **Small effects.** See section 7.

## 10. Decisions needed before building

1. **The Drug → DrugClass ← Drug shape.** 2,406 label interaction edges point from a drug to a class,
   and no enabled path shape traverses them. Multi-step label questions about classes will be missed by
   the graph structurally. If the shape is added after the gold is scored, that is tuning on the test
   set. Decide now: add it (a Phase 4 shape change, then rebuild) or keep it and report it as a limit.
   I recommend adding it first.
2. The provenance-collapsed ablation (section 8).
3. Cross-fitting vs a fixed 40/110 split (section 4).
4. B = 10 and the three primary comparisons (section 4).
5. What "24 seeds" refers to (section 6).

## 11. Steps (each committed and pushed, logged)

- **6.0** This plan; after approval, `config/eval.yaml` with every choice above (the pre-registration),
  committed before any gold exists.
- **6.1** Samplers, the multi-step word list, the member rule and reference table, writing sheets.
- **6.2** Question writing (you), the key validator, second-person check (optional). Freeze and hash.
- **6.3** Harness: every system × configuration × vector model, with per-model S_vector background.
  Rankings stored.
- **6.4** Metrics, budget and threshold measures, bootstrap; cross-fitted α and τ tuning.
- **6.5** Ablations.
- **6.6** Optional pooled judging.
- **6.7** `docs/build_log/phase-6.md`.
