# Phase 6: Evaluation

*Progress log, started 2027-01-01. Steps 6.0 and 6.1 are complete; the gold questions are being written. No
evaluation result exists yet. The protocol is `config/eval.yaml`; the approved plan is
`docs/eval/phase6_plan.md`.*

## Step 6.0: Protocol fixed before any gold question

The evaluation protocol was written as a configuration file and committed before any source sentence was
drawn (`config/eval.yaml`, version `eval-2027-01-01.1`). It fixes:
- the question sources and targets;
- the systems, graph configurations and vector models;
- the measures, including the two in which α can act: a context budget of 10 items, and a global score
  threshold;
- five-fold cross-fitting for tuning;
- the three primary comparisons with Holm correction;
- the ablation set.

It also fixes a stopping rule: after the 150 questions are built, only the first primary comparison (adaptive
against fixed α on budget coverage) is computed, and the decision on a second batch is made on that result
alone.

Three changes to the graph or the plan were made first, all before any question existed:
- **Drug-to-class shape.** A new interaction shape traverses the 2,406 label edges from a drug to a class
  (`phase-4.md`, *Drug-to-class shape*).
- **Novelty 1 ablation.** The provenance-collapsed ablation was approved.
- **Inference penalty.** Class-inference interaction paths are scored with a penalty of 0.7, so that a single-sentence class inference ranks below a direct curated interaction (`phase-4.md`, *Inference penalty on class-inference paths*).
- **Member rule.** The rule for choosing the member drug of a multi-step question was changed from the plan's
  external table to label example lists (step 6.1).

## Step 6.1: Source sentences and writing tools

**Questions come from sources, not from the graph.** `src/eval/gold_draw.py` draws the sentences from
which a person writes the questions, and never reads the graph. The draw is deterministic: re-running it
gives byte-identical sheets.

| Pool | Source | Rows drawn | Accepted questions wanted |
|---|---|---|---|
| Seeds | The 30 Phase 2 sentences marked as question seeds | 30 | count toward the label targets |
| Label single-step | Phase 2 gold population (90,714 eligible sentences; 90,504 after excluding the 210 Phase 2 sample sentences), six section groups, random order interleaved across groups | 480 (80 per group) | 50, at most 9 per group |
| Label multi-step | The same population, four section groups, sentences with a class- or enzyme-level marker word (9,467 sentences) | 320 (80 per group) | 50, at most 13 per group |
| DDIExtraction single-step | Test split, positive pairs of two drugs or brands, one per sentence | 120 | 25 |
| DDIExtraction multi-step | Test split, positive pairs with one group entity | 120 | 25 |

- **Marker words.** The list for the multi-step stratum was written from general pharmacology wording
  before the draw: inhibitor, inducer, substrate, CYP, transporter, "drugs that", "other" and similar. It
  is broad, and the writer skips rows where the word is incidental.
- **Sheet contents.** The sheets show each sentence with its neighbours, label drug and section.
- **What is tracked.** The sheets hold source text and are not tracked. A manifest of source ids
  (`data/gold/phase6_draw_manifest.csv`) and the draw counts are tracked.

**Member rule.** A multi-step question names one member of a class or enzyme group that the source
sentence speaks about. The member is chosen by rule, and the fact that it belongs to the group must itself
come from a source.
- The plan named the FDA table of CYP inhibitors, inducers and substrates. It was replaced before any
  question was written. The openFDA pharmacologic class fields do not separate strong from moderate
  inhibitors, while label sentences often list members explicitly ("strong CYP3A4 inhibitors (e.g.,
  ritonavir, clarithromycin, …)").
- The member tool lists up to 10 sentences from other labels that contain the writer's phrase, in a seeded
  order fixed by the question id. The writer takes the member from the first sentence that names one.
- That sentence becomes the second gold record. Because it is a label passage, retrieval of both steps can
  be scored.
- Every tool call is logged, and the validator checks the recorded member sentence against the log.

**Validation.** The validator checks:
- that rows are decided in sheet order, with no cherry-picking;
- answer-key identifiers against the Phase 2 lookup vocabularies (never against the graph);
- the question form, family, polarity and step;
- the member evidence and the section quotas.

A test plants six rule breaks in a scratch copy of the sheets and checks that exactly those are reported
(`tests/test_gold_tool.py`).

## Open questions

- **Question wording.** The writer sees the source sentence while writing, so wording may lean towards
  it. The validator warns when most question words come from the sentence, and the evaluation reports
  results by lexical-overlap tertile.
