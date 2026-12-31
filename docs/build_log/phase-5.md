# Phase 5: Query-Adaptive Hybrid Retrieval (complete)

Phase 5 was completed on 2026-12-29 with retrieval configuration `retrieval-2026-12-29` (passage links `relinked`), on the Phase 4 graph and scores (`provisional-2026-12-28.4`, `paths-2026-12-28.2`, `scoring-2026-12-28`). Every figure below comes from a script listed in the steps table, run at the commit recorded in its output.

Phase 5 builds the retriever that turns a drug safety question into verified retrieval context: graph claims scored by the uncertainty propagation of Phase 4, and passages of FDA label text, fused by a query-adaptive weight (Novelty 3),

  S(d|q) = α(q) · S<sub>graph</sub>(d) + (1 − α(q)) · S<sub>vector</sub>(d),

where α depends on the intent of the query, its estimated hop count (in edges) and the strength of the graph evidence found for it. A fixed-weight hybrid is a baseline, not the method.

## Summary

Phase 5 has two channels and a fusion step, which together produce one deterministic context package per question.
- **Graph channel.** Question entities are linked to graph nodes by a cascade: dictionary, variant, fuzzy and SapBERT stages. Candidate claims are retrieved for each implied claim family, with interaction, adverse reaction, contraindication and mechanism as the four families. Each claim is scored by the Phase 4 propagation, and the re-scored values agree with the Phase 4 claim table for all 171 claims checked.
- **Vector channel.** It retrieves FDA label passages. A passage supports a claim only when identifier links tie it to both of the claim's entities. Its MedCPT similarity is placed on a fixed background CDF, so S_vector is on the same 0–1 scale as S_graph.
- **Fusion.** α(q) is computed from the question alone (intent, ĥ), plus the graph evidence strength E. Hard constraints on its parameters are enforced in the configuration and in the sensitivity analysis.
- **The package.** Every edge carries its full provenance. Sources that disagree are marked, not resolved. Graph facts and unverified passages are rendered in separate sections.

Four findings shape the paper:
- **Silent pipeline failures.** A DrugCentral class-identifier mismatch and the undoing of a deliberate exclusion produced no error, only missing evidence. Both are now protected by regression checks.
- **Disagreement between the channels is partly the pipeline and partly real.** Of 96 graph-only claims, 41 trace to Phase 2 mention processing (6 normalisation, 35 detection) and 8 to label coverage. About half (46, an upper bound) are facts held in curated sources but absent from current label text: the multi-source argument.
- **DDIExtraction 2013 is largely lexical.** A name-match baseline beats all three retrievers, and MedCPT comes third on MRR. The benchmark does not settle the model choice.
- **α moves the level more than the order.** It reorders claims within a question in only 4 of 34 development questions. Phase 6 must therefore test Novelty 3 with a measure in which α can act (Phase 6 requirements, below).

## Design decisions

### Label-derived edges are deliberately absent from the graph

At this stage the knowledge graph holds no edges derived from FDA label text. Its relationships come from DrugCentral, SIDER and FAERS (Phase 3), while the label text processed in Phase 2 enters the retriever only through the vector and lexical channels, as passages. This is a design choice. It is the condition under which the hybrid retriever can be tested: if every label statement were also a graph edge, the vector channel could only restate what the graph already holds, and no weighting of the two channels could be told apart from a re-ranking of the graph alone. With the label tier held out of the graph, the vector channel reaches evidence the graph does not hold, such as interactions, contraindications and warnings stated only in a label. A gain from fusion can then be attributed to complementary evidence, and the share of retrieved claims that only the text supports can be measured. Label-derived edges (Phase 2 relation extraction) can be added later as a separate source, with their own `edge_id` and provenance, without changing the retriever. The effect of adding them is then an experiment in its own right.

### The vector channel indexes source text, not rendered edges

The dense and BM25 indexes cover FDA label sentences only. Graph edges are not rendered as sentences and embedded, for three reasons:
- it would place the graph inside the vector channel, so that the two scores being weighted would no longer be independent views of the evidence;
- most edges are FAERS 2×2 tables, whose rendering ("X was reported with Y, IC025 = 1.2") is poor input for semantic matching;
- the graph channel already retrieves every edge exactly.

Verbalised curated edges (SIDER and DrugCentral) are kept as an optional ablation for Phase 6. Node names and synonyms are embedded only for entity linking (the Phase 2 dictionaries, with SapBERT as fallback), which locates the graph nodes a question mentions and is not a retrieval channel.

### Embedding model: MedCPT

Passages are embedded with MedCPT (Jin et al. 2023), a biomedical retriever with separate query and article encoders, trained contrastively on PubMed search logs. The article encoder takes a title and a text. The title of each passage names the drug and the label section, so that a sentence such as "Each bottle contains 10 grams" is retrievable by drug name. SapBERT, trained on entity names rather than sentences, is used only for linking. A general-purpose encoder (BGE-base) is the comparison model in the retrieval check on DDIExtraction 2013. On that benchmark MedCPT came third of three on MRR, behind BM25 and BGE-base (step 5.8). The benchmark is largely lexical and does not settle the choice; MedCPT remains the encoder until the in-pipeline comparison on the Phase 6 gold set, which is a Phase 6 requirement.

### Query intent and hop estimate: rule-based

Intent (interaction, adverse reaction, contraindication, mechanism) is estimated by rules: mainly from the types of the linked entities, with a small cue lexicon. The output is a distribution over intents rather than a single label. Hop count is estimated in edges from the entity types and cues, and the edge count of the shortest graph evidence actually found is recorded beside it. Rules are transparent and need no labelled questions, but they may miss paraphrases. A learned classifier would need labelled questions, and the only ones planned are the Phase 6 gold set, so training on them would leak the evaluation set.

### The weighting function and its constraints

α(q) = α<sub>min</sub> + (α<sub>max</sub> − α<sub>min</sub>) · σ(b<sub>0</sub> + Σ<sub>i</sub> p(i|q) b<sub>intent,i</sub> + b<sub>h</sub>(ĥ − 1) + b<sub>E</sub> E),

where p(i|q) is the intent distribution, ĥ the estimated hop count and E the strongest graph claim score among the candidates (0 if no graph evidence is found). The bounds keep both channels active. The parameters are set by stated reasoning in Phase 5 and tuned on a disjoint development split in Phase 6, and both settings are reported. Three sign constraints encode the reasoning: b<sub>h</sub> > 0 (a single passage rarely chains facts across several edges), b<sub>E</sub> > 0 (stronger graph evidence earns more weight), and an ordering of the intent priors, interaction and contraindication above adverse reaction above mechanism (by the coverage of curated graph evidence for each). As with the evidence ranking in Phase 4, these are hard constraints: the retriever refuses a configuration that breaks them, and the sensitivity analysis rejects such parameter settings instead of warning about them.

### Mechanism claims

Phase 4 scores interaction, adverse-reaction and contraindication claims. Phase 5 adds a mechanism family (Drug–Target edges marked as mechanism of action, and Drug–DrugClass membership in mechanism and established pharmacologic classes), scored with the same path-scoring code, so that mechanism questions have a graph score.

## Steps

### Step 5.1: Passage corpus

The passage corpus (`src/retrieval/corpus.py`) holds one passage per FDA label sentence from Phase 2. The 125,423 label units of Phase 2 include 109,898 sentences; headings and titles are not passages. The 2,501 sentences marked as repeats of another sentence of the same label are dropped, which leaves **107,397 passages from 1,001 labels**. Passage text is the unmodified sentence, and each passage keeps its label set ID, SPL ID, version, effective date, section and character offsets, so that a passage carries the same provenance on the text side as an edge does on the graph side. For the article encoder, each passage gets a title made of its ingredients, section and subsection (for example *doxorubicin | Drug Interactions: Concomitant Use of 6-Mercaptopurine*). A sentence that does not name its drug, such as a dosage or packaging statement, can then still be retrieved by drug name.

| Section group | Passages |
|---|---|
| Warnings (warnings and precautions, warnings, precautions) | 53,330 |
| Adverse reactions | 31,997 |
| Drug interactions | 12,253 |
| Contraindications | 3,751 |
| Boxed warning | 3,679 |
| Mechanism of action | 2,387 |
| **Total** | **107,397** |

Three kinds of passage are kept but flagged, so that they can be filtered or ablated later:
- Highlights of Prescribing Information (8,054), which summarise the full text;
- table rows rendered as text (6,720, e.g. *Hematoma 35 (1.3) 76 (2.8)*);
- sentences from combination-product labels (1,914), which may concern either ingredient.

Label effective dates range from 2019-12-18 to 2027-01-01; 47 passages come from labels whose effective date is later than the build date (2026-12-29), as published by openFDA.

**Links to the graph.** Passages are linked to graph nodes in two ways, and the links are stored in a separate table. First, every passage is linked to its label's ingredients: all 107,421 such links resolve to `Drug` nodes. Second, each Phase 2 mention in the sentence is linked through its normalised identifiers. The 15,085 mentions removed by the Phase 2 false-positive rules and 1,826 mentions inside cross-references (such as *[see Warnings and Precautions (5.5)]*) are excluded, and 50,949 mentions that Phase 2 left unmapped are counted but not linked. Several identifiers of one mention often resolve to one node (for example, a MedDRA term and a DrugCentral concept for the same condition), so links are collapsed to one per mention and node. A mention counts as ambiguous only if it resolves to more than one distinct node.

| Linked node label | Links | In the graph | Distinct nodes | Passages linked | Ambiguous links |
|---|---|---|---|---|---|
| Reaction | 134,318 | 134,318 | 3,514 | 49,347 | 0 |
| Condition | 125,502 | 123,517 | 1,773 | 46,622 | 2,262 |
| Drug | 92,772 | 84,784 | 1,086 | 52,715 | 736 |
| DrugClass | 26,691 | 26,691 | 436 | 14,023 | 13,238 |
| Target | 8,307 | 8,307 | 309 | 3,483 | 5,270 |

85,643 passages (79.7%) mention at least one graph node besides their own label's drug; the other 21,754 can be retrieved only through text similarity, never through a graph link. Drug mentions outside the graph (7,988 links) name drugs outside the SIDER-based drug universe. Ambiguity is concentrated in classes and targets. In DrugClass it mostly reflects one concept held in several vocabularies: *MAO inhibitors* resolves to the FDA class, the MeSH class and the DrugCentral DDI class of the same name. In Target it reflects several organisms: *renin* resolves to six DrugCentral targets.

*Identifier mismatch, found and fixed in step 5.3.* Phase 2 names a DrugCentral DDI class by its numeric `drug_class_id` (e.g. `dc_ddiclass:7740`), whereas Phase 3 keys the class node by its name (`dc_ddiclass:Monoamine Oxidase Inhibitors`). In the first build of the corpus, all 2,263 mentions of DDI classes therefore failed to resolve. These are the classes that carry DrugCentral's class-level interaction assertions, so a question about *MAO inhibitors* would have missed exactly the edges that answer it. The resolver now maps one form to the other through the DrugCentral class table, and every DrugClass link resolves. Phase 2 outputs are unchanged. The figures above are from the corrected build.

This was a silent failure. Nothing raised an error and no count looked implausible: the 2,263 links were stored with `in_graph = false`, like the drug mentions that genuinely lie outside the drug universe. The cost would have shown only as absent evidence, for exactly the class-level questions the graph was built to answer: the class-mediated interaction shape of Phase 4 (Novelty 2) starts from these nodes. It was found only because a development question about *MAO inhibitors* was checked against node keys looked up independently in the graph. Two lessons carry into the rest of the phase. First, an identifier that fails to resolve must be counted by cause (outside the universe, or not matched), not merely flagged. Second, every link stage is checked against expectations derived independently of its output.

The corpus report now counts unresolved identifiers by scheme. After the fix, two causes remain:
- **7,988 drug links** name drugs outside the drug universe.
- **1,985 condition links** carry a MedDRA term from SIDER's indication table that has no Condition node: 73 terms, such as *epistaxis* and *fall*. None of these terms survives the Phase 3 load filters. 52 terms (1,405 links) appear in SIDER only as `NLP_precondition` rows, which Phase 3 excluded on purpose because they are not indications (Phase 3, decision 4). The other 21 (580 links) occur only with drugs outside the universe. These are deliberate exclusions, not a mismatch. 1,977 of the 1,985 spans are also linked as reactions. A span typed both as a condition and as a reaction (such as *diarrhea*) is linked as both, and the query intent decides which link a claim uses. Passages are not loaded into Neo4j, so the graph schema is unchanged.

### Step 5.2: Dense and BM25 indexes

**Dense index** (`src/retrieval/dense_index.py`). Each passage is embedded by the MedCPT article encoder (revision `d05a736`) as the pair (title, text), taking the final-layer [CLS] vector, as in the model card. Similarity is the inner product, since MedCPT vectors are not normalised; their norms range from 8.19 to 9.45. Passages are a median of 40 tokens long. 78 passages exceed the encoder's 512-token limit and are truncated. The longest, 2,713 tokens, is a table rendered as one sentence. Encoding ran on CPU in 27.7 minutes, over passages sorted by length, and was written in resumable shards. The index is an exact 107,397 × 768 matrix; at this size no approximate nearest-neighbour structure is needed. Queries are embedded by the paired MedCPT query encoder (revision `d83a36c`, at most 64 tokens).

**BM25 index** (`src/retrieval/bm25_index.py`). The same passages are indexed as title plus text with bm25s 0.3.18 (Lucene variant, k1 = 1.2, b = 0.75). Text is lower-cased and split into words of at least two characters, with the English stopword list and no stemming. The vocabulary has 21,924 terms; passages have a median of 19 tokens after stopword removal, and none is empty. The index builds in 2.2 seconds.

**Smoke queries.** Four hand-written questions were run against both indexes, followed by two queries about drugs without a label, to inspect behaviour rather than to measure it. These observations shaped the later steps, and three of them belong to the motivation for a hybrid retriever.
- **Drugs in the graph without a label: the label coverage limitation of Phase 1.** Phase 1 found an FDA label for 1,074 of the 1,321 SIDER drugs (81.3%); the rest are mostly discontinued or marketed only outside the United States. These are the first observed consequences of that limitation. Rofecoxib, withdrawn in 2004, is in the graph with 206 SIDER side-effect edges, 1,000 FAERS edges, 15 indications and 10 targets, but no label passage names it. For *What adverse reactions does rofecoxib cause?*, the dense index returns postmarketing sentences from the regorafenib and roflumilast labels, two unrelated drugs whose names begin with the same letters. Cerivastatin (110 SIDER and 108 FAERS edges, 6 contraindications) fares the same way: the dense index returns the pitavastatin label. For these drugs, only the graph holds evidence, and a text-only retriever returns another drug's text with no sign that it has done so.
- **Similar drugs: a vector-channel failure that the graph channel does not have.** For *How does omeprazole work?*, all three dense hits are esomeprazole warnings, although the corpus holds three omeprazole mechanism-of-action passages. Omeprazole and esomeprazole (its S-enantiomer) are separate RxNorm ingredients, with separate labels and separate graph nodes, but their text is close in embedding space. The graph channel cannot make this error: it reaches evidence through the drug's identifier (its RxCUI), not through similarity, so a question about omeprazole retrieves omeprazole's edges or nothing. Retrieval by similarity confuses related drugs; retrieval by identifier does not, but it reaches only what the graph holds.
- **Drugs outside the drug universe.** For *What adverse reactions does isotretinoin cause?*, all three dense hits come from the acitretin label, a related retinoid. This miss has a different cause. Isotretinoin is not in SIDER, so it is outside the drug universe on which both the graph and the label download were built (Phase 1), and neither channel holds evidence for it. The graph channel finds no node and can report that. The vector channel returns a related drug's text instead.
- **Lexical versus dense.** On *Does fluconazole increase warfarin levels?*, BM25 returned digoxin interaction sentences that share the words *increase* and *levels*, while the dense index ranked the fluconazole sentence *Dose adjustment of warfarin may be necessary* second. On the metformin contraindication question, both found metformin passages, and only the dense index returned the contraindication itself.

Together, the first two observations show that the channels fail in complementary ways. The vector channel reaches label evidence that the graph does not hold (label-derived edges are absent by design), but it cannot tell related drugs apart and returns text even for drugs it has none for. The graph channel keys on identifiers and so cannot confuse drugs, but it is blind to label evidence and to drugs outside its universe. The observations also lead to two design choices in the fusion step. First, a passage supports a claim only when it comes from the subject drug's own label or mentions the subject drug, as resolved by the links of step 5.1; the vector channel thus inherits the graph's identifier discipline at the claim level. Second, a query whose drug is not in the graph, or has no label passages, is reported as such, rather than answered with a related drug's text. Retrieval quality is measured in step 5.8.

### Step 5.3: Query entity linking

The graph channel starts from the nodes a question names. A missed link therefore yields no graph evidence, and a wrong link yields another drug's evidence. The linker (`src/retrieval/link.py`) maps the mentions in a question to graph nodes through a four-stage cascade, and every link records the stage that produced it and its score.

1. **Dictionary.** The Phase 2 longest-match dictionary search and its false-positive rules (so *placebo* is never a drug). Phase 2 requires a capital letter for brand names, to avoid clashes with common words. A question typed without capitals after its first character carries no case information, so brand names of five or more letters that are not also a reaction, condition, class or target name may match in lower case (*coumadin*).
2. **Variant.** Words that no dictionary match covers are split into phrases at stopwords, punctuation and a list of question and cue words (`non_entity_words`). Each phrase is rewritten by the deterministic Phase 2 rules (plural, abbreviation and word order; *INR* → *international normalised ratio*). One query-specific rule is added. A direction word before a reaction (*raise blood pressure*, *increase the INR*) also yields the directional MedDRA term (*blood pressure increased*, *international normalised ratio increased*). The neutral reading is kept beside it.
3. **Fuzzy.** A remaining word of five or more letters that never occurs in label text is a typo candidate and is matched against drug names (rapidfuzz ratio ≥ 0.85; *warfrin* → warfarin, 0.93). Requiring absence from the label vocabulary keeps real words, such as *interact* (0.80 against *mint extract*), out of fuzzy matching.
4. **Embedding.** What is left of a phrase is compared, using the Phase 2 SapBERT model, with the 23,613 non-drug dictionary keys that resolve to graph nodes (cosine ≥ 0.75). As in the dictionary step, a phrase may be read both as a reaction and as a condition, so the best key of each of these two types is accepted (*QT prolongation* → the condition *prolonged QT interval*, 0.96, and the reaction *electrocardiogram QT prolonged*, 0.94).

The fuzzy and embedding thresholds are provisional. They were set by inspecting a few examples and are not calibrated; links from these stages carry their scores, so that later steps can weight them. Links are resolved to node keys as in step 5.1. A target name that resolves to human and non-human targets keeps the human ones. For each linked drug, the linker reports whether the drug is in the graph and whether it has label passages, so that a question about a drug outside the graph or without a label is reported as such, as step 5.2 requires. Embeddings of MedDRA-derived keys are held in memory only, so no MedDRA list is written to disk; the other key embeddings are cached.

**Development queries.** Twenty-four development questions (`config/dev_queries.yaml`) check the rules. Their expected links were written from the meaning of each question and looked up in the graph by name. They are for debugging only: they were written while building the rules, they will stay disjoint from the Phase 6 gold set, and no result on them is reported as an evaluation. The first run passed 20 of 24. Three failures were rule gaps, now fixed:
- the embedding stage kept only the overall top key, so *QT prolongation* became a condition and lost its reaction reading;
- direction words were discarded, so *raise blood pressure* and *increase the INR* linked only to neutral terms.

The fourth failure was an expectation that was too narrow. *Liver damage* linked to the MedDRA term *hepatocellular damage* (0.85), a fair reading the expected list had missed. The term was added to the list after the run, and the file records the revision. After the fixes, all 24 pass. The 61 links are 47 dictionary, 1 dictionary with relaxed case, 3 variant, 2 fuzzy and 8 embedding.

The development questions also show that the linker reports what it cannot link:
- *isotretinoin* resolves to its RxNorm identifier and is reported as outside the graph, instead of being matched to acitretin;
- *rofecoxib* and *cerivastatin* are reported as graph drugs without label passages.

One borderline link, *less effective* → *product ineffective* (0.76), turns an interaction question (*Is clopidogrel less effective with omeprazole?*) into one that also names a reaction. Step 5.4 settles this with the two-drug rule.

### Step 5.4: Query intent and hop estimate

**Intent.** A question's intent is the kind of drug safety fact it asks for: an interaction, an adverse reaction, a contraindication or a mechanism of action. It is estimated by rules (`src/retrieval/intent.py`), because no labelled questions exist to learn from except the Phase 6 gold set, which must not be used for training. Two kinds of evidence vote:
- cue patterns in the question (for example *side effects*, *patients with*, *how does … work*);
- the types of the linked entities. A reaction votes for adverse reaction, a condition for contraindication and a target for mechanism. A span read both as a reaction and as a condition, such as *asthma*, splits its vote.

The intent distribution p(i | q) is the normalised vote. It is a distribution rather than a single label because some questions are genuinely mixed: *propranolol and asthma*, with no cue, receives 0.5 adverse reaction and 0.5 contraindication. A question with no vote at all receives the uniform distribution and is flagged.

**Two-drug rule.** A question naming two drug-side entities (drugs or drug classes) is an interaction question, even when it also names a reaction term, and all probability goes to interaction. The reason is that reduced efficacy, or a reaction that arises from the combination, is an outcome of the interaction, not an adverse reaction of either drug alone. *Is clopidogrel less effective with omeprazole?* therefore receives p(interaction) = 1 despite its reaction link. The votes the rule overrides are kept in the result. The reaction becomes a *qualifier* of the interaction.

**Hop estimate.** The estimated hop count ĥ is the number of edges in the shortest path that could answer the question, given the entities it names and the path shapes enabled in Phase 4:
- a drug pair, a class pair, or a drug with a reaction, condition or target: 1;
- a drug with a class (*sertraline with MAO inhibitors*: Drug → DrugClass — DrugClass): 2;
- a class with a reaction (*Can NSAIDs cause kidney damage?*: DrugClass ← Drug → Reaction): 2.

A qualifier adds no hop. Interaction edges do not reach reaction nodes, and drug → reaction ← drug routes are excluded as interaction evidence (Phase 4). So *bleeding* in *Do warfarin and aspirin together increase the risk of bleeding?* can be matched only in label text, and ĥ = 1. ĥ is estimated before retrieval, from the form of the question. The edge count of the evidence the graph actually holds, h<sub>g</sub>, is measured by the graph retriever in step 5.5. For a drug pair connected only through classes, h<sub>g</sub> = 3 while ĥ = 1.

**Development questions.** Expected intents and hop counts were added to the development questions before the rules were run, together with eight questions written to test intent (34 questions in all, counting three added during the step). The first run passed 32 of 32, but one pass was a tie: *Which drugs should not be taken with simvastatin?* scored 0.5 interaction and 0.5 contraindication, and interaction won only through its position in the list. The check was then made strict, so that a tie no longer counts as a pass. The question exposed a genuine gap: *should not be taken with* names a drug partner, which makes it an interaction cue, although *should not* alone is a contraindication cue. With that cue the question scores 0.67 interaction.

A question added before a further change, *Does warfarin cause bleeding?*, exposed a linking gap. The dictionary reads *bleeding* only as a DrugCentral condition, since the MedDRA term is *haemorrhage*, so the question tied between adverse reaction and contraindication. Following the principle of step 5.3, a dictionary span read as only one of reaction or condition now also receives the best SapBERT key of the other type (*bleeding* → *haemorrhage*, 0.92).

The first version of that change reintroduced *pregnancy* as a reaction in *Is lisinopril safe during pregnancy?*. That is a reading the Phase 2 rule `pregnancy_not_outcome` removes deliberately, because there pregnancy names a population, not an outcome. A reading removed by a Phase 2 rule is now never restored, the same guarantee Phase 2's own normalisation gives, and a regression question checks it.

The episode illustrates a second silent failure mode, after the identifier mismatch of step 5.3: a deliberate exclusion undone by an unrelated fix. The change that restored *pregnancy* was written to add a missing reading to *bleeding* and had nothing to do with pregnancy. Nothing failed, and the restored reading would have entered every pregnancy question as a spurious adverse-reaction vote. It was noticed only by inspecting the links of an unrelated development question. Deliberate exclusions are therefore now protected by regression questions that assert the excluded reading stays absent (`forbid_links` in `config/dev_queries.yaml`). These run with every check, so a later change that undoes an exclusion fails visibly.

After these changes, all 34 questions pass both the linking check and the intent and hop check. All weights and cue lists are provisional, and the development questions remain a debugging aid, not an evaluation.

The intent distributions also show a systematic tilt. Most MedDRA terms in adverse-reaction questions (*diarrhea*, *myocardial infarction*, *rhabdomyolysis*) also name conditions, so these questions typically receive 0.75 adverse reaction and 0.25 contraindication rather than 1.0. This is intended: the residual mass reflects that the same term could, in another question, be a pre-existing condition. α(q) in step 5.6 takes the expectation over the distribution, so the residual affects the weight only through the difference between the intent priors.

### Step 5.5: Graph retriever

The graph retriever (`src/retrieval/graph_retriever.py`) turns the linked entities and the intent estimate into candidate claims. A claim is a triple of family, subject and object, for example (interaction, clopidogrel, omeprazole). Each claim carries:
- its graph score S<sub>graph</sub>;
- the de-duplicated evidence groups behind it, each with its representative path;
- every edge of those paths, with its full provenance (`edge_id`, source, version, date, source reference) and confidence components;
- h<sub>g</sub>, the number of edges in its shortest evidence path.

No answer is generated. Families are retrieved for every intent with p(i | q) ≥ 0.2.

**Scoring.** Every claim is scored by the Phase 4 function (`scoring.score_paths`): path confidence is the product of edge confidences, groups combine by noisy-OR, and each source is capped at its strongest assertion. Phase 4 and Phase 5 therefore cannot disagree on a score. This is checked: a claim that is also in the Phase 4 claim table must re-score to the same value from its live paths, or the run stops. Over the development questions, 161 claims were checked in this way, and all agree.

**Question shapes.** Phase 4 scored drug–drug interactions, drug–reaction claims and drug–condition contraindications. The questions also take forms that Phase 4 did not score, so these are scored from typed path patterns set in the configuration, with the same function:
- **drug–class interaction**, 2 edges. Either the drug's class interacts with the named class (a class-level assertion), or the drug interacts with a member of it.
- **class–class interaction**, 1 edge.
- **class–reaction and class–contraindication**, 2 edges: class ← member → reaction or condition.
- **mechanism**, the new fourth family, 1 edge. These are DrugCentral `TARGETS` edges marked as mechanism of action (1,592 edges, 961 drugs), and memberships of mechanism-of-action and established pharmacologic classes. Other `TARGETS` rows are binding or activity records and are not mechanism evidence: omeprazole's CYP2C9 and CYP1A2 rows are excluded, while its proton-pump inhibition (`INHIBITOR`, c = 0.88) is kept.

A one-entity question (*what does warfarin interact with*) returns that entity's 20 highest-scoring claims. A linked drug outside the graph returns no claims and is reported. A question shape not covered returns no claims and is reported too, as is a drug mention suppressed by a Phase 2 rule (*placebo*).

**Nodes pooled into a claim.** When a drug-side span resolves to several nodes, the paths of all of them are pooled into one claim. For example, *MAO inhibitors* resolves to the FDA, MeSH and DrugCentral DDI classes: these are one concept in several vocabularies, and evidence de-duplication counts shared source records once. Reaction, condition and target nodes are never pooled, because two MedDRA terms are two claims. The first version pooled them. *raise blood pressure* then combined *blood pressure* and *blood pressure increased* in one noisy-OR, which would have let evidence for one term raise the score of the other.

**Graph evidence strength E.** E is the expectation, over the intent distribution, of the best claim score in each retrieved family:

  E = Σ<sub>f</sub> p(f | q) · E<sub>f</sub> / Σ<sub>f</sub> p(f | q),  where E<sub>f</sub> = max S<sub>graph</sub> over the claims of family f.

Claims are ranked by p(f | q) · S<sub>graph</sub>, and the plain maximum is kept beside E. The first version used the plain maximum, and that let a minor reading of the question decide. DrugCentral contraindications all score 0.881, so in *Which drugs cause QT prolongation?* (0.75 adverse reaction, 0.25 contraindication) the top claims and E came from the contraindication family. Weighted by intent, the top claims are adverse reactions (vandetanib, 0.77; olanzapine, 0.76; amiodarone, 0.70), and E = 0.80 rather than 0.88.

**Why α uses ĥ and not h<sub>g</sub>.** α(q) decides how the two channels are weighted. Its only structural input is ĥ, which is estimated from the question before retrieval. The graph's result enters α only through E, by design: E is the strength of the evidence found, the quantity the method adapts to, and the Phase 4 propagation already lowers it for longer paths. Feeding h<sub>g</sub> in as well would be circular: the structure of the graph's own result would raise the graph's weight. Because b<sub>h</sub> > 0, a drug pair connected only through classes (h<sub>g</sub> = 3) would receive more graph weight than a pair with a direct assertion, rewarding weaker evidence and counting the retrieval outcome twice. h<sub>g</sub> is therefore recorded as a diagnostic, and comparing ĥ with h<sub>g</sub> is the Phase 6 ablation that tests whether the estimate is adequate. On the development questions, h<sub>g</sub> never falls below ĥ. For the top claim, it equals ĥ in 32 of 34 questions (29 at one edge, 3 at two); the other two return no claims.

**Observation: exact-node lookup misses near-synonymous concepts.** Three development questions find little or no graph evidence, although the graph holds the fact under a neighbouring concept:

| Question | Linked node | Where the graph holds the fact |
|---|---|---|
| *Is metformin contraindicated in renal impairment?* | Condition *Renal impairment* | Contraindications *Kidney disease*, *Impaired renal function disorder*, *End stage renal disease* |
| *Can patients with asthma take propranolol?* | Condition *Asthma* | Contraindications *Bronchospasm*, *Chronic bronchitis* |
| *Does Tylenol cause liver damage?* | Reaction *hepatocellular damage* | Reactions *liver injury*, *acute hepatic failure*, *hepatic necrosis*, among others |

This is the object-side counterpart of the vector channel's failure in step 5.2. Keying on identifiers cannot confuse omeprazole with esomeprazole, but MedDRA terms and DrugCentral concepts are fine-grained, and near-synonyms are separate nodes. A lookup keyed on one node therefore misses facts stored under its neighbour. For these questions E is low (0.13, 0 and 0), so α will shift weight to the label text, which states all three facts. The fusion does what it is meant to do here, but recall in the graph channel is lower than the graph's content allows.

**Near-match claims.** To recover these facts without letting a similarity guess act as evidence, the retriever adds near-match claims for drug–object questions. The objects that the subject drug *already has edges to* are compared with the question's object phrase by SapBERT, and up to five at a cosine of 0.80 or above become claims marked `near_match`, with the similarity recorded. Three rules keep them from posing as exact evidence:
- They are scored at the matched node's own confidence, unmodified. A cosine similarity is not a calibrated probability, and multiplying it into the score would treat it as one. This follows Phase 2, where a mention is never forced onto its nearest term.
- They are excluded from E, so they cannot raise the graph's weight in α.
- The 0.80 threshold is a varied parameter of the Phase 5 sensitivity analysis.

Restricting candidates to the drug's own neighbourhood means a near-match can only surface a fact the graph already holds about that drug. On the development questions this recovers metformin's contraindication in *Impaired renal function disorder* (similarity 0.91, S = 0.88) and acetaminophen's *Liver injury* (0.82, S = 0.61). It adds fair readings such as *raise blood pressure* → *Hypertension* (0.83) and *low blood sugar* → *Hypoglycaemia* (0.81). It also adds narrower or broader terms, which the marking keeps distinct from exact matches: *diarrhea* → *Diarrhoea haemorrhagic* (0.82, S = 0.03), *myocardial infarction* → *Infarction* (0.84). Propranolol with *asthma* gains no near-match: the graph records *Bronchospasm*, a different concept, which the threshold correctly keeps apart; this fact is left to the label text. E is unchanged by construction (metformin: 0.13).

### Step 5.6: S_vector, the adaptive weight and fusion

**Supporting passages.** A label passage supports a claim (subject, object) when two conditions hold, both decided by the step 5.1 links:
- it is linked to the subject, either because it is in the subject drug's label or because it mentions the subject;
- it mentions the object.

Similarity alone never makes a passage support a claim. The vector channel therefore inherits the graph's identifier discipline, and the omeprazole/esomeprazole confusion of step 5.2 cannot turn into a claim. Similarity is used only to choose and score among passages that already qualify.

**S_vector.** MedCPT inner products are not on a probability scale, and their range shifts from question to question. So S_vector maps the best similarity among a claim's supporting passages through a fixed, query-independent background CDF F:

S_vector(d | q) = F(max over supporting passages p of sim(q, p)).

A claim with no supporting passage has S_vector = 0. The background is built from 1,200 templated pseudo-questions over seeded random Phase 4 claims. It pools the top 100 similarities of each pseudo-question over the whole corpus, 120,000 values in all, and stores only quantiles and metadata. Its median is 65.24, its 10th and 90th percentiles are 62.2 and 68.36, and its 1st and 99th are 58.78 and 70.72.

Two alternative backgrounds were rejected on the same pseudo-questions. For each one we measured where each pseudo-question's best supporting passage fell (10th / 50th / 90th percentiles):

| Background | Best supporting passage, 10th / 50th / 90th |
|---|---|
| All query–passage pairs | 0.999 / 1.0 / 1.0 |
| The subject drug's own label passages | 0.74 / 0.97 / 0.998 |
| Pooled top-100 over the whole corpus (adopted) | 0.47 / 0.93 / 0.996 |

The all-pairs background saturates, because almost any on-topic passage beats almost every passage in the corpus. The pooled top-100 background compares a supporting passage with the passages that *would* be retrieved, and it keeps the most spread. One caveat: the pseudo-questions are template-shaped. Real questions are phrased more variously, so their similarities may sit lower on this scale. Recalibrating F on the Phase 6 development split is a planned check.

**Text-proposed claims.** The text channel also proposes claims of its own, from the 50 most similar passages among those linked to the question's drug-side entities. The pool falls back to the object entities when the question names no drug. A proposal is the question's drug paired with every node of the family's object type that the passage mentions, restricted to the question's object nodes when it names some. Two rules keep proposals on the question:
- A question naming two or more drug-side entities is about those entities (step 5.4), so interaction proposals stay within that set.
- Without this rule, *Does fluconazole increase warfarin levels?* drew in itraconazole and ketoconazole from warfarin's azole passage, and these outranked the pair actually asked about. Proposals are deduplicated at the node-key level, and in either direction for interactions. In the first run, *Can I take Coumadin with aspirin?* listed the warfarin–aspirin pair three times, under different keys and in both orders.

A proposed pair is then looked up in the graph. If the graph holds evidence for it, the claim gets its real S_graph and is labelled `graph_and_text`; if not, it is `text_only` with S_graph = 0. Every fused claim therefore carries one of three statuses: `graph_and_text`, `graph_only` (S_vector = 0) or `text_only` (S_graph = 0).

**The adaptive weight.**

α(q) = a_min + (a_max − a_min) · σ(b_0 + Σ_i p(i | q) b_i + b_h (ĥ − 1) + b_E · E)

The parameters are hand-set by reasoning for this phase: a_min = 0.1, a_max = 0.9, b_0 = −1.0, b_h = 0.5 and b_E = 2.0. The intent priors are 0.8 for interaction and contraindication, 0.3 for adverse reactions and −0.5 for mechanism. They are provisional and will be tuned on a disjoint development split in Phase 6, where both the hand-set and the tuned values will be reported.

The bounds a_min and a_max mean neither channel is ever silenced: recall matters most in drug safety. The intent priors favour the graph for interactions and contraindications, the families where curated and label-backed edges are densest. They favour text for mechanism questions, whose answers are mostly explanatory prose. A question with no estimable hop count uses ĥ = 1. As two worked values:
- a direct interaction question with E = 0.79 gets α = 0.74;
- an adverse-reaction question with no graph evidence gets α = 0.37.

**Hard constraints.** The admissible parameter space is the same in the configuration and in the sensitivity analysis:
- b_h > 0;
- b_E > 0;
- b_interaction > b_adverse_reaction;
- b_contraindication > b_adverse_reaction;
- b_adverse_reaction > b_mechanism;
- 0 ≤ a_min < a_max ≤ 1.

A setting that breaks any of them is refused when it is loaded, not reported with a warning. The sensitivity harness of step 5.8 applies the same check to every sampled setting. This mirrors the evidence-ranking constraint of Phase 4. The constraints encode the design's claims, that more graph evidence and more hops shift weight to the graph and that the intent ordering holds; a parameter set contradicting them would be a different method, not a variant of this one. The constraint strings are evaluated by a small expression walker over parameter names and numbers, never by `eval`.

**Fusion and ranking.** S(d | q) = α(q) S_graph(d) + (1 − α(q)) S_vector(d). Claims are ranked by p(f | q) · S(d | q), the same intent weighting step 5.5 introduced for the graph channel alone, so a claim from a family the question barely implies cannot lead the list. A fixed-weight baseline, with α = 0.5 for every question, is available from the same code path for Phase 6.

**Development-question results** (diagnostic only; the expectations are not an evaluation set):
- The constraint check refuses deliberately broken settings of b_h, b_E and the mechanism prior.
- α increases strictly in E and in ĥ.
- The worked values come out as stated (0.739 and 0.365).
- Over the 35 development questions α ranges from 0.365 to 0.81:
  - 0.365 for the isotretinoin question, which has no graph evidence;
  - 0.55 for mechanism questions;
  - 0.74 for direct interactions;
  - 0.81 for *Does sertraline interact with MAO inhibitors?*, with ĥ = 2.
- With the step 5.1 passage links, the fused lists hold 154 `graph_and_text`, 96 `graph_only` and 118 `text_only` claims (re-linked figures below).

The `text_only` claims are where the deliberately absent label evidence enters. *Can patients with asthma take propranolol?* has E = 0 and α = 0.44, and its two claims, propranolol with asthma as a contraindication and as an adverse reaction, both rest on the label text. *Is metformin contraindicated in renal impairment?* ranks the label's *Renal failure syndrome* contraindication (S_vector = 0.998) first, above the graph's near-match.

**Why S_vector was 0 for graph-held claims.** With the step 5.1 links, 88 of the 96 `graph_only` claims belong to a subject drug that does have passages. A zero S_vector is therefore not explained by missing labels. Two cases show what happened:
- Vandetanib's label says "QT prolongation" in five passages, but the step 5.1 links map that phrase to *long QT syndrome* and to a Condition, never to the preferred term *Electrocardiogram QT prolonged* on which the graph claim sits.
- Warfarin's label mentions INR in 19 passages, and none is linked to an INR term.

The cause was first attributed to Phase 2 mention normalisation. Tracing it further (below) showed that mention *detection* accounts for more of it than normalisation.

### Step 5.6, continued: re-linking passage mentions

**Method.** The Phase 2 mention spans of every passage were re-linked with the step 5.3 cascade. These are the dictionary- and NER-detected spans, including the NER spans that Phase 2 left unmapped. Only normalisation changes; mention detection stays Phase 2's, which was scored on DDIExtraction 2013. Three rules from Phase 2 and step 5.1 carry over:
- Suppressed and cross-reference mentions are dropped.
- Brand-name case relaxation is off, because label text is edited and case carries information.
- A reading that a Phase 2 false-positive rule removed from a span in context is never restored by re-linking the span on its own. This blocked 2 such readings. It is the pregnancy regression of step 5.5, guarded here by construction.

**Rejected alternative.** Running the cascade over whole passage texts was tried on a seeded 1,000-passage sample and rejected. Its leftover-phrase SapBERT stage, tuned on short questions, links generic label vocabulary: *treatment* → therapeutic procedure, *age* → elderly, *dose* → extra dose administered. Links like these would be counted as corroboration between the channels when there is none.

**Result.** The re-link covers 314,971 mention spans (19,711 distinct strings) and yields 477,160 links: 385,941 by dictionary, 77,830 by SapBERT and 13,389 by variant. Compared with step 5.1 at the level of (passage, node) pairs:
- 342,247 pairs are kept;
- 82,594 are gained: 71,343 through SapBERT links, 11,122 through variants and 129 through the dictionary;
- 2,053 are lost.

Every link records its method and score, so a SapBERT reading can always be told apart from a dictionary match. The vector channel now uses these links (`vector.links: relinked`); the step 5.1 links remain selectable for comparison.

**Effect on the development questions.**

| | Step 5.1 links | Re-linked |
|---|---|---|
| `graph_and_text` / `graph_only` / `text_only` claims | 154 / 96 / 118 | 176 / 89 / 110 |
| Graph-held claims with text support | 61.6% | 66.4% |
| Text-supported claims the graph holds | 56.6% | 61.5% |

Only 6 of the 96 `graph_only` claims became `graph_and_text`. All 6 rest on a SapBERT link, and none on dictionary or variant links alone. The graph channel's own claims are identical in both runs. The six claims that appear only in the first run are text-proposed pairs that the new links no longer propose.

**Where the remaining gap comes from.** For each of the 89 remaining `graph_only` claims, the subject's passages were linked as whole text by the full cascade. This was a diagnostic only, since whole-text links were rejected as support. The claims fall into four groups:

| Cause | Claims |
|---|---|
| Subject has no passages (label coverage, Phase 1) | 8 |
| Object reached in the text by dictionary or variant: a Phase 2 detection miss (*increased INR*, *elevated blood pressure*, *prolonged QT intervals*) | 7 |
| Object reached only through SapBERT: a likely detection miss (*QT prolongation* → *Electrocardiogram QT prolonged*, 0.94, in seven labels) | 28 |
| Object not reached at all: the label does not state the fact in linkable form | 46 |

Two caveats apply to the 46. They are an upper bound on genuine disagreement, because whole-text linking can also miss a phrasing. And all 6 interaction claims and 26 of the 44 contraindication claims are in this group, which fits facts held only by DrugCentral, SIDER or FAERS.

The figures before the re-link therefore understated agreement between the channels. In total, 41 of the 96 `graph_only` claims come from Phase 2 processing, not from the label text: 6 were recovered by re-normalisation, and 35 are detection misses that re-normalising existing mentions cannot reach. A further 8 come from label coverage. Close to half (46) look like genuine channel disagreement, which the hybrid exists to exploit. The defect did not raise an error and did not show in any aggregate figure. It was found only because each `graph_only` claim was traced back to whether its drug had label passages at all. When it did, the zero S_vector had to come from the pipeline or from the text, not from coverage.

**The 46 disagreements are a result, not a defect.** A fact held in DrugCentral, SIDER or FAERS that current US label text does not state is the multi-source argument made concrete. A retriever that read only the label would not have the fact; one that read only the graph would have it without the regulatory text. The hybrid reports it as `graph_only`, with its provenance, rather than dropping it for lack of corroboration. The figure of 46 is an upper bound, since the whole-text diagnostic can miss a phrasing.

**Open item: the 35 detection misses.** Better Phase 2 mention detection would recover them, for example dictionary entries or patterns for *QTc prolongation* and *INR*. Such entries were deliberately not added at this stage. The misses were found through the 34 development questions, and adding entries for exactly those phrasings would fit the pipeline to invented questions, inflating every later figure measured on similar questions. Detection is changed only through Phase 2's own evaluation on DDIExtraction 2013, or from misses observed on the Phase 6 development split and then checked on its held-out part. Whole-text linking cannot recover them either, for the precision reason above. Until then they remain a known understatement of S_vector, which errs on the safe side because it can only lower S.

### Step 5.7: The context package

**What it is.** The output of Work 1 is one JSON context package per question. It is built deterministically from the hybrid retriever, with no language model involved, and it is what Work 2 receives. It holds five parts:
- **Stamp:** the versions of every configuration (`retrieval-2026-12-29`, `provisional-2026-12-28.4`, `paths-2026-12-28.2`, `scoring-2026-12-28`), the MedCPT encoder revisions, the corpus checksum, the passage-link set, the git commit, and whether the working tree differed from that commit.
- **Question analysis:** the linked entities with their method and score, suppressed spans and unlinked phrases, the intent distribution, ĥ, the h_g of the top claim, E (with E_max and E_f), and α with each of its terms.
- **Ranked claims,** up to 15, ranked by p(f | q) · S, each with:
  - S_graph, S_vector, S, its rank and its status;
  - its evidence groups, each with a representative path whose every edge carries the full Phase 4 provenance (`edge_id`, `source`, `source_version`, `source_date`, `source_ref`, `evidence_class`, `extraction_method`, `w_source`, `evidence_strength` and its rule, `recency`, flag and absence factors with their rules and references, `confidence`, `confidence_params`);
  - path confidence, the per-source noisy-OR, cap and contribution, and the collapsed duplicate paths;
  - its supporting passages, with label set ID, SPL ID, version, effective date, section, character span, dense similarity, S_vector and BM25 score;
  - conflict markers and caveats.
- **Uncited passages:** the best passages of the question's pool that no claim cites.
- **Subgraph:** the de-duplicated nodes and edges of the evidence shown, for visualisation.

A fixed-template text rendering accompanies the JSON. It has three separate sections: graph facts, with their sources and confidence; text-only claims, marked as not verified; and other label passages, retrieved by similarity alone. A reader, or a prompt, therefore never mistakes a passage for a graph fact. The size limits are configuration (`context`); they cut what is shown but never change a score or a rank. For example, every evidence group of a claim is scanned for conflicts even when only five are shown.

**Conflict markers are surfaced, never resolved.** Three disagreements between sources are marked:
- **`absence_evidence`:** FAERS shows no disproportionality, or an informative exact zero, for a pair that another source asserts. This is the Phase 4 absence rule; the edge's reduced weight is shown with it.
- **`risk_level_disagreement`:** the DrugCentral interaction rows behind one claim give different risk levels. For example, *sertraline* with *MAO inhibitors* rests on rows marked Contraindicated (1), Critical (4) and Significant (1), mostly through class-level rows.
- **`indicated_and_contraindicated`:** the drug is also `INDICATED_FOR` the condition it is contraindicated in.

The last marker shows how a marker can expose a source artefact as well as a real tension. Graph-wide, 372 drug–condition pairs are both indicated and contraindicated. 366 of these rest on a SIDER indication: 279 from SIDER's `text_mention` method alone, 80 from `NLP_indication` alone and 7 from both. Only 6 rest on a DrugCentral approved indication. SIDER's `text_mention` records a condition that is mentioned with the drug in label text. So *lisinopril* is "indicated" for *pregnancy* because its label names pregnancy, as a contraindication. The marker carries the SIDER method, so a reader can weigh it; the package does not decide.

Caveats are kept apart from conflicts, because they are not disagreements between sources:
- a Phase 4 flag on an edge;
- a near-match object;
- for a `text_only` claim, the note that its passages co-mention subject and object through identifier links without the statement having been verified.

**Checks over the 34 development questions:**
- Every package was built twice and was identical byte for byte, apart from timing and stamp.
- Every edge shown has all required provenance fields.
- Every passage's text equals the corpus passage, so text is never rewritten.
- Claims are in rank order.
- The subgraph equals the union of the evidence shown.
- No `text_only` claim is rendered as a graph fact.

Packages range from 9.6 to 146 KB of JSON (median 24 KB), and the text renderings from 1,088 to 14,161 characters (median 3,470). The markers raised are:

| Marker | Count |
|---|---|
| `text_only` caveats | 40 |
| `risk_level_disagreement` | 16 |
| `near_match` caveats | 10 |
| `indicated_and_contraindicated` | 3 |
| `absence_evidence` | 2 |

No flagged edge reaches a shown claim on these questions. Worked examples (JSON and text) for four questions are written to `data/processed/retrieval/context_examples/`; any of them can serve as a figure.

**Observed limitation: co-mention in tables.** A supporting passage must mention both the subject and the object; it need not come from either drug's label. For *Does fluconazole increase warfarin levels?*, the best supporting passage comes from **rifampin's** label: an interaction table that names warfarin and fluconazole in separate rows. The citation in the package shows that it is another drug's label, so the reader is not misled. But co-mention in a table is weak support, and it raises S_vector. Restricting support to the claim's own drugs' labels, or down-weighting table passages (`in_table` is recorded), is a candidate change that should be measured in Phase 6 rather than tuned here.

### Step 5.8: Self-checks without the gold question set

#### Passage retrieval on DDIExtraction 2013

This is the only externally labelled effectiveness measure available before Phase 6.

**Task.**
- The corpus is all 8,940 DDIExtraction 2013 sentences. No model is trained here, so the whole corpus can be searched.
- Each query is *Does A interact with B?*, for one of the 869 unordered pairs of entity names annotated as interacting in the test split. The queries break down by DDI type as 315 effect, 250 mechanism, 212 advise and 92 int, and by collection as 809 DrugBank and 60 MedLine.
- A sentence is relevant when it carries a positive interaction annotation between entities of those two names, anywhere in the corpus. Queries have a median of 1 relevant sentence, and at most 9.
- Sentences that mention both drugs but are annotated as not interacting are *not* relevant. 141 queries have at least one such sentence.

**Retrievers and metrics.** We compare MedCPT (the method's encoder), BGE-base-en-v1.5 (a general-domain encoder, with its model-card query instruction) and BM25 (the step 5.2 configuration). Ties in a ranking are broken by sentence order, never in the query's favour. The 95% intervals are bootstrap intervals over queries (2,000 resamples, seed 13).

Co-mention discrimination is computed over the 141 queries that have at least one co-mention negative. It is the share of (relevant, negative) sentence pairs in which the relevant sentence scores higher, with ties counting half.

| Retriever | MRR | R@1 | R@5 | R@10 | nDCG@10 | Co-mention discrimination |
|---|---|---|---|---|---|---|
| BM25 | 0.795 | 0.629 | 0.917 | 0.976 | 0.839 | 0.602 |
| BGE-base | 0.761 | 0.598 | 0.886 | 0.937 | 0.799 | 0.623 |
| MedCPT | 0.647 | 0.471 | 0.795 | 0.884 | 0.698 | 0.604 |
| *MedCPT, (title, text) pair input* | *0.599* | *0.418* | *0.745* | *0.844* | *0.649* | *0.626* |
| *Name match (reference)* | *0.901* | *0.762* | *0.978* | *0.996* | *0.924* | *0.502* |

The paired differences in MRR are MedCPT − BM25 = −0.148 [−0.178, −0.119] and MedCPT − BGE-base = −0.114 [−0.140, −0.088]. In co-mention discrimination they are +0.002 [−0.088, 0.086] and −0.019 [−0.085, 0.050]. All MRR intervals exclude zero; neither discrimination interval does.

**Reading the result.** The two rows in italics are diagnostics, not retrievers of the method:
- **Encoding.** The pair-input row shows that encoding each sentence as a single sequence did not handicap MedCPT: the (empty title, text) form it was trained on does worse (MRR −0.048 [−0.064, −0.033]).
- **Lexical character.** The name-match row ranks sentences containing both drug names first. It beats every retriever (MRR 0.901), which shows that this task is predominantly lexical. In 728 of the 869 queries, every sentence that mentions both names is relevant.

The result stands as measured:
- The name-match baseline beats all three retrievers.
- Of the three, BM25 is best, BGE-base second and MedCPT, the method's encoder, third on MRR, R@10 and nDCG@10.
- The MRR gaps from MedCPT to the other two have intervals that exclude zero.

The measure that bears on the method is the last column. In the vector channel, similarity never decides *whether* a passage supports a claim: identifier links do (step 5.6). Similarity only ranks passages that already mention both entities, and that is what co-mention discrimination measures. There the three retrievers are indistinguishable at 0.60–0.63, and none separates an interaction statement from a co-mention much better than chance.

The conclusion is that this benchmark is largely lexical and does not settle the model choice; the in-pipeline comparison of the three retrievers on the Phase 6 gold set does. The result also shows that S_vector should not be read as evidence that a passage *states* an interaction, which is consistent with the `text_only` caveat of step 5.7.

#### Sensitivity of the fused ranking

The α parameters and the near-match threshold were varied over the ranges in `config/sensitivity.yaml`:
- one at a time, over 9 values each (the threshold on its 0.05 grid, which gives 5 distinct values);
- jointly, over 300 seeded draws.

Each setting re-ranks the 34 development questions and is compared with the configured setting. The comparison measures top-1 agreement, top-5 and top-10 overlap, and Spearman correlation over the claims both rankings hold. Without ground truth this measures stability, not quality.

**Hard constraints at work.** Every setting passes through the same `check_constraints` that guards the configuration. In the one-at-a-time runs, 4 values were rejected. Each is a boundary value that breaks a strict inequality: b_h = 0; b_interaction = 0.3 and b_contraindication = 0.3, each equal to the adverse-reaction prior; and b_adverse_reaction = 0.8, equal to the other two priors. Of the 300 joint draws, 52 were rejected, all for the intent ordering:
- interaction > adverse reaction: 33;
- contraindication > adverse reaction: 19;
- adverse reaction > mechanism: 6.

A draw can break more than one constraint. The rejected settings are counted and never scored.

**One at a time.** The fused ranking is most sensitive to three parameters:

| Parameter | Worst top-5 overlap | Where | Spearman there |
|---|---|---|---|
| Near-match threshold | 0.908 | 0.70 | 1.00 |
| b_0 | 0.924 | −2.0 | 0.84 |
| b_E | 0.924 | 0.5 | 0.79 |

Every other parameter keeps the top-5 overlap at 0.965 or above. b_h and b_interaction leave the top 5 unchanged over their admissible ranges (Spearman ≥ 0.997).

**Jointly.** Over the 248 admissible settings, the per-setting mean top-5 overlap has a median of 0.908, a 5th percentile of 0.841 and a minimum of 0.826. Top-1 agreement has a median of 0.912 (minimum 0.824). Of the parameters, b_E is the most associated with change (Spearman between its value and the top-5 overlap: 0.22); the others are at most 0.10 in absolute value (b_0: 0.10).

The least stable questions are near-match questions. For *Is rofecoxib associated with myocardial infarction?* and *Does Tylenol cause liver damage?*, the mean top-5 overlap is 0.64 and 0.66, because the threshold changes which claims exist at all.

**The adaptive weight changes few within-question rankings.** Compared with the configured α(q), the fixed weight α = 0.5 gives a top-5 overlap of 0.976 and top-1 agreement of 0.971. Only 4 of the 34 questions are ranked differently:
- *what does warfrin interact with* (top-5 overlap 0.6);
- *Is placebo associated with headache?*;
- *What is the mechanism of action of digoxin?*;
- *Does ibuprofen raise blood pressure?*, where only the top claim changes.

This follows from the form of the method. α is constant within a question, so it reorders two claims only when they mix S_graph and S_vector differently. On these questions most claims are either supported by both channels or have one channel at zero, and 14 of the 34 questions have at most one claim.

α mainly sets the *level* of S, which is comparable across questions; it does not change the *order* within a question. This has a consequence for Phase 6. Per-question rank metrics (Recall@k, MRR) may show little difference between adaptive and fixed weighting even if α is well chosen. Where α can matter is in decisions that compare S across claims or questions: a score threshold for what enters the context, or the allocation of a fixed context budget between graph claims and passages. Per-question rank metrics alone therefore do not test Novelty 3. This is carried forward as a design requirement on Phase 6 (see Phase 6 requirements), not as a suggestion.

#### Coverage

Corpus-wide:
- **Drugs:** 1,002 of the 1,258 graph Drug nodes (79.7%) have label passages.
- **Mention linking:** of the 425,214 Phase 2 mentions in passages (after the step 5.1 exclusions), 86.0% reach a graph node with the step 5.1 links, and 95.2% after the re-link.

| Mentions | Step 5.1 links | Re-linked |
|---|---|---|
| Reaction | 100% | 100% |
| Condition | 99.0% | 100.0% |
| Drug (the rest are outside the drug universe) | 91.8% | 92.2% |
| NER-detected, untyped (50,949) | 0% | 74.2% |

- **Passages:** 83.9% of passages mention at least one graph node, against 79.7% before the re-link.

On the development questions (diagnostic only):
- 66.4% of graph-held claims have text support;
- 61.5% of text-supported claims are held by the graph, so 38.5% are text-only;
- 4 of the 34 questions have E = 0, and 1 has no claim at all.

α averages:

| Group | Mean α | Range |
|---|---|---|
| Interaction questions (11) | 0.74 | 0.69–0.81 |
| Contraindication questions (5) | 0.64 | 0.44–0.76 |
| Adverse-reaction questions (14) | 0.55 | 0.37–0.69 |
| Mechanism questions (4) | 0.55 | 0.55 |
| ĥ = 1 | 0.62 | 0.37–0.76 |
| ĥ = 2 | 0.74 | 0.63–0.81 |

ĥ matches the h_g of the top claim in 33 of 34 questions; in the remaining one the graph holds no claim.

#### Determinism across processes

Every development package was rebuilt in a fresh process and compared with the digest recorded by the step 5.7 check. All 34 were identical.

| Step | Script | Purpose |
|---|---|---|
| 5.1 | `src/retrieval/corpus.py` | Passage table from FDA label sentences, with provenance and links to graph nodes |
| 5.2 | `src/retrieval/dense_index.py`, `src/retrieval/bm25_index.py` | MedCPT passage embeddings; BM25 index |
| 5.3 | `src/retrieval/link.py` | Query entity linking: dictionary, variant, fuzzy and SapBERT cascade; development queries in `config/dev_queries.yaml` |
| 5.4 | `src/retrieval/intent.py` | Intent distribution (cue and entity-type votes, two-drug rule) and hop estimate in edges |
| 5.5 | `src/retrieval/graph_retriever.py` | Candidate claims per family and question shape, scored by the Phase 4 propagation, with evidence paths, provenance, h_g and E |
| 5.6 | `src/retrieval/vector_retriever.py`, `src/retrieval/hybrid.py` | S_vector from supporting passages on a background CDF; text-proposed claims; α(q) with hard constraints; fusion and p(f\|q)·S ranking; fixed-weight baseline |
| 5.6 | `src/retrieval/relink.py` | Phase 2 mention spans re-linked by the step 5.3 cascade; before/after comparison; diagnosis of remaining graph_only claims |
| 5.7 | `src/retrieval/context.py` | Context package: stamp, analysis, ranked claims with full edge provenance and supporting passages, conflict markers and caveats, subgraph, three-section text rendering |
| 5.8 | `src/retrieval/ddi_eval.py`, `src/retrieval/sensitivity.py`, `src/retrieval/coverage.py` | DDIExtraction 2013 retrieval (MedCPT, BGE-base, BM25, two diagnostic rows); sensitivity of the fused ranking with hard constraints; coverage; determinism across processes |

## Figures to include

1. **Architecture.** The two channels, from question linking and intent to graph claims and label passages, with α(q) fusing them into the context package. To be drawn; no data needed.
2. **A context package.** The text rendering of one development question, from `data/processed/retrieval/context_examples/`. I09 (*Does warfarin cause bleeding?*: two families, an indicated-and-contraindicated marker) or L06 (*sertraline* with *MAO inhibitors*: class paths and a risk-level disagreement).
3. **Where the channels disagree.** A stacked bar of the 96 graph-only claims: recovered by re-normalisation (6), detection miss reached by dictionary or variant (7), detection miss reached only through SapBERT (28), no label passages (8), not stated in the label (46, an upper bound). Data: `relink_compare.json`, `relink_diagnosis.json`.
4. **Sensitivity.** The distribution of the per-setting mean top-5 overlap over the 248 admissible joint settings, and one-at-a-time curves for the near-match threshold, b_0 and b_E, with the rejected settings marked. Data: `sensitivity.json`.
5. **α by intent and by ĥ** on the development questions. Data: `coverage.json`.
6. **The DDIExtraction 2013 table** of step 5.8, with the two diagnostic rows. Data: `ddi_eval.json`.

## Phase 6 requirements

These follow from Phase 5 results and are conditions on the Phase 6 design, not options:

1. **A measure in which α can act.** α is constant within a question, so it reorders claims only when they mix S_graph and S_vector differently. On the development questions, fixed α = 0.5 ranks differently from α(q) in only 4 of 34 questions. The evaluation must therefore include at least one decision that compares fused scores across claims or questions, in addition to per-question rank metrics: either a fixed context budget split between graph claims and passages by S, or a score threshold for inclusion in the context. Adaptive α, fixed α = 0.5, and α with only one of its inputs are compared on that measure.
2. **An in-pipeline retriever comparison.** MedCPT, BGE-base and BM25 are compared inside the pipeline on the gold set, with S_vector computed from each and the background CDF recalibrated per model. This, not DDIExtraction 2013, decides the encoder.
3. **α tuned on a disjoint development split,** with the hand-set and tuned values both reported on the held-out part. The hard constraints apply to the tuning search too.
4. **The ablations already fixed in Phase 5:** fixed 50/50 hybrid; α with only intent, only ĥ, or only E; h_g in place of ĥ (which tests whether the pre-retrieval hop estimate is adequate); near-match claims removed; verbalised graph edges added to the vector index.
5. **Gold questions written independently of the development questions,** so that no rule tuned on the 34 development questions is evaluated on them.

## Open questions

- **The 35 Phase 2 detection misses** (*QTc prolongation*, *INR*, and others). Change detection only through Phase 2's own evaluation, or from misses on the Phase 6 development split checked on its held-out part.
- **Co-mention in tables as support.** Rifampin's interaction table supports fluconazole–warfarin. Candidates to measure in Phase 6: restricting support to the claim's own drugs' labels, or down-weighting `in_table` passages.
- **Recalibrating the S_vector background** on real questions. The current background comes from template-shaped pseudo-questions.
- **SIDER `text_mention` indications** (Phase 3, limitation 7). These matter only if a later phase reads SIDER indications.
- **Label-derived edges.** They are deliberately absent at this stage. When Phase 2 relation extraction (steps 2.5–2.6) adds them, the vector channel loses its exclusive evidence and the hybrid's testing condition changes; this has to be designed for. *Update 2026-12-31:* they are now loaded (Phase 2 step 2.8), and retrieval runs under a graph configuration switch: `KG_CONFIGURATION=pre_label` reproduces every Phase 5 result in this entry exactly (identical hybrid results and context-package digests on all 34 development questions). On the full graph (label weight 0.95, confidence .6), `text_only` claims fall from 110 to 104 and the share of text-supported claims the graph holds rises from 61.5% to 65.6%. E rises in 18 questions and stays below 1 (at most 0.994); at the earlier label weight of 1.0 it saturated at 1.0 in 11. See `phase-2.md`, step 2.8, *Development questions, pre-label → full*.
- **BM25 stemming,** which is not configured (no PyStemmer), as a Phase 6 variant.

