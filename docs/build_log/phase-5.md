# Phase 5: Query-Adaptive Hybrid Retrieval (in progress)

This entry is written while Phase 5 is under way. Design decisions are recorded as they are made; statistics and results are added as each step runs.

Phase 5 builds the retriever that turns a drug safety question into verified retrieval context: graph claims scored by the uncertainty propagation of Phase 4, and passages of FDA label text, fused by a query-adaptive weight (Novelty 3),

  S(d|q) = α(q) · S<sub>graph</sub>(d) + (1 − α(q)) · S<sub>vector</sub>(d),

where α depends on the intent of the query, its estimated hop count (in edges) and the strength of the graph evidence found for it. A fixed-weight hybrid is a baseline, not the method.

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

Passages are embedded with MedCPT (Jin et al. 2023), a biomedical retriever with separate query and article encoders, trained contrastively on PubMed search logs. The article encoder takes a title and a text. The title of each passage names the drug and the label section, so that a sentence such as "Each bottle contains 10 grams" is retrievable by drug name. SapBERT, trained on entity names rather than sentences, is used only for linking. A general-purpose encoder (BGE-base) is the comparison model in the retrieval check on DDIExtraction 2013.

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
| DrugClass | 26,691 | 24,428 | 409 | 13,575 | 10,740 |
| Target | 8,307 | 8,307 | 309 | 3,483 | 5,270 |

85,600 passages (79.7%) mention at least one graph node besides their own label's drug; the other 21,797 can be retrieved only through text similarity, never through a graph link. Drug mentions outside the graph (7,988 links) name drugs outside the SIDER-based drug universe. Ambiguity is concentrated in classes and targets, where the same name occurs in several vocabularies (DrugClass) or in several organisms (*renin* resolves to six DrugCentral targets). A span typed both as a condition and as a reaction (such as *diarrhea*) is linked as both, and the query intent decides which link a claim uses. Passages are not loaded into Neo4j, so the graph schema is unchanged.

### Step 5.2: Dense and BM25 indexes

**Dense index** (`src/retrieval/dense_index.py`). Each passage is embedded by the MedCPT article encoder (revision `d05a736`) as the pair (title, text), taking the final-layer [CLS] vector, as in the model card. Similarity is the inner product, since MedCPT vectors are not normalised; their norms range from 8.19 to 9.45. Passages are a median of 40 tokens long. 78 passages exceed the encoder's 512-token limit and are truncated. The longest, 2,713 tokens, is a table rendered as one sentence. Encoding ran on CPU in 27.7 minutes, over passages sorted by length, and was written in resumable shards. The index is an exact 107,397 × 768 matrix; at this size no approximate nearest-neighbour structure is needed. Queries are embedded by the paired MedCPT query encoder (revision `d83a36c`, at most 64 tokens).

**BM25 index** (`src/retrieval/bm25_index.py`). The same passages are indexed as title plus text with bm25s 0.3.18 (Lucene variant, k1 = 1.2, b = 0.75). Text is lower-cased and split into words of at least two characters, with the English stopword list and no stemming. The vocabulary has 21,924 terms; passages have a median of 19 tokens after stopword removal, and none is empty. The index builds in 2.2 seconds.

**Smoke queries.** Four hand-written questions were run against both indexes, followed by two queries about drugs without a label, to inspect behaviour rather than to measure it. These observations shaped the later steps, and three of them belong to the motivation for a hybrid retriever.
- **Drugs in the graph without a label: the label coverage limitation of Phase 1.** Phase 1 found an FDA label for 1,074 of the 1,321 SIDER drugs (81.3%); the rest are mostly discontinued or marketed only outside the United States. These are the first observed consequences of that limitation. Rofecoxib, withdrawn in 2004, is in the graph with 206 SIDER side-effect edges, 1,000 FAERS edges, 15 indications and 10 targets, but no label passage names it. For *What adverse reactions does rofecoxib cause?*, the dense index returns postmarketing sentences from the regorafenib and roflumilast labels, two unrelated drugs whose names begin with the same letters. Cerivastatin (110 SIDER and 108 FAERS edges, 6 contraindications) fares the same way: the dense index returns the pitavastatin label. For these drugs, only the graph holds evidence, and a text-only retriever returns another drug's text with no sign that it has done so.
- **Similar drugs: a vector-channel failure that the graph channel does not have.** For *How does omeprazole work?*, all three dense hits are esomeprazole warnings, although the corpus holds three omeprazole mechanism-of-action passages. Omeprazole and esomeprazole (its S-enantiomer) are separate RxNorm ingredients, with separate labels and separate graph nodes, but their text is close in embedding space. The graph channel cannot make this error: it reaches evidence through the drug's identifier (its RxCUI), not through similarity, so a question about omeprazole retrieves omeprazole's edges or nothing. Retrieval by similarity confuses related drugs; retrieval by identifier does not, but it reaches only what the graph holds.
- **Drugs outside the drug universe.** For *What adverse reactions does isotretinoin cause?*, all three dense hits come from the acitretin label, a related retinoid. This miss has a different cause. Isotretinoin is not in SIDER, so it is outside the drug universe on which both the graph and the label download were built (Phase 1), and neither channel holds evidence for it. The graph channel finds no node and can report that. The vector channel returns a related drug's text instead.
- **Lexical versus dense.** On *Does fluconazole increase warfarin levels?*, BM25 returned digoxin interaction sentences that share the words *increase* and *levels*, while the dense index ranked the fluconazole sentence *Dose adjustment of warfarin may be necessary* second. On the metformin contraindication question, both found metformin passages, and only the dense index returned the contraindication itself.

Together, the first two observations show that the channels fail in complementary ways. The vector channel reaches label evidence that the graph does not hold (label-derived edges are absent by design), but it cannot tell related drugs apart and returns text even for drugs it has none for. The graph channel keys on identifiers and so cannot confuse drugs, but it is blind to label evidence and to drugs outside its universe. The observations also lead to two design choices in the fusion step. First, a passage supports a claim only when it comes from the subject drug's own label or mentions the subject drug, as resolved by the links of step 5.1; the vector channel thus inherits the graph's identifier discipline at the claim level. Second, a query whose drug is not in the graph, or has no label passages, is reported as such, rather than answered with a related drug's text. Retrieval quality is measured in step 5.8.

| Step | Script | Purpose |
|---|---|---|
| 5.1 | `src/retrieval/corpus.py` | Passage table from FDA label sentences, with provenance and links to graph nodes |
| 5.2 | `src/retrieval/dense_index.py`, `src/retrieval/bm25_index.py` | MedCPT passage embeddings; BM25 index |
