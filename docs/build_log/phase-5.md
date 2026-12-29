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

| Step | Script | Purpose |
|---|---|---|
| 5.1 | `src/retrieval/corpus.py` | Passage table from FDA label sentences, with provenance and links to graph nodes |
| 5.2 | `src/retrieval/dense_index.py`, `src/retrieval/bm25_index.py` | MedCPT passage embeddings; BM25 index |
