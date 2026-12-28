# Drug Safety Knowledge Graph and Hybrid Retrieval (Work 1)

## What this project is
Research project with two parts that run in parallel. Kavinn builds the application in this repo; his research partner writes the paper from a build log he hands her after each phase.

Overall title (Work 2, later): "A Knowledge Graph-Augmented RAG Framework for Explainable and Hallucination-Aware Drug Safety Question Answering."

This repo is **Work 1: Knowledge Graph Construction and Hybrid Retrieval.** It builds a drug safety knowledge graph and a hybrid retriever. Its output is verified retrieval context (graph facts plus source evidence) for an LLM, which Work 2 adds later. Do not build answer generation, hallucination detection or abstention here; those belong to Work 2.

Scope: drug-drug interactions (DDI), adverse drug reactions (ADR), contraindications, warnings, drug mechanisms.

Base paper: MedSumGraph (Kim, Yoo, Jeong, 2026, Artificial Intelligence in Medicine). It builds a medical KG (phase 1) and retrieves from it GraphRAG-style (phase 2), but it has no drug safety schema, no provenance and no verification.

## The three novelties (the publishable part; protect these in every design choice)
1. **Evidence-provenance and temporal KG.** Every relationship stores `source`, `source_date`, `evidence_strength`, `confidence`. The same fact from two sources is two edges, never merged into one.
2. **Uncertainty propagation in multi-hop reasoning.** Path confidence is the product of edge confidences along the path. Independent paths to the same conclusion combine with noisy-OR: `1 - prod(1 - C(path_i))`. Edge confidence `c(e)` combines source reliability, evidence strength, extraction confidence and a recency decay. The exact formula is decided in Phase 4; keep it configurable.
3. **Query-adaptive hybrid retrieval.** `S(d|q) = alpha(q) * S_graph + (1 - alpha(q)) * S_vector`, where `alpha` depends on query intent, estimated hop count and graph evidence strength. Fixed-weight hybrid is a baseline, not our method.

**Path length and hop count are counted in edges (relationships)** everywhere: a direct interaction is 1 edge, the class-mediated path Drug -> DrugClass - DrugClass <- Drug is 3 edges.

## Data sources
| Dataset | Access | Role |
|---|---|---|
| FDA Drug Labels | openFDA API (`/drug/label.json`) | Contraindication and warning edges; text for vector index. Highest evidence. |
| DrugCentral | Public Postgres: host `unmtid-dbs.net`, port 5433, db `drugcentral`, user `drugman`, password `dosage` | Drugs, targets, indications |
| SIDER 4.1 | `data/raw/sider/` (2015 data, MedDRA terms) | Drug to side effect edges, with frequency |
| FAERS | openFDA API count queries (`/drug/event.json`), never bulk download | ADR edges weighted by PRR/ROR disproportionality |
| DDIExtraction 2013 | `data/raw/ddi/` (XML) | Test set for extraction accuracy, not a main fact source |
| RxNorm Prescribable | `data/raw/rxnorm/rrf/` (RXNCONSO, RXNREL, RXNSAT) | Drug normalization to RxCUI |

## Normalization rules (no UMLS or MedDRA licence)
- **Drugs:** map every drug to an ingredient-level RxCUI using the RxNorm Current Prescribable Content files (public domain). Use the free RxNav API only for lookups not in the files. openFDA labels already carry `openfda.rxcui`.
- **PubChem** (PUG-REST, free, no key) is an allowed lookup source for compound names, synonyms and UNII codes by CID. SIDER drugs are mapped through it because SIDER's `drug_names.tsv` truncates names to their first token. Stay under 5 requests/s and 400/min, and cache raw responses in `data/raw/pubchem_cache/`.
- **Reactions:** the reaction vocabulary is the set of MedDRA preferred terms that appear in FAERS (`patient.reaction.reactionmeddrapt`) and SIDER (`meddra_type == "PT"`). Map extracted reaction phrases to this set by exact match, then fuzzy match (rapidfuzz), then embedding similarity. FAERS terms use British spelling (e.g. "diarrhoea").
- Never write out a standalone MedDRA term list as a project artifact; storing terms on graph edges is fine.

## Graph schema (draft, may evolve in Phase 3)
Nodes: `Drug` (key `rxcui`), `AdverseReaction` (key `pt_name`), `Condition`, `Target`/`Enzyme`.
Relationships: `INTERACTS_WITH`, `CAUSES`, `CONTRAINDICATED_IN`, `TREATS`, `METABOLIZED_BY`, `INHIBITS`, `INDUCES`.
Every relationship carries: `source`, `source_date`, `evidence_strength`, `confidence`, `extraction_method`, `source_ref` (URL, set_id or report count).
Evidence ranking, strongest first: FDA label > DrugCentral / SIDER (curated) > FAERS PRR/ROR signal > text-mined claim.

## Phase plan
0. Setup: repo, environment, Neo4j, datasets, this file
1. Data ingestion and cleaning, with a dataset stats table
2. Entity extraction and normalization, scored on DDIExtraction 2013
3. KG construction with provenance (Novelty 1)
4. Uncertainty propagation (Novelty 2)
5. Vector index, BM25, adaptive hybrid retrieval (Novelty 3)
6. Evaluation: gold QA set (about 300 to 500 questions, single-hop vs multi-hop), baselines (BM25, dense only, graph only, fixed 50/50 hybrid), one ablation per novelty. Metrics: precision, recall, F1, Recall@k, MRR/nDCG, context coverage. Recall matters most in drug safety.

## Repo layout
- `data/raw/`: original downloads, never edited, gitignored
- `data/processed/`: cleaned tables, gitignored
- `src/ingest/`, `src/extract/`, `src/kg/`, `src/retrieval/`, `src/eval/`: code per phase
- `notebooks/`: exploration only; final logic lives in `src/`
- `docs/build_log/`: one Markdown entry per phase for the paper
- Secrets in `.env` (NEO4J_URI, NEO4J_USER, NEO4J_PASSWORD, OPENFDA_API_KEY), loaded with python-dotenv. Never hard-code or commit them.

## Environment
- Python 3.11 in `.venv`; dependencies in `requirements.txt`. Add packages only when a phase needs them and pin them in requirements.txt.
- Neo4j runs locally via Neo4j Desktop (bolt://localhost:7687) with APOC installed. Not AuraDB Free: its size cap is too small.
- Respect openFDA rate limits: use the API key, back off on HTTP 429, and cache responses to disk.

## Working rules for Claude
- Kavinn is learning these concepts while building. Explain each new idea in two or three plain sentences before writing code for it, and say which phase and novelty it serves.
- Propose a plan and wait for approval before large changes. Make small, reviewable steps.
- Make every pipeline step a re-runnable script with logging. Use fixed random seeds.
- Never invent numbers. Report dataset sizes, counts and metrics only from code that actually ran.
- Push to `origin main` after every commit, not only at the end of a phase. Before pushing, check that the commits contain no secrets from `.env`.
- At the end of each phase, draft `docs/build_log/phase-N.md` with: what was built, design decisions and why, dataset or graph statistics, figures to include, results tables, and open questions. Write it in polished prose suitable for lifting into a paper's Methodology, Dataset and Experiments sections.