# Knowledge graph ontology (Phase 3)

*2026-12-24. Decisions below were approved before loading. Constraints are created by `src/kg/schema.py`. Counts quoted here come from the Phase 1 tables.*

## Principles

- **One node per thing, one relationship per source assertion.** Nodes are shared across sources; relationships are never shared. The same fact from SIDER and from DrugCentral is two relationships, distinguished by `source` (Novelty 1).
- **Provenance is enforced by the database.** Every relationship must have `edge_id` (unique per type), `source`, `source_version` and `source_date`; Neo4j rejects a relationship without them.
- **Deterministic `edge_id`.** Built from source, type, endpoints and the source's own record id (e.g. `DrugCentral:TARGETS:act:12345`). Reloading a source replaces its own relationships and nothing else. Label-derived edges from Phase 2 are added later with their own `edge_id`s, with no reload.
- **Source evidence is stored as the source gives it.** Nothing is averaged, summarised or imputed on load. Derived values (PRR, ROR, confidence components) are separate properties with their method recorded.

## Nodes

| Label | Key | Main properties | Built from |
|---|---|---|---|
| `Drug` | `rxcui` (RxNorm ingredient) | `name`, `merged_rxcuis` (split partners), `in_prescribable`, `stitch_ids`, `dc_struct_ids`, `fda_set_id`, `faers_drug_route` | 1,259 SIDER-universe ingredients, after split merges (3.2) |
| `Reaction` | `pt_key` (MedDRA PT, case-folded, caret = apostrophe) | `pt_name`, `in_sider`, `in_faers`, `faers_total_reports`, `pt_spellings` | SIDER side-effect PTs, FAERS PTs |
| `Condition` | `condition_id` | `name`, `umls_cui`, `dc_concept_ids`, `snomed_ids`, `semantic_type` | DrugCentral concepts (3,252); SIDER indication PTs. Key: **PROPOSED** (decision 4) |
| `Target` | `target_id` = `dc_target:<id>` | `name`, `target_class`, `genes`, `accession`, `organism`, `tdl` | DrugCentral targets (2,465) |
| `DrugClass` | `class_id` = `dc_class:<vocab>:<code>` or `dc_ddiclass:<name>` | `name`, `class_source`, `class_type`, `is_group`, `n_structs_total` | DrugCentral pharmacologic and DDI classes |

## Relationships

Common properties on every relationship: `edge_id`, `source`, `source_version`, `source_date` (Neo4j date), `source_date_basis`, `source_ref`, `evidence_class` (CLAUDE.md ranking: `regulatory_label`, `curated`, `disproportionality_signal`, `text_mined`), `extraction_method` (`curated`, `count_query`, later `text_mined`). Step 3.5 adds `w_source`, `evidence_strength`, `evidence_rule`, `recency`, `confidence` and `confidence_params`; Phase 4 step 4.7 adds `flag_factor`, `flag_rule`, `absence_factor`, `absence_rule` and `absence_ref`, with `confidence` = `w_source` × `evidence_strength` × `recency` × `flag_factor` × `absence_factor` (`config/confidence.yaml`).

| Type | Pattern | Source (now) | Source evidence fields |
|---|---|---|---|
| `CAUSES` | `(Drug)-[:CAUSES]->(Reaction)` | SIDER 4.1 | `stitch_ids`, `umls_cuis`; frequency rows as parallel lists: `freq_desc`, `freq_lower`, `freq_upper`, `stitch_stereo`; placebo-arm rows in separate lists `placebo_freq_*`; `has_frequency` |
| `REPORTED_WITH` | `(Drug)-[:REPORTED_WITH]->(Reaction)` | FAERS (openFDA 2026-10-28) | 2×2 cells `a, b, c, d`; `n_drug`, `n_reaction`, `n_total`; `prr`, `prr_ci_*`, `ror`, `ror_ci_*` (null below the minimum); `min_reports`; `query_route`, `drug_route`, `pair_method`; `pt_truncated`, `cover_fraction_lower`, `cover_method`; Phase 4 (`shrinkage.py`): `ic_expected`, `ic`, `ic025`, `ic975`, `ic_method`; (`report_cluster.py`): `report_cluster_suspected`, `report_cluster_reason`, `report_cluster_partners`, `two_drug_cooccurrence`, `two_drug_cooccurrence_reason`, `two_drug_cooccurrence_partner`, `report_cluster_version` |
| `INDICATED_FOR` | `(Drug)-[:INDICATED_FOR]->(Condition)` | DrugCentral; SIDER | DrugCentral: `relationship_name`, `evidence_tier` (approved / off_label), `dc_row_ids`, `struct_ids`. SIDER: `method` |
| `CONTRAINDICATED_IN` | `(Drug)-[:CONTRAINDICATED_IN]->(Condition)` | DrugCentral (later: FDA label) | `evidence_tier`, `dc_row_ids`, `struct_ids` |
| `TARGETS` | `(Drug)-[:TARGETS]->(Target)` | DrugCentral (act_table_full) | `act_id`, `act_source`, `act_type`, `act_value`, `act_unit`, `relation`, `action_type`, `moa`, `is_moa`, `is_human`, `is_cyp`, `is_enzyme`, `struct_id`, refs. CYP rows are binding/activity records, **not** metabolism edges |
| `IN_CLASS` | `(Drug)-[:IN_CLASS]->(DrugClass)` | DrugCentral | `class_source`, `class_type`, `struct_ids` |
| `INTERACTS_WITH` | `(Drug)-[:INTERACTS_WITH]-(Drug)` and `(DrugClass)-[:INTERACTS_WITH]-(DrugClass)` | DrugCentral `ddi` (later: FDA label) | `ddi_id`, `ddi_risk`, `description`, `ddi_ref_id`, `source_id`, `level` (`class` / `ingredient`), `derived_from` |

**Later, from Phase 2 (no reload needed).** Label-derived `CAUSES`, `CONTRAINDICATED_IN` and `INTERACTS_WITH` relationships use the same types with `source = "FDA label"`, `source_ref` = set ID, plus `spl_id`, `version`, `sent_id`, `char_start`, `char_end`, `polarity`, `certainty`, `extraction_method = text_mined` and `extractor_version`. Their `edge_id` includes the sentence ID, so they cannot collide with curated edges.

## Class-level interactions (decided, step 3.3)

DrugCentral's `ddi` table links drug *classes*. 7,338 of its 7,466 rows link two classes that each contain one DrugCentral structure (a class named after a single drug, e.g. *clozapine* – *fluvoxamine*), and 5,741 of those have both drugs in the universe; the other 128 rows involve a group class (e.g. *CYP3A4 Substrates*, 157 structures) or a class with no listed structure (counts from the Step 3.3 load). Expanding every row to matched ingredient pairs gives 20,825 (pair, row) combinations over 16,188 distinct pairs.

- **Every row is kept as a class-level edge** between `DrugClass` nodes (`level = class`): this is what DrugCentral asserts.
- **Single-drug classes become ingredient edges** (`level = ingredient`, `derived_from = single_drug_class`), since the class *is* the drug.
- **Group classes are not expanded.** A query reaches them through `(Drug)-[:IN_CLASS]->(:DrugClass)-[:INTERACTS_WITH]-(:DrugClass)<-[:IN_CLASS]-(Drug)`. That is a three-edge path whose confidence Phase 4 can propagate (Novelty 2), instead of thousands of materialised pairs that would look like direct evidence.

## Decisions (approved 2026-12-24)

1. **Interactions.** One `INTERACTS_WITH` edge per (drug pair, DrugCentral `ddi` row): 3,641 pairs come from more than one row and 2,418 of those rows disagree on risk level, so no row is folded into another. Drug–drug edges are stored from the lower to the higher RxCUI and are always queried undirected.
2. **Forms.** SIDER compounds and DrugCentral structures that map to one RxNorm ingredient form one `Drug` node; edges keep their `stitch_ids` / `struct_id(s)`, and `drug_forms` lists every form. Within one source, duplicate rows of the same fact become one edge carrying all row ids: SIDER side effects per (drug, PT); DrugCentral indications per (drug, concept, relationship). Targets stay one edge per activity record. Different RxNorm ingredients that are salt, ester or parent of each other are **not** merged (9 pairs, e.g. isosorbide / isosorbide dinitrate). The 17 RxNorm split pairs are merged, keeping both RxCUIs.
3. **SIDER frequencies.** All frequency rows are kept on the `CAUSES` edge as parallel lists, placebo-arm rows in separate `placebo_freq_*` lists; no summary frequency is stored.
4. **Conditions.** Keyed by UMLS CUI when the source gives one, so DrugCentral and SIDER share condition nodes while their edges stay separate. SIDER `NLP_precondition` rows are not loaded as `INDICATED_FOR`.
5. **Classes.** FDA EPC, MoA, PE, CS, EXT; MeSH PA; DrugCentral DDI classes. ChEBI roles and FDA Chemical/Ingredient entries are not loaded.
6. **FAERS.** Minimum 3 reports for PRR and ROR (and their 95% intervals); edges for every pair with at least one report carry the raw 2×2 counts. The 3,493 exact-zero pairs get no edge and are written to a table (`faers_zero_pairs`) for Phase 4.
7. **SIDER `source_date` = 2015-10-21**, the timestamp of the SIDER 4.1 files, used as a proxy for the release date (no release date is stated in the data); recorded on every SIDER edge as `source_date_basis`.
8. **Confidence parameters** are read from `config/confidence.yaml` and are provisional until Phase 4.
