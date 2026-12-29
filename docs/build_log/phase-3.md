# Phase 3: Knowledge Graph Construction with Provenance

## What was built

Phase 3 loads the Phase 1 tables into a Neo4j property graph (Neo4j 2026.11, Enterprise, with APOC) in which every relationship records the source that asserts it, that source's version and date, and the source's own evidence fields (Novelty 1). The same fact reported by two sources is stored as two relationships, never merged. Every relationship also carries a confidence value built from separately stored components, as input to the uncertainty propagation of Phase 4 (Novelty 2). Each step is a re-runnable, logged script in `src/kg/`. Every load replaces only the relationships of its own source and type, and every relationship has a deterministic identifier, so label-derived edges from Phase 2 can be added later without reloading anything.

| Step | Script | Purpose |
|---|---|---|
| 3.1 | `schema.py` | Node keys; required provenance and unique `edge_id` on every relationship type |
| 3.2 | `reconcile.py` | RxNorm split pairs merged; salt, ester and structure forms collapsed per ingredient |
| 3.3 | `load_curated.py` | Nodes; SIDER and DrugCentral edges |
| 3.4 | `faers_evidence.py` | FAERS 2×2 tables, PRR and ROR; `REPORTED_WITH` edges |
| 3.5 | `confidence.py` (+ `config/confidence.yaml`) | Edge confidence components and their product |
| 3.6 | `validate.py` | Counts, degree distributions, orphans, provenance completeness, spot checks |
| 3.7 | `faers_evidence.py`, `term_filter.py`, `combination_filter.py` (+ `config/term_filter.yaml`) | FAERS `evidence_status`; data-quality flags on FAERS terms and DrugCentral contraindications (flag, never delete) |

The ontology, with every modelling decision and the date it was approved, is in `docs/kg/ontology.md`.

## Graph statistics

All figures are from the logged runs (`logs/kg_*.log`) and `data/processed/kg/validation.json`.

| Node label | Nodes | Key | Median degree (90th pct., max) |
|---|---|---|---|
| Drug | 1,258 | RxNorm ingredient RxCUI | 1,104 (1,363; 2,189) |
| Reaction | 14,417 | MedDRA preferred term (case-folded) | 6 (180; 2,206) |
| Condition | 4,337 | UMLS CUI, else DrugCentral concept | 3 (21; 575) |
| Target | 2,465 | DrugCentral target | 2 (10; 126) |
| DrugClass | 2,660 | DrugCentral class | 2 (24; 267) |

| Relationship | Source | Edges | Mean confidence |
|---|---|---|---|
| CAUSES | SIDER 4.1 | 132,462 | 0.369 |
| REPORTED_WITH | FAERS (openFDA 2026-10-28) | 988,112 | 0.116 |
| INDICATED_FOR | DrugCentral 56 | 9,606 | 0.881 |
| INDICATED_FOR | SIDER 4.1 | 11,590 | 0.560 |
| CONTRAINDICATED_IN | DrugCentral 56 | 19,250 | 0.864 |
| TARGETS | DrugCentral 56 | 12,875 | 0.640 |
| IN_CLASS | DrugCentral 56 | 9,920 | 0.881 |
| INTERACTS_WITH | DrugCentral 56 | 13,207 (7,466 class level, 5,741 ingredient level) | 0.670 |

*Confidence values are from the current graph (configuration `provisional-2026-12-28.4`). They include the Phase 4 changes to c(e): FAERS evidence strength from IC025, flag penalties, absence evidence and a recency floor of 0.7.*
| **Total** | | **1,197,022** | |

No relationship lacks `edge_id`, `source`, `source_version`, `source_date` or `confidence` (checked over all edges), and no node is an orphan. Of the 14,417 reaction nodes, 4,149 come from SIDER and 14,290 from FAERS; the 4,022 terms in both equal the number of SIDER terms that Phase 1 found reported in FAERS. Per drug, the median number of SIDER side effects is 72, of FAERS reactions 1,000 (the openFDA per-query cap, Phase 1 Step 5), of targets 5 and of contraindications 10. 53 drugs have no FAERS edge, 161 no target and 559 no ingredient-level interaction.

**Ontology diagram.**

```mermaid
graph LR
  D[Drug<br/>rxcui] -- "CAUSES<br/>SIDER" --> R[Reaction<br/>pt_key]
  D -- "REPORTED_WITH<br/>FAERS: a,b,c,d, PRR, ROR" --> R
  D -- "INDICATED_FOR<br/>DrugCentral, SIDER" --> C[Condition<br/>condition_id]
  D -- "CONTRAINDICATED_IN<br/>DrugCentral" --> C
  D -- "TARGETS<br/>DrugCentral activity" --> T[Target<br/>target_id]
  D -- "IN_CLASS<br/>DrugCentral" --> K[DrugClass<br/>class_id]
  D -- "INTERACTS_WITH<br/>single-drug classes" --- D
  K -- "INTERACTS_WITH<br/>class level" --- K
```

Every relationship carries `edge_id`, `source`, `source_version`, `source_date`, `source_date_basis`, `source_ref`, `evidence_class`, `extraction_method`, the source's own evidence fields, and `w_source`, `evidence_strength`, `evidence_rule`, `recency`, `confidence`, `confidence_params`. FAERS edges also carry `evidence_status`, `term_flagged`, `term_flags` and `term_flag_detail`; DrugCentral contraindications carry `indication_overlap` (Step 3.7).

**Figures to include.** The ontology diagram above; edges per type and source (bar chart, log scale); degree distributions per node label (log–log); the distribution of edge confidence per source.

## Steps

### Step 3.1: Schema and constraints

Each node label has a node key (unique and required): `Drug.rxcui`, `Reaction.pt_key`, `Condition.condition_id`, `Target.target_id`, `DrugClass.class_id`. For each of the seven relationship types, the database requires `edge_id`, `source`, `source_version` and `source_date`, and `edge_id` is unique, so provenance is enforced by Neo4j rather than by convention: a relationship without it cannot be written. Forty constraints and the supporting indexes were created on the empty database before any data was loaded.

The `edge_id` is built deterministically from the source, the relationship type, the endpoints and the source's own record identifier (for example `DrugCentral:TARGETS:act:<act_id>:<rxcui>` or `FAERS:REPORTED_WITH:<rxcui>:<pt_key>`). Each load script first deletes the relationships of its own type and source and then recreates them, so a re-run replaces exactly what it loaded. Label-derived relationships from Phase 2 will use the same types with `source = FDA label` and identifiers that include the sentence ID, so they can be added without reloading or colliding with curated edges.

### Step 3.2: Identifier reconciliation

**RxNorm split pairs.** The 17 pairs of RxNorm ingredients recorded in Phase 1 as one substance (`logs/rxcui_splits.csv`) are merged, with the side present in the drug universe as the canonical RxCUI and the other kept on the node (`merged_rxcuis`). Twelve pairs have a side with data; only lithium / lithium cation has both sides in the universe, so the 1,259 ingredients of Phase 1 give 1,258 `Drug` nodes. The merge does not mix FAERS routes: lithium cation's identifier search returned 0 reports and only lithium's active-substance-name counts (19,350 reports) are used; the script stops if a merged drug has reports under two routes. After mapping, no Phase 1 table refers to an ingredient outside the universe, except 13 SIDER indication ingredients from compounds without side-effect data, which are not loaded.

**Forms within one ingredient.** SIDER compounds and DrugCentral structures that map to the same RxNorm ingredient are collapsed onto one `Drug` node: 54 ingredients have more than one SIDER compound and 52 more than one DrugCentral structure (up to 9, e.g. testosterone with its cypionate, enanthate and propionate esters; triamcinolone with its acetonide and hexacetonide). Nothing is dropped: `drug_forms` lists all 2,620 (ingredient, source, form) rows with the basis of each match, and every edge keeps the STITCH IDs or structure IDs it came from.

**Ingredients left separate.** RxNorm ingredients that are salt, ester or parent of one another but are distinct ingredients are not merged, because they are different products with different indications and adverse effects: isosorbide (an osmotic diuretic) and isosorbide dinitrate (a nitrate), tenofovir and tenofovir disoproxil, arsenic and arsenic trioxide, and six further pairs (selenium / selenium sulfide, lithium / lithium carbonate, zinc / zinc chloride, lanthanum / lanthanum carbonate, gadopentetate / gadopentetate dimeglumine, secretin / secretin human synthetic). They are listed in `related_ingredients_not_merged`.

### Step 3.3: Curated edges

**What counts as one edge.** Within one source, rows stating the same fact become one relationship that carries all of the source's row identifiers; across sources, nothing is combined.

- *SIDER `CAUSES`*: one per (drug, preferred term): 136,761 side-effect rows give 132,462 edges (Phase 1's 132,567 ingredient–term pairs, less 105 that the two lithium compounds share after the merge). Frequency rows are attached unchanged as parallel lists (`freq_desc`, `freq_lower`, `freq_upper`, compound IDs), with placebo-arm rows in separate `placebo_freq_*` lists; no summary frequency is stored. 55,826 edges have drug-arm frequencies and 11,362 placebo-arm frequencies. Three frequency pairs have no side-effect row and are not loaded.
- *SIDER `INDICATED_FOR`*: 11,590 edges from text-mention (8,130 rows) and NLP-indication (4,405) rows. The 1,854 `NLP_precondition` rows mark a pre-existing condition, not an indication, and are not loaded.
- *DrugCentral `TARGETS`*: one per activity record (12,875), keeping the activity source (ChEMBL, WOMBAT-PK, DrugMatrix, IUPHAR and others), value, unit, action type and flags `is_moa` (1,592), `is_human`, `is_enzyme` and `is_cyp` (350). CYP rows are binding or activity measurements and are **not** read as metabolism edges.
- *DrugCentral `INDICATED_FOR` / `CONTRAINDICATED_IN`*: one per (drug, concept, relationship), 30,191 rows giving 28,856 edges: 19,250 contraindications, 7,615 approved indications, 1,989 off-label uses (`evidence_tier = off_label`) and one each of *reduce risk* and *symptomatic treatment*.
- *DrugCentral `IN_CLASS`*: 9,920 edges: MeSH pharmacological actions 5,535, FDA EPC 1,040, MoA 834, CS 293, PE 201, EXT 24, and 1,993 memberships in DrugCentral interaction classes. ChEBI roles (8,032 rows of generic roles such as "metabolite") and FDA Chemical/Ingredient entries (14) are not loaded.
- *Conditions* are keyed by UMLS CUI where the source gives one, so DrugCentral and SIDER share 933 of the 4,337 condition nodes while their edges stay separate.

**Class-level interactions.** DrugCentral's interaction table links drug *classes*. Every one of its 7,466 rows is loaded as a class-level `INTERACTS_WITH` edge between `DrugClass` nodes, since that is what the source asserts. 7,338 rows link two classes that each contain a single DrugCentral structure (a class that is one drug, e.g. *clozapine* – *fluvoxamine*); where both drugs are in the universe (5,741 rows) the row is also loaded as an ingredient-level edge (`derived_from = single_drug_class`), giving 5,741 edges over 5,711 drug pairs. One edge is kept per (drug pair, row) because 3,641 implied drug pairs come from more than one row and 2,418 of those disagree on the risk level. The 128 rows that involve a group class (e.g. *CYP3A4 Substrates*, 157 structures) or a class with no listed structure are **not** expanded to drug pairs: expanding every row would give 16,188 distinct drug pairs instead of the 5,711 kept, and the inferred pairs would look like direct evidence. A query reaches them as a three-edge path, `(Drug)-[:IN_CLASS]->(DrugClass)-[:INTERACTS_WITH]-(DrugClass)<-[:IN_CLASS]-(Drug)`, whose confidence Phase 4 propagates. Ingredient-level interaction edges are stored from the lower to the higher RxCUI and queried undirected.

**Combination structures.** Two DrugCentral structures were kept in Phase 1 for more than one ingredient (benzamycin for erythromycin and benzoyl peroxide; lutetium (177Lu) chloride for three ions). Their facts are attributed to each ingredient as in Phase 1 and flagged `from_multi_ingredient_structure`.

### Step 3.4: FAERS disproportionality

For each drug–reaction pair, the 2×2 contingency table is built from the Phase 1 counts with merged spelling variants (21,054,159 reports in the openFDA release of 2026-10-28):

|  | Reaction | Other reactions | |
|---|---|---|---|
| Drug | *a* | *b* = *n*<sub>drug</sub> − *a* | *n*<sub>drug</sub> |
| Other drugs | *c* = *n*<sub>reaction</sub> − *a* | *d* = *N* − *n*<sub>drug</sub> − *n*<sub>reaction</sub> + *a* | |

PRR = [*a*/(*a*+*b*)] / [*c*/(*c*+*d*)] and ROR = *ad*/*bc*, each with a 95% confidence interval on the log scale (standard errors √(1/*a* − 1/(*a*+*b*) + 1/*c* − 1/(*c*+*d*)) and √(1/*a* + 1/*b* + 1/*c* + 1/*d*)). They are computed only when *a* ≥ 3, the minimum of Evans et al. (2001), and no cell is empty; otherwise they are null and `stats_status` records why. **Routes never mix:** each drug's *a* and *n*<sub>drug</sub> come from one query route, and the script verifies this for every drug (1,001 drugs by identifier, 204 by active-substance name) and stops on any mix; *n*<sub>reaction</sub> and *N* count all reports and do not depend on how the drug was found. No pair has *a* > *n*<sub>drug</sub> or *a* > *n*<sub>reaction</sub>.

| Pairs | Count |
|---|---|
| With at least one report (edges) | 988,112 |
| … PRR and ROR computed (*a* ≥ 3) | 779,205 |
| … *a* ≥ 3 but a cell empty | 18 |
| … below the minimum (*a* = 1–2) | 208,889 |
| … lower 95% bound of ROR > 1 | 482,806 (62.0% of computed) |
| … PRR ≥ 2 (Evans criterion without the χ² condition) | 392,070 |
| Exact zero (*a* = 0): no edge, written to `faers_zero_pairs` | 3,493 (483 drugs, 1,226 terms) |

The computed pairs plus those with an empty cell equal Phase 1's 779,223 pairs with at least three reports, and the pairs below the minimum equal its 208,889 pairs with one or two reports. Each edge carries the raw cells, the statistics, the query route, `pair_method`, the merged spellings with their counts, the drug's truncation flag and the lower bound of its list coverage (`cover_fraction_lower`, null for complete lists rather than set to 1). The exact-zero pairs, a drug and a SIDER side effect that never co-occur in 21 million reports, are kept out of the graph but saved as weak evidence of absence for Phase 4.

### Step 3.5: Edge confidence

Each relationship carries c(e) = w<sub>source</sub> × evidence strength × recency, with the three components and the rule that produced the evidence strength stored as separate properties next to their product. All parameters are read from `config/confidence.yaml`; editing the file and re-running `confidence.py` updates the graph without reloading. **Every parameter below is provisional, chosen before any calibration, and is to be calibrated in Phase 4.**

| Component | Provisional definition |
|---|---|
| w<sub>source</sub> | FDA label 1.0 (reserved for Phase 2 edges), DrugCentral 0.9, SIDER 0.8, FAERS 0.5 |
| Recency | max(0.7, 0.5<sup>age/10 years</sup>), age from `source_date` to the fixed reference date 2026-12-24 (floor 0.5 in Phase 3, raised to 0.7 in Phase 4) |
| Evidence strength, FAERS | 1 − 2<sup>−IC025</sup> when IC025 > 0, else 0, where IC025 is the lower 95% bound of the Bayesian information component (since Phase 4, step 4.5). Phase 3 used 1 − 1/*L* for the lower 95% bound *L* of the ROR when *L* > 1, else 0 (0 below three reports or with an empty cell); that rule remains selectable in the configuration |
| Evidence strength, DrugCentral interactions | by risk level: Contraindicated 1.0, Avoid combination 0.9, Critical 0.9, Significant 0.7, Potentially significant 0.5 |
| Evidence strength, DrugCentral targets | mechanism-of-action and measured value 1.0; mechanism only 0.9; measured value only 0.7; neither 0.5 |
| Evidence strength, SIDER side effects | numeric frequency above the placebo arm 1.0; numeric, no placebo arm 0.8; descriptive category only ("rare", "postmarketing") 0.7; no frequency 0.6; numeric, not above placebo 0.5 |
| Evidence strength, other types | neutral 1.0 (no rule yet: DrugCentral indications, contraindications and classes; SIDER indications) |

**Source dates.** DrugCentral edges use the database timestamp of release 56 (2026-09-02, recency 0.979) and FAERS edges the openFDA release date (2026-10-28, recency 0.989). SIDER's data states no release date; **2015-10-21 is the timestamp of the SIDER 4.1 files, used as a proxy for the release date**, and is recorded on every SIDER edge as `source_date_basis`. At 11.2 years, every SIDER edge sits on the recency floor (0.5 in Phase 3; 0.7 since Phase 4, see the Phase 4 entry).

**Resulting distributions.** SIDER side effects: 76,636 edges with no frequency, 31,729 with a descriptive category only, 13,007 numeric without a placebo arm, 9,589 above placebo and 1,501 not above placebo; confidence 0.252–0.560 (median 0.336). FAERS: the 449,125 edges with IC025 > 0 score up to 0.494 (90th percentile 0.439, mean 0.255), while the 538,987 edges with IC025 ≤ 0 score 0, so the FAERS median is 0. (Under the Phase 3 ROR rule, 482,806 edges scored up to 0.495 and the FAERS mean was 0.138; the switch is described in Step 3.7 and in the Phase 4 entry.) DrugCentral targets range 0.440–0.881 (median 0.617), interactions 0.440–0.881 (median 0.617), and the rule-less curated types sit at 0.881 (DrugCentral) and 0.560 (SIDER indications).

### Step 3.6: Validation

**Spot checks** (all results in `logs/kg_validate.log`):

1. *Warfarin and CYP2C9 inhibitors.* Warfarin has 17 direct ingredient-level interactions with drugs that are either in DrugCentral's *Strong CYP2C9 Inhibitors* class or have a human CYP2C9 activity record. These include fluconazole, ketoconazole, miconazole, voriconazole and amiodarone (*Critical*, confidence 0.793) and gemfibrozil, fluvastatin and ibuprofen (*Significant*, 0.617). Most partners also carry a human CYP2C9 activity record (e.g. an IC50 for fluconazole, a Ki for gemfibrozil).
2. *Contraindication.* Metformin is contraindicated (DrugCentral, approved tier, confidence 0.881) in lactic acidosis, kidney disease, end-stage renal disease and impaired renal function, the label's principal contraindications. Metformin has 58 DrugCentral contraindication edges in all, and they include concepts that are not contraindications in the label (e.g. "Weight gain finding", "Asthenia"), a property of the source's contraindication list.
3. *High ROR.* Clozapine–agranulocytosis, a well-established signal, has *a* = 2,085 reports among 126,481 clozapine reports, ROR 21.2 (lower bound 20.3), PRR 20.9, IC025 4.15 and confidence 0.467. The ten pairs with the highest lower ROR bound (*a* ≥ 20) are device, procedure and indication terms rather than adverse reactions: copper with *REPRODUCTIVE COMPLICATION ASSOCIATED WITH DEVICE* (intrauterine devices), valrubicin with *BLADDER INSTILLATION PROCEDURE*, atosiban with *NORMAL LABOUR*, and nitisinone with *SUCCINYLACETONE INCREASED*, its treatment biomarker. This is the familiar confounding of FAERS disproportionality by indication and product type, and it shows that the FAERS vocabulary needs a term filter before signals are ranked.
4. *Three-edge path through `IN_CLASS`.* From warfarin through *CYP2C9 Substrates* to the *Strong CYP2C9 Inhibitors* and *Strong CYP2C9 Inducers* classes, the graph reaches 17 drugs at a path-confidence product of 0.342 (0.881 × 0.440 × 0.881). Four of them (rifapentine, floxuridine, nicardipine, tolbutamide) have no direct interaction edge with warfarin, which is the case that the class-level design keeps for Phase 4 to score.

### Step 3.7: Evidence status and data-quality flags

**FAERS evidence status.** More than half of the FAERS edges (538,987 of 988,112) have confidence 0, for reasons that differ and that Phase 4 needs to tell apart. Every `REPORTED_WITH` edge now records its `evidence_status`, and the exact-zero table uses the same vocabulary:

| `evidence_status` | Definition | Pairs | Confidence > 0 | Mean confidence |
|---|---|---|---|---|
| significant | PRR and ROR computed, lower 95% bound of the ROR > 1 | 482,806 | 449,107 | 0.238 |
| not_significant | *a* ≥ 3, lower 95% bound of the ROR ≤ 1 | 296,399 | 0 | 0 |
| too_few_reports | *a* = 1–2 | 208,889 | 0 | 0 |
| not_estimable | *a* ≥ 3 but a cell of the table is empty (in every case *c* = 0: all reports of the term list this drug) | 18 | 18 | 0.304 |
| exact_zero | *a* = 0 by exact pair search; no edge, kept in `faers_zero_pairs` | 3,493 | (no edge) | (no edge) |

`evidence_status` is defined by the ROR, whereas confidence has been computed from IC025 since Phase 4 (step 4.5). The two are deliberately left to disagree, and the disagreement is a finding rather than an error. **33,699 edges that are significant by the ROR have confidence 0**, because their IC025 is at or below 0; they have few reports (median *a* = 5), and at such counts the information component's shrinkage towards 1, together with its wider credibility interval, puts the lower bound of the observed-to-expected ratio at or below 1. In the other direction, the 18 not-estimable edges, for which the ROR is undefined because cell *c* is empty, receive positive confidence, because the information component needs no empty-cell exception. No edge is positive by IC025 and negative by the ROR among the pairs where both are defined. The contrast quantifies how far the choice of disproportionality statistic alone changes the evidence that reaches the graph's confidence values.

**FAERS term filter.** FAERS preferred terms include many that are not adverse reactions: the drug's own indication, devices, procedures, tests and pregnancy itself. Such terms reach extreme disproportionality because they are reported almost only with the products that involve them (Step 3.6). They are flagged, never deleted, by rules in a version-controlled configuration (`config/term_filter.yaml`, version `term-filter-2026-12-24`). Each flag records the rule that fired; no count, statistic or confidence value is changed.

- *Indication.* The term is one of the same drug's DrugCentral indications (approved, off-label, reduce-risk or symptomatic-treatment). Three matching routes are used and recorded per edge: the condition name equals the term (1,294 matches), the condition's SIDER MedDRA term equals the term (2,434), or the condition's UMLS CUI is one of the reaction's SIDER CUIs (2,247).
- *Device, procedure, lab-test and pregnancy-process terms.* These are matched by regular-expression rules on the term, each with an exclusion pattern. No MedDRA licence is available, so the SOC hierarchy cannot be used, and the project keeps no standalone MedDRA term list; the rules are therefore patterns, not enumerated terms. Every rule was checked against the full list of terms it matches before use. Three boundaries are deliberate:
  - Administration-site reactions (catheter-site and implant-site terms) are reactions, not device terms.
  - Pregnancy complications and outcomes (premature delivery, ectopic pregnancy) and contraceptive failure can be drug effects; only pregnancy, labour, delivery and lactation as states, and exposure during them, are flagged.
  - The lab-test rule flags only test names, normal or negative results, and false-positive or interference terms. Abnormal results are adverse events under ICH E2A (e.g. *alanine aminotransferase increased*); the literal pattern for them (terms ending in *increased*, *decreased*, *abnormal*, *positive*, *present*, *detected*, *absent*) would add 1,584 terms and 91,360 edges and is reported, not applied.

| Rule | Terms | Edges flagged | … with ROR lower bound > 1 |
|---|---|---|---|
| procedure | 396 | 9,110 | 4,526 |
| device | 189 | 7,923 | 2,467 |
| pregnancy_process | 39 | 4,327 | 1,928 |
| indication | drug-specific | 2,550 | 2,201 |
| lab_test | 111 | 441 | 211 |
| **Any rule** | | **24,337 (2.5% of 988,112)** | |

Fourteen edges are flagged by two rules (device and procedure 10, lab test and pregnancy 3, indication and pregnancy 1). Of the 20 pairs with the highest ROR (*a* ≥ 3), 5 are flagged: copper with two device terms, valrubicin with *bladder instillation procedure*, atosiban with *normal labour* and pancuronium with *muscle relaxant therapy*. The remaining top 20 holds three different kinds of pair:
- Genuine rare signals, e.g. chloramphenicol with *grey syndrome neonatal*, pentosan polysulfate with *pigmentary maculopathy*, gadoversetamide with *gadolinium deposition disease*.
- Indications the exact matching misses, e.g. miglustat with *Niemann-Pick disease*, primaquine with *Plasmodium vivax infection*, and nitisinone with *succinylacetone increased*, a disease biomarker.
- Clusters of rare terms co-reported with several unrelated drugs, e.g. *amyloid arthropathy* with guanidine at *a* = 56 of 70 reports.

All three groups share a near-empty cell *c*, which makes the ROR point estimate unstable. Ranking such pairs is therefore a question of the disproportionality statistic, not of the term vocabulary (see open questions).

**Contraindications.** The same indication rule applied to DrugCentral `CONTRAINDICATED_IN` edges flags 6 of 19,250 (`indication_overlap`). They are triamcinolone with idiopathic thrombocytopenic purpura, betamethasone with adrenal cortical hypofunction, medroxyprogesterone, norethindrone and progesterone with irregular intermenstrual bleeding, and norethindrone with uterine leiomyoma. These appear to be route- or formulation-specific contraindications, or two label phrases (for example, abnormal versus undiagnosed uterine bleeding) mapped to one concept; this reading has not yet been checked against label text. The rule does not catch the contraindications of metformin that are not in its label (Step 3.6). Those follow a different mechanism, combination-product carry-over, handled by the next rule.

**Combination-product carry-over.** DrugCentral attaches contraindications to ingredients without naming the product label they came from. A combination product's contraindications therefore reach every one of its ingredients. Because the source gives no product, "reached only through a combination" has to be tested against independent evidence. A contraindication *C* of drug *A* is flagged `combination_carryover` only when all four conditions hold for some partner *B*:
1. *A* and *B* are ingredients of the same RxNorm multi-ingredient concept (MIN).
2. *B* has the same DrugCentral contraindication.
3. *B* carries *C* independently: a name of *C* appears in the safety sections of *B*'s single-ingredient FDA label (boxed warning, contraindications, warnings and precautions).
4. No name of *C* appears anywhere in *A*'s single-ingredient label.

Both matches lean towards not flagging. *B*'s test accepts only the condition's own names, while *A*'s test also accepts names without severity qualifiers or "finding"/"disorder", so a missed synonym can only prevent a flag. Pairs where either drug lacks a single-ingredient label are not flagged. Each flagged edge records the partner drugs, the RxNorm products (MIN with brand names) and the partner-product pairs; nothing is deleted and confidence is unchanged.

The graph has 354 RxNorm MINs whose ingredients are all drugs in the graph (216 drugs with at least one partner). Of 5,388 contraindications that a combination partner shares, outcomes are:

| Outcome | Edges |
|---|---|
| Flagged `combination_carryover` | 749 (3.9% of 19,250; 115 drugs) |
| Not flagged: *A*'s own label mentions the condition (plausibly shared) | 957 |
| Not flagged: no partner's label carries it independently | 3,357 |
| Not flagged: no single-ingredient label for *A* or *B* (untestable) | 288 + 37 |

Hydrochlorothiazide is the most frequent origin (202 edges, through its combinations with ACE inhibitors, angiotensin-receptor blockers and beta-blockers), followed by codeine (58), estradiol (51) and hydrocodone (44).

For metformin, 6 of its 58 contraindications are flagged and 52 remain:
- Four from pioglitazone (metformin / pioglitazone): body fluid retention, oedema, fracture of bone, malignant tumour of the urinary bladder.
- Two from glipizide and glyburide (their metformin combinations): fever, haemolytic anaemia.

The carry-over is **bidirectional**. Metformin is the origin of 15 flagged edges on pioglitazone, glyburide and glipizide, among them lactic acidosis and metabolic acidosis on all three, and shock, alcoholism, myocardial infarction and ketoacidosis. Metformin's lactic-acidosis and iodinated-contrast-radiography contraindications appear in DrugCentral under all seven of pioglitazone, rosiglitazone, glyburide, glipizide, sitagliptin, repaglinide and saxagliptin. The contrast-radiography edges are not flagged, because the concept name ("Radiography with IV Iodinated Contrast Agent") does not occur in label prose ("iodinated contrast imaging procedures"). Other carry-over escapes the rule for the same reason, or because the origin is a partner without a single-ingredient label: macular retinal oedema (pioglitazone's label says "macular edema") and weight gain (in DrugCentral only rosiglitazone among metformin's partners carries it, and it fails the label test). The flag is therefore a conservative lower bound on carry-over, not a complete correction.

## Known data-quality limitations

1. **Exact-zero FAERS pairs (3,493 pairs; 483 drugs, 1,226 terms).** These drug–reaction pairs (a drug and a SIDER side effect that never co-occur in 21,054,159 reports) have no edge. They are stored with `evidence_status = exact_zero` in `faers_zero_pairs`. Zero reports is weak evidence of absence: it depends on reporting volume, and many of the drugs have few reports. They are therefore neither asserted nor discarded, and Phase 4 decides their use.
2. **FAERS terms that are not adverse reactions (24,337 flagged edges).** Indications, devices, procedures, tests and pregnancy terms stay in the graph with their flags and full statistics. Two known gaps remain:
   - Indications that exact matching misses (different granularity, such as *Niemann-Pick disease* against a type-specific indication).
   - Product-use and medication-error terms (*drug ineffective*, *off label use*, *product quality issue*), which are not covered by any rule.
3. **Unstable ROR for rare terms.** When almost every report of a term involves the drug (*c* small), the ROR reaches 10<sup>5</sup>–10<sup>7</sup> from a handful of reports. The 18 `not_estimable` edges are the limiting case (*c* = 0).
4. **DrugCentral contraindications pooled across combination products.** Metformin carries contraindications that belong to its combination partners:
   - from the thiazolidinediones: macular retinal oedema, malignant tumour of the urinary bladder, fracture of bone, weight gain;
   - from the sulfonylureas: G6PD deficiency anaemia, haemolytic anaemia, hepatic porphyria.

   Conversely, metformin's own contraindications appear under all seven of pioglitazone, rosiglitazone, glyburide, glipizide, sitagliptin, repaglinide and saxagliptin: lactic acidosis, radiography with iodinated contrast, and cobalamin deficiency. The pattern is consistent with contraindications from combination-product labels being attributed to every ingredient, and it runs in both directions. The edges are kept as DrugCentral asserts them. 749 are flagged `combination_carryover` with the partner and products that explain them (Step 3.7); that rule is conservative and leaves some carry-over unflagged, including the contrast-radiography edges on metformin's partners. Phase 2 label edges will allow each contraindication to be checked against the single-ingredient label. Six further contraindications overlap the same drug's indications (Step 3.7).
5. **SIDER recency.** All SIDER edges sit on the recency floor (0.5 in Phase 3, 0.7 since Phase 4), with a source date that is a file-timestamp proxy (Step 3.5).
6. **Suspected FAERS report clusters (679 flagged edges; 47 terms, 189 drugs; identified in Phase 4).** Some terms have counts concentrated in a group of drugs that must be co-listed on a large share of the term's reports. If drug *i* is on *a*<sub>i</sub> and drug *j* on *a*<sub>j</sub> of a term's *n* reports, at least *a*<sub>i</sub> + *a*<sub>j</sub> − *n* reports list both. Examples:
   - four proton-pump inhibitors on at least 98% of the 797 *renal haemangioma* reports;
   - rheumatoid-arthritis drugs, five vitamins and two corticosteroids (cortisone and the topical desoximetasone) on most reports of *anti-cyclic citrullinated peptide antibody positive*, *rheumatoid factor positive*, *pemphigus* and related terms.

   Such pairs reach very high IC025 because the drugs with few reports in total (cortisone, desoximetasone) have small expected counts; 11 of the 20 pairs with the highest IC025 are flagged. The edges are flagged `report_cluster_suspected` with the reason and the partner drugs (rule in `config/report_cluster.yaml`), never removed, and their confidence is unchanged. **The cause cannot be diagnosed from count queries alone.** The counts prove that the co-listing exists, but not which reports carry it, whether they are duplicates of one case series, or whether the drugs form a real regimen. Real regimens that are not a single RxNorm product (antiretroviral therapy, leukaemia chemotherapy, asthma inhalers) also trigger the rule; for them too the reaction cannot be attributed to one drug from counts. Confirming or ruling out a cluster requires report-level FAERS data (case identifiers and report sources), which this project does not download.

   Terms where only one drug pair meets the rule are not flagged as clusters but carry a separately named flag, `two_drug_cooccurrence` (26 edges on 13 terms, 7 drugs), so that Phase 4 can weight the two cases apart. Twelve of the 13 terms are standard two-drug regimens: tacrolimus with mycophenolate on 11 transplant terms (for example *polyomavirus-associated nephropathy*, forced co-listing on at least 44% of 2,345 reports), and sugammadex with rocuronium on *recurrence of neuromuscular blockade*. The thirteenth, omeprazole with esomeprazole on at least 27% of the 4,638 *nephrogenic anaemia* reports, is not a regimen and resembles the proton-pump-inhibitor pattern above. The same limitation applies.

7. **SIDER indications from text mentions (7,357 edges; identified in Phase 5).** 63.5% of SIDER `INDICATED_FOR` edges (7,357 of 11,590) rest on SIDER's `text_mention` method alone, which records a condition co-mentioned with the drug in label text rather than an asserted indication. Agreement with DrugCentral indications is 12.5%, against 27.4% for NLP-derived edges. The edges are retained with their method recorded. No Phase 4 scoring rule currently reads them, since indication-based flags use DrugCentral, but any future use of SIDER indications would inherit this imprecision.

## Design decisions across the phase

- **Shared nodes, separate edges.** Nodes are identities and are shared across sources; relationships are assertions and are never shared. Conditions are joined across DrugCentral and SIDER by UMLS CUI, and drugs by RxCUI, while each source's edges stay distinct (Novelty 1).
- **Provenance enforced by the database.** Required properties and unique edge identifiers are Neo4j constraints, verified after loading (0 violations).
- **Store the source's evidence, not a summary of it.** Frequency rows, activity records, risk levels and FAERS cells are kept as given; statistics (PRR, ROR) and confidence components are separate, documented properties.
- **Assert only what the source asserts.** Group-class interactions stay class-level; descriptive SIDER frequencies are not turned into numbers; zero-report pairs are not edges; null coverage fractions are not set to 1.
- **Configurable confidence.** c(e) is recomputed from the graph's own properties and a version-tagged config, so Phase 4 can calibrate it without touching the data.

## Open questions for later phases

- **Phase 4: use of the term flags.** Whether flagged FAERS edges are excluded, down-weighted or kept per rule, and whether product-use and medication-error terms need a rule of their own.
- **Phase 4: shrinkage estimator for disproportionality.** The instability of the ROR for rare terms (limitation 3) should be handled by a shrinkage estimator, not by a term filter. A term filter can only remove vocabulary; it cannot stabilise a ratio whose comparator cell is nearly empty, and it would also remove genuine rare signals (chloramphenicol with grey syndrome, pentosan polysulfate with pigmentary maculopathy). Two estimators are standard in pharmacovigilance and citable:
  - The **Information Component** (IC) of the BCPNN, IC = log<sub>2</sub>((*O* + 0.5)/(*E* + 0.5)), with its lower 95% credibility bound **IC025** as the signal criterion (Bate et al. 1998, *Eur J Clin Pharmacol* 54:315–321; Norén, Hopstadius and Bate 2013, *Stat Methods Med Res* 22:57–69). It is used by the WHO Uppsala Monitoring Centre.
  - The **Gamma-Poisson Shrinker** empirical-Bayes geometric mean (**EBGM**, with its lower bound EB05) (DuMouchel 1999, *Am Stat* 53:177–190). It is used by the FDA.

  Both shrink observed-to-expected ratios towards 1 when counts are small. Both can be computed from the cells already stored on each edge (*O* = *a*, *E* = *n*<sub>drug</sub> *n*<sub>reaction</sub>/*N*), so no FAERS data need to be fetched again.
- **Phase 4: non-significant and zero evidence.** 538,987 FAERS edges have confidence 0: 296,399 not significant and 208,889 with too few reports by `evidence_status`, and 33,699 significant by the ROR but with IC025 ≤ 0 (the 18 not-estimable edges now have positive confidence). There are also 3,493 exact zeros without edges. Whether any of these should act as weak negative evidence in noisy-OR combination is a Phase 4 decision.
- **Phase 4: calibration.** All confidence parameters, including the neutral evidence strength of rule-less types and the SIDER recency floor (every SIDER edge is on it), are provisional.
- **DrugCentral contraindications** are pooled across combination products (limitation 4). RxNorm's multi-ingredient products could identify the affected ingredient pairs; FDA label edges from Phase 2 will allow each contraindication to be checked against the single-ingredient label.
- **Phase 2 integration.** Label-derived `CAUSES`, `CONTRAINDICATED_IN` and `INTERACTS_WITH` edges will be added with `source = FDA label` and sentence-level provenance; they need only Drug, Reaction and Condition keys that already exist in the graph.
