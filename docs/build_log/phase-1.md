# Phase 1: Data Ingestion and Cleaning

## What was built

Phase 1 turns six public sources into cleaned, identifier-normalized tables (Parquet, `data/processed/`), each produced by a re-runnable, logged script in `src/ingest/`. Every drug is resolved to an ingredient-level RxNorm concept (RxCUI); every row that will later become a graph relationship carries its source, source version or date, and a reference back to the original record (Novelty 1). The drug universe is the set of drugs with side-effect data in SIDER, mapped to RxNorm in Step 2; the other sources are attached to that universe by identifiers rather than names wherever possible, and every name-based or manual decision is flagged and recorded in version-controlled files (`data/manual/`).

| Step | Script | Purpose |
|---|---|---|
| 1 | `rxnorm_lookup.py` | Name and concept lookup from RxNorm to ingredient RxCUI |
| 2 | `sider.py` | SIDER drugs, side effects, frequencies, indications; drug mapping through PubChem |
| 3 | `drugcentral.py` | DrugCentral snapshot; structures matched to SIDER drugs; targets, indications, classes, interactions |
| 4 | `fda_labels.py` | One current FDA label per ingredient from openFDA |
| 5 | `faers.py` | FAERS report counts from openFDA count queries |
| 6 | `ddi2013.py` | DDIExtraction 2013 corpus tables (evaluation only) |

## Dataset statistics

All figures come from the logged runs of the scripts above (`logs/*.log`). Coverage is measured against the drug universe: 1,321 SIDER drugs with side-effect data that map to 1,259 distinct RxNorm ingredients.

| Source (version) | Access | Main tables (rows) | Drug coverage |
|---|---|---|---|
| RxNorm Current Prescribable Content | RRF files | 248,232 concept rows; lookup of 19,882 names over 12,684 resolved concepts | Normalization backbone |
| SIDER 4.1 (2015) | Files | 145,321 drug–side-effect pairs (4,251 MedDRA PTs); 152,035 frequency rows; 15,560 indication rows | 1,321 of 1,430 SIDER drugs mapped to RxNorm (92.4%), carrying 136,761 pairs (94.1%) |
| DrugCentral (release 56, 2026-09-02) | Public PostgreSQL, 14-table snapshot | 12,875 target activities; 30,191 indication/contraindication/off-label rows; 16,344 class rows; 7,466 class-level interactions | 1,271 / 1,321 drugs (96.2%); 1,209 / 1,259 ingredients |
| FDA drug labels (openFDA, effective 2019–2027) | `/drug/label` | 1,019 labels; boxed warning 331, contraindications 963, warnings 974, interactions 735, adverse reactions 964, mechanism 558 | 1,019 / 1,259 ingredients (80.9%); 1,074 / 1,321 drugs (81.3%); 94.1% of Prescribable ingredients |
| FAERS (openFDA release 2026-10-28, through 2026 Q3) | `/drug/event` count queries | 21,054,159 reports; 991,605 drug–term counts; 14,370 term totals | 1,205 / 1,259 ingredients (95.7%; 204 by flagged name match); 1,266 / 1,321 drugs (95.8%) |
| DDIExtraction 2013 | XML corpus | 1,017 documents; 8,940 sentences; 18,491 entity mentions; 34,449 candidate pairs (5,000 positive) | Evaluation benchmark, not linked to the graph |

Across the three sources attached to SIDER's drugs, 1,048 of the 1,321 drugs (79.3%) are covered by all three (DrugCentral, an FDA label and FAERS), 213 by two, 41 by one and 19 by none.

**Figures to include (phase level).** A coverage matrix (UpSet plot) of SIDER drugs across DrugCentral, FDA labels and FAERS; the per-step figures listed below.

## Steps

### Step 1: RxNorm name to ingredient lookup

- **PIN-to-ingredient relation.** In the RxNorm Current Prescribable Content (RRF), a precise ingredient (PIN, typically a salt such as *atorvastatin calcium*) is linked to its base ingredient (IN, *atorvastatin*) by the relation `form_of`, not `precise_ingredient_of`. The latter links PINs to clinical drug components and brand names. Our first implementation assumed `precise_ingredient_of`; a run-time direction check, which verifies the term types at both ends of every relation used, rejected it before any output was written (0 of 4,710 rows matched the expected PIN-to-IN pattern). Using `form_of`, all 1,666 PIN-to-IN pairs matched with no reversed pairs. RRF rows read as "RXCUI2 *RELA* RXCUI1"; e.g. `83366 form_of 83367`.
- **Combinations listing a salt.** 41 multi-ingredient (MIN) `has_part` links point at a PIN rather than an IN; these are resolved through the PIN to its IN, after which all 962 MIN concepts resolve.
- **Unresolved concepts.** 301 PINs have no `form_of` link to an IN in the Prescribable subset; all inspected cases are excipients or contrast agents (e.g. sodium anisate, diatrizoate meglumine).
- **Coverage limit.** Discontinued brands (e.g. Coumadin, Vicodin) are absent from the Prescribable subset; such names must be resolved through other routes.
- **Counts (from `logs/rxnorm_lookup.log`).** 248,232 RXNCONSO rows; 5,904 IN, 1,967 PIN, 962 MIN and 4,152 BN concepts; 12,684 of 12,985 concepts resolved to at least one ingredient; 19,882 lookup rows over 15,854 distinct normalised names, of which 14,050 map to a single ingredient and 1,804 to more than one (964 MIN, 826 combination brands, 14 homonyms among allergen extracts and excipients).

### Step 2: SIDER 4.1

**Source tables.** After restricting to MedDRA preferred terms (PT), SIDER 4.1 yields 145,321 drug–side-effect pairs over 1,430 drugs and 4,251 distinct PTs; 152,035 frequency rows (59,542 drug–PT pairs, 19,963 of them placebo-arm rows) over 968 drugs; and 15,560 indication rows (15,083 drug–PT pairs; 8,782 text mentions, 4,840 NLP-detected indications, 1,938 NLP-detected preconditions). All side-effect and frequency rows join to the 1,430 compounds of `drug_names.tsv`; 165 indication rows refer to 77 STITCH compounds that have no side-effect data. These 77 are mapped but flagged `in_drug_names = false`; the drug universe is the 1,430 compounds with side-effect data. Every frequency row is kept, since one drug–PT pair can be reported by several labels; aggregation is deferred to Phase 3.

**Truncated drug names.** SIDER's `drug_names.tsv` keeps only the first whitespace-delimited token of each drug name: none of its 1,430 names contains a space, and 67 names are shared by 153 STITCH compounds. Eleven distinct compounds are all named "sodium" (one is cromolyn sodium, PubChem CID 2881); "methylene" denotes both methylene blue (CID 4139) and medronic acid (CID 16124); "arsenic" denotes arsenic trioxide and "nitric" nitric oxide. A first, name-based mapping produced confident but wrong matches (methylene blue to methylene chloride, nitric oxide to nitric acid) and collapsed unrelated drugs onto one ingredient. RxNav's approximate-term matcher made this worse on the fragments ("graphene" to natural graphite, "x" to simethicone), and its scores did not separate correct from incorrect matches. That run was discarded, and drugs are instead mapped through PubChem compound identifiers.

**Mapping pipeline.** The flat STITCH identifier encodes a PubChem compound ID with stereochemistry removed (CID1*xxxxxxxx* corresponds to PubChem CID *xxxxxxxx*); the stereo STITCH identifiers in `meddra_all_se.tsv` give the stereo-specific CIDs. Each PubChem record (title and synonym list, 2,097 records cached) is resolved to an RxNorm ingredient (TTY = IN) by two independent routes:

1. *UNII route.* FDA UNII codes among the synonyms are resolved through RxNav, which covers all of RxNorm rather than only the Prescribable subset, and then to the ingredient concept.
2. *Synonym route.* The title and all synonyms are exact-matched against the Step 1 lookup, using only names that denote a single ingredient. If none matches, the title and the first ten name-like synonyms are sent to RxNav's exact search. An RxNav-only result is accepted only if the title matched or at least two synonyms agree; RxNav's normalised search mode was dropped after it mapped an amiloride product to etomidate through the synonym "Amidal". A name with no exact hit is retried once after removing trailing salt, ion and hydrate words from a fixed list (e.g. *cytarabine hydrochloride* to *cytarabine*); results that depend on this are labelled `_stripped`.

PubChem synonym lists contain unrelated product names (acetaminophen's include the brands of a menthol and a calcium-carbonate product), so unanimity among synonyms is too strict. When synonyms point to several ingredients, the title's ingredient is chosen if it has at least two hits and at least two thirds of all synonym hits (the majority rule). A record is accepted when its UNII and synonym results agree, or when only one route answers; UNIIs pointing to several ingredients, or a UNII contradicting the synonym choice, send the drug to review.

Because the flat CID removes stereochemistry, it often carries only systematic names (adenosine's flat CID has 170 synonyms but not "adenosine") and merges a drug with its enantiomers (esomeprazole's flat CID is omeprazole). The stereo CIDs are therefore resolved separately. If the flat CID yields nothing, the stereo result is used (`_stereo`); stereo CIDs that disagree with each other send the drug to review. A stereo result that contradicts an accepted flat result is not trusted on its own: for some racemic drugs SIDER's stereo identifier is a single enantiomer, and unconditionally preferring it mapped salbutamol to levalbuterol and zopiclone to eszopiclone. The stereo result overrides the flat one (`_stereo_override`) only when the SIDER name, by lookup or RxNav exact search, names the stereo ingredient. Of 18 such cases, 5 were overridden (e.g. esomeprazole, cisatracurium, dexrazoxane) and 13 kept the flat result.

The truncated SIDER name is then used in two further ways. As a check, any accepted mapping whose SIDER name exact-matches a different single ingredient is sent to review; this caught chiral switches (citalopram to escitalopram, ofloxacin to levofloxacin) and outright errors (colestipol to alseroxylon). As a final route, a drug still unmapped is mapped from its SIDER name if that name is not shared by several compounds, is not a chemical element name, matches exactly one ingredient, and no UNII or synonym result for the drug points elsewhere (`sider_name_exact`). For drugs whose routes disagree, the SIDER name may break the tie only if its ingredient is one of the disputed candidates (`sider_name_tiebreak`). Finally, 53 manual decisions (`data/manual/sider_decisions.csv`, tracked in version control) resolve the conflict cases, map development codes and brand names (e.g. LY146032 to daptomycin), and exclude 14 combination products and one unreliable record. One of them was added during Step 3: the SIDER compound CID 9810131, whose PubChem title is *ceftaroline fosamil*, had been tie-broken by its SIDER name to *ceftaroline*; DrugCentral's structure identifiers exposed the error and the decision now maps it to *ceftaroline fosamil*. Approximate and fuzzy-string matches are never accepted automatically; they are written to a review file sorted by each drug's number of side-effect rows.

**Validation.** Where both independent routes produce a single ingredient, they agree for 928 of 930 drugs (99.8%). Single-route mappings were spot-checked on random samples (30 drugs each, fixed seed), together with every tie-break case.

**Final coverage (1,430 drugs with side-effect data).**

| Mapping route | Drugs |
|---|---|
| UNII and synonym routes agree | 903 |
| Synonym route only | 237 |
| UNII route only | 13 |
| SIDER name (exact 117, tie-break 13) | 130 |
| Manual decision | 38 |
| **Mapped** | **1,321 (92.4%)** |
| Excluded (combination products, unreliable record) | 13 |
| In review or unmapped | 96 |

Of the mapped drugs, 373 were resolved through stereo CIDs, 35 depend on salt stripping and 18 on the majority rule; 200 map to ingredients outside the Prescribable subset (`in_prescribable = false`, e.g. withdrawn drugs). Excluding the 13 out-of-scope drugs, 93.2% of drugs are mapped. Mapped drugs carry 136,761 of 145,321 side-effect pairs (94.1%; 94.8% of in-scope pairs), 146,930 of 152,035 frequency rows (96.6%) and 14,451 of 15,560 indication rows (92.9%). The 96 drugs left in review hold 7,502 side-effect pairs; 34 of them have SIDER names shared by several compounds.

**Outputs.** `sider_drugs`, `sider_side_effects`, `sider_frequencies`, `sider_indications` and `sider_fuzzy_review` (Parquet, `data/processed/`); `logs/sider_report.txt` (full mapping report); `logs/rxcui_splits.csv` (15 pairs of RxNorm ingredients that denote the same substance, e.g. *calcium* / *calcium ion*, *mesna* / *2-mercaptoethanesulfonic acid*, recorded for merging in Phase 3).

**Figures to include.** A mapping funnel (Sankey) from 1,430 SIDER compounds through the PubChem, stereo, SIDER-name and manual stages to mapped, excluded and review; a bar chart of side-effect pairs covered per route.

**Open questions.**
- 53 ingredients are shared by more than one SIDER compound (mostly salt and ester variants such as betamethasone valerate and dipropionate). Phase 3 must decide how their side-effect sets are merged into one `Drug` node.
- The RxNorm split pairs (15 after Step 2, 17 after Step 3) must be merged (or linked) before SIDER, DrugCentral, FDA-label and FAERS edges are joined on RxCUI.
- The tie-break mapped SIDER "chloride" to *chloride ion*; like element names, this may be a counter-ion fragment and should be reviewed.
- 96 drugs (7,502 side-effect pairs) remain unresolved; the largest are listed at the top of the review file.

### Step 3: DrugCentral

**Source and snapshot.** DrugCentral is read from its public PostgreSQL server, release 56 (database timestamp 2026-09-02). Fourteen tables are copied to `data/raw/drugcentral/` as Parquet, selecting named columns only, so that every downstream number is computed from a fixed local snapshot rather than a live server. Single `SELECT` statements on the larger tables stalled repeatedly on the public server, so every table with more than 5,000 rows is downloaded in chunks of 2,000 rows using keyset pagination on its primary key (ordered `LIMIT`/`OFFSET` where no single-column key exists), with each chunk saved as it arrives and skipped on resumption. After download, the row count of every saved table, and its number of distinct primary-key values, is compared with `SELECT count(*)` on the server; the run stops on any mismatch. All 14 tables matched, including the target-activity table, which was downloaded across two sessions (22,364 rows and 22,364 distinct activity IDs locally and on the server).

| Table | Rows | Content |
|---|---|---|
| `identifier` | 87,135 | External identifiers per structure (RxNorm, UNII, PubChem CID, …) |
| `omop_relationship` | 42,515 | Indications, contraindications and off-label uses (OMOP/SNOMED concepts) |
| `pharma_class` | 33,079 | Pharmacological classes (FDA EPC/MoA/PE/CS, MeSH PA, ChEBI roles) |
| `act_table_full` | 22,364 | Drug–target bioactivities with mechanism-of-action flags |
| `target_component` | 22,691 | Target components (proteins, genes) |
| `ddi` | 7,621 | Class-level drug–drug interactions with risk level |
| `structures` | 5,116 | Active pharmaceutical ingredients |
| `struct2drgclass` | 4,560 | Structure membership in DDI drug classes |
| `td2tc` | 4,292 | Target-to-component links |
| `drug_class` | 3,855 | DDI drug classes |
| `target_dictionary` | 3,608 | Targets |
| `data_source`, `ddi_risk`, `dbversion` | 13, 6, 1 | Lookup tables and release metadata |

**Resolving DrugCentral's RxNorm identifiers.** DrugCentral attaches 3,575 distinct RxCUIs to its structures, but these are a mixture of term types (ingredients, salt-level precise ingredients, brand names and concepts outside the Prescribable subset). Each is resolved to ingredient level (TTY = IN): 2,045 through the Step 1 lookup and 1,530 through RxNav; 165 resolve to no ingredient, most of them obsolete brand names. DrugCentral also flags 131 of its 3,661 RxNorm identifier rows with `parent_match`, meaning the RxCUI denotes a related parent or active-moiety concept rather than the structure itself; for instance, the only RxCUI on the ramipril structure is that of its active metabolite ramiprilat, and temsirolimus carries sirolimus. Treating these as the structure's identity first produced false conflicts (ramipril "resolving" to ramiprilat) and false links (SIDER's *fluticasone* reaching *fluticasone furoate* only through the parent concept). Parent-match identifiers are therefore separated from direct ones.

**Matching SIDER drugs to structures.** The drug universe is the 1,321 SIDER drugs mapped in Step 2 (1,259 distinct ingredients). Joins use identifiers only, never names, through four independent routes:

1. *RxNorm*: a structure whose direct RxCUIs resolve to the drug's ingredient.
2. *UNII*: a structure sharing a UNII code with the drug's PubChem records (flat and stereo CIDs).
3. *PubChem*: a structure sharing one of the drug's CIDs.
4. *Structure UNII* (`struct_unii_rxnav`): the structure's own UNII codes, resolved through RxNav to an RxNorm ingredient, include the drug's ingredient. This route is independent of the RxCUIs that DrugCentral attaches. Of 5,136 distinct structure UNIIs, 2,446 resolve to an ingredient; of the 2,301 structures with an ingredient from both a direct RxCUI and their own UNII, 39 disagree entirely.

A further, flagged route links a structure whose parent-match RxCUI resolves to the drug's ingredient (`match_via_parent`), typically connecting a parent drug to its esters and prodrugs. Every candidate structure is then checked against the two structure-side identities (direct RxCUI and own UNII):

- *other ingredient*: either identity names a different ingredient; dropped, with the source of the conflict recorded (`conflict_source`).
- *same ingredient*: the direct RxCUIs include the drug's ingredient; kept.
- *same ingredient (UNII)*: no direct RxCUI agrees, but the structure's own UNII does; kept.
- *parent only*: the structure has only parent-match RxCUIs; kept only if a UNII from the drug's PubChem records also matches.
- *no RxCUI*: the structure has neither; kept (identity rests on the drug-side UNII or CID).

Several structures per drug are kept when they resolve to the same ingredient (salt and ester forms); every output row carries its `struct_id`, and collapsing these forms is left to Phase 3. The check is needed because the PubChem and UNII routes are permissive: PubChem synonym lists include the UNIIs of stereoisomers and related forms, so salbutamol's records also match levosalbutamol, and citalopram's match escitalopram. The structure's own UNII also exposes errors in DrugCentral's RxNorm annotation in both directions. It confirms the structure when the attached RxCUI is wrong (below), and it rejects structures whose RxCUI is wrong but happens to name the drug: the salicylic acid structure tagged *choline*, calcium dobesilate tagged *dexamethasone*, icodextrin tagged *lactate*. It also stops metabolite drugs from inheriting their prodrug's structure: SIDER's *ramiprilat*, *quinaprilat*, *perindoprilat*, *trandolaprilat* and *fosinoprilat* had reached the corresponding prodrug structures through parent-match RxCUIs and are now dropped, since DrugCentral's facts on those structures describe the prodrugs, which are matched under their own SIDER compounds. Of 73 candidate rows with a conflicting ingredient, 55 remain dropped.

**Manual decisions.** The remaining conflicts were examined individually and are recorded in `data/manual/drugcentral_decisions.csv` (26 rows, tracked in version control), applied after the automatic rules. Each row is keyed by SIDER compound and structure and must name the drug's current ingredient, so a decision cannot silently apply after an upstream mapping changes. The decisions fall into four groups:

- *Wrong attached RxCUI (11 rows).* DrugCentral attaches an RxCUI that is not the structure's own: a salt of another ingredient (the salicylic acid structure carries *choline salicylate*; edetic acid carries *edetate calcium disodium*), a broader concept (*vitamin D* on ergocalciferol), or one of two RxNorm ingredients for the same compound (*succimer* and *dimercaptosuccinic acid*; *4-aminohippuric acid* and *p-aminohippurate*). For every such structure with a UNII known to RxNav, the structure's own UNII resolves to exactly the SIDER drug's ingredient, which identifies the attached RxCUI as the error.
- *Prodrug, ester and inherited forms (8 rows).* These accept marketed prodrug or ester forms when SIDER records the parent compound (dabigatran etexilate, ceftobiprole medocaril, halobetasol propionate) and keep two candidates dropped (mycophenolate mofetil, a distinct product; human synthetic secretin, where the SIDER record does not identify the product).
- *Imprecise UNII mapping (5 rows).* The structure's RxCUI names the drug, but RxNav maps its UNII to a related concept: tocofersolan to *alpha tocopherol*, phytomenadione to *vitamin K1*, estrone sulphate to *estrone*, lactic acid to *DL-lactic acid*.
- *Duplicate RxNorm ingredients (2 rows).* The structure's UNII maps to a second RxNorm ingredient for the same compound: *meclofenamate* / *meclofenamic acid*, *risedronate* / *risedronic acid*. Both pairs were added to the RxNorm split list.

The rule outcome is recorded next to every decision: 8 of the 26 rows now agree with what the automatic rules decide on their own (5 of them because of the structure-UNII route) and are marked `redundant_with_rules` but kept as a record. The other 18 change the outcome.

**Coverage.**

| Basis of the match (per drug) | Drugs |
|---|---|
| Structure with the same RxNorm ingredient (direct RxCUI) | 1,144 |
| Structure confirmed by its own UNII only | 85 |
| Structure without any RxNorm identity (drug-side UNII/CID) | 18 |
| Structure with parent-match RxCUI and UNII agreement | 3 |
| Manual decision only | 21 |
| **Matched** | **1,271 of 1,321 (96.2%)** |
| Unmatched | 50 |

Of the matched drugs, 737 are supported by all four identifier routes, 236 by three, 252 by two and 46 by one; 79 drugs keep more than one structure. The matched drugs cover 1,209 of the 1,259 ingredients (96.0%) and 133,828 of the 136,761 mapped SIDER side-effect pairs (97.9%). The structure-UNII route recovered ten drugs that no other route reached: paclitaxel, moxifloxacin, flecainide, saquinavir and didanosine, whose only DrugCentral RxCUI is an obsolete brand name (*Taxol*, *Moxeza*, *Tambocor*, *Invirase*, *Videx*) resolving to no ingredient; quinapril, fosinopril and a second perindopril compound, whose structures carry only a parent-match RxCUI to the active metabolite; and chromium and natamycin. The 50 unmatched drugs are mostly ions, elements, mixtures and biologics (calcium, lithium, gadolinium, dextran, hetastarch, omega-3 esters, hepatitis B vaccine).

**Extracted tables.** Each fact table joins the kept (ingredient, structure) pairs and carries the provenance columns `source` (DrugCentral), `source_version` (56) and `source_date` (2026-09-02), together with DrugCentral's own per-row source fields.

| Output | Rows | Ingredients | Notes |
|---|---|---|---|
| `drugcentral_drug_map` | 1,583 | — | All candidate (drug, structure) rows: routes, structure-side identities, conflict source, parent concept, rule outcome and manual decision |
| `drugcentral_targets` | 12,875 | 1,097 | 2,465 targets; 1,592 mechanism-of-action rows (1,404 human); flags `is_moa`, `is_human` (9,424), `is_cyp` (350), `is_enzyme` (5,512) |
| `drugcentral_indications` | 30,191 | 1,154 | 20,034 contraindications, 8,107 indications, 2,048 off-label uses over 3,252 concepts |
| `drugcentral_pharma_class` | 16,344 | 1,201 | FDA (EPC 1,096, MoA 874, PE 207, CS 310), MeSH PA 5,785, ChEBI roles 8,032 |
| `drugcentral_drug_class` | 1,994 | 1,174 | Membership in 1,280 DDI drug classes |
| `drugcentral_ddi` | 7,466 | — | Class pairs touching a matched drug; 5,853 with both classes matched |

Target activities come from ChEMBL, WOMBAT-PK, DrugMatrix, IUPHAR, PDSP, the literature, drug labels and DrugBank; non-human targets are kept and flagged. Indication rows carry an `evidence_tier`: approved indications and label contraindications are `approved` (28,141 rows) and off-label uses `off_label` (2,048). The interaction table is class-level: each row links two DrugCentral drug classes, most of which contain a single drug (e.g. clozapine–fluvoxamine, *Critical*), with a risk level (5,159 *Significant*, 2,257 *Critical*, 26 *Potentially significant*, 15 *Avoid combination*, 9 *Contraindicated*). Expanding class pairs to matched ingredients implies 16,188 distinct ingredient pairs. DrugCentral's `pharma_class.source` column, which names the class vocabulary, is stored as `class_source` to keep it distinct from the provenance column.

**Figures to include.** A per-drug match funnel (1,321 drugs → candidate structures → structure check → manual decisions → 1,271 matched); an UpSet plot of the four identifier routes over matched drugs; a bar chart of interaction rows by risk level.

**Open questions.**
- 165 DrugCentral RxCUIs (mostly obsolete brand names) resolve to no ingredient; their structures are reachable only through UNII or CID.
- Ester structures reached through parent-match RxCUIs are kept unevenly, because the UNII test depends on which UNIIs PubChem lists. Phase 3 must collapse salt, ester and parent structures before building `Drug` nodes.
- Two further RxNorm ingredient pairs denote the same compound (*succimer* / *dimercaptosuccinic acid*; *4-aminohippuric acid* / *p-aminohippurate*) and are candidates for the split list (`logs/rxcui_splits.csv`, now 17 pairs).
- Interactions are recorded between drug classes; Phase 3 must decide whether to expand them to ingredient-level `INTERACTS_WITH` edges (16,188 pairs) or keep class nodes.

### Step 4: FDA drug labels

**Source.** Structured Product Labeling (SPL) documents are retrieved from the openFDA drug label endpoint (`/drug/label`), which serves the current version of each label set. Every API response is cached unchanged in `data/raw/fda_labels/` before use (4,636 responses, 193 MB), so the step is resumable and repeatable; requests use an API key, stay below 200 per minute and back off on HTTP 429, server errors and network failures.

**Finding a label by identifier.** Labels are sought for the 1,259 ingredients of the SIDER drug universe. openFDA annotates each label with product-level RxCUIs (clinical drugs, TTY = SCD/SBD), not ingredient RxCUIs, so three identifier routes are tried in order:

1. *RxCUI*: the ingredient's single-ingredient clinical drugs, obtained from RxNav, matched against `openfda.rxcui`.
2. *UNII*: the ingredient's UNII codes, including those of its salt forms (RxNorm MTHSPL substance rows for the ingredient and its precise ingredients, plus RxNav's UNII code), matched against `openfda.unii`. Salt UNIIs matter: labels carry the UNII of the marketed salt (e.g. metformin hydrochloride), not of the base compound.
3. *Name*: the ingredient name against `openfda.generic_name`, then `openfda.substance_name`, accepted only if a label name equals the ingredient name exactly after removing salt words.

Among the labels a route returns, the one with the most recent `effective_time` is taken as the current label, with prescription labels preferred over OTC labels. A label is accepted only if it describes a single active ingredient (one UNII, else one substance name, else generic names not joined by "and"). Some labels carry no UNII or substance annotation at all, and an early version of this check rejected them, which wrongly excluded drugs such as cabazitaxel. Only when no single-ingredient label exists anywhere is the newest combination-product label found by the RxCUI or UNII route used; these 28 labels are flagged `is_combination` with their substances listed, since their sections describe the combination (e.g. sulfamethoxazole through sulfamethoxazole–trimethoprim, piperacillin through piperacillin–tazobactam). For every label we store the route, the matching identifiers, the openFDA `set_id`, SPL `id` and `version`, the effective date and the label's own RxCUI and UNII annotations.

**Coverage.** 1,019 of the 1,259 ingredients (80.9%) have a label, covering 1,074 of the 1,321 SIDER drugs (81.3%) and 120,419 of the 136,761 mapped SIDER side-effect pairs (88.1%). Labels were found through the RxCUI route for 954 ingredients, the UNII route for 55 and the name route for 10. 977 labels are prescription labels and 42 OTC labels. Coverage is limited by what openFDA serves, not by the matching: among ingredients in the RxNorm Prescribable subset, 1,003 of 1,066 (94.1%) have a label, against 16 of the 193 outside it. Of the 240 ingredients without a label, 66 have no clinical drug in RxNorm at all (ions, contrast and imaging agents, products never marketed in the US), and 174 have RxNorm clinical drugs but no current label in openFDA, being discontinued or marketed only outside the US (e.g. cerivastatin, rofecoxib, domperidone, bezafibrate). Effective dates run from December 2019 to January 2027, with 864 labels (85%) dated 2026; one label carries a future effective date in the source and is kept as given.

**Sections.** The six sections used downstream are stored as text, together with the pre-2006 `warnings` and `precautions` sections, which older (non-PLR) labels carry instead of *Warnings and Precautions*.

| Section | Labels with section (n = 1,019) | PLR labels (n = 578) | Older-format labels (n = 441) |
|---|---|---|---|
| Boxed warning | 331 | 211 | 120 |
| Contraindications | 963 | 578 | 385 |
| Warnings and precautions | 578 | 578 | 0 |
| Warnings (older format) | 399 | 3 | 396 |
| Precautions (older format) | 382 | 2 | 380 |
| Drug interactions | 735 | 517 | 218 |
| Adverse reactions | 964 | 577 | 387 |
| Mechanism of action | 558 | 516 | 42 |

Warning text of either kind is present in 974 labels. *Mechanism of action* is a separate section mainly in the newer format; in older labels it sits inside *Clinical Pharmacology*, which is not extracted.

**Outputs.** `fda_labels` (one row per ingredient: route, identifiers, set ID, version, effective date, product type, flags and section text, with provenance `source`, `source_date` = effective date, `source_ref` = set ID and `evidence_strength` = `regulatory_label`) and `fda_label_drugs` (one row per SIDER drug, with the label that covers it).

**Figures to include.** Coverage by route and by RxNorm Prescribable status; a section-presence heat map split by label format.

**Open questions.**
- Drugs without a current label (240 ingredients) can only receive label-grade evidence from an archive such as DailyMed; this is outside the current source list.
- Older-format labels hold mechanism text inside *Clinical Pharmacology*; Phase 2 may need to extract it there.
- The 28 combination labels attribute combination-level warnings to a single ingredient; Phase 3 should either down-weight them or attach them to a combination node.

### Step 5: FAERS report counts

**Source and snapshot.** Spontaneous adverse-event reports come from the FDA Adverse Event Reporting System through the openFDA drug event endpoint (`/drug/event`). Only aggregate count queries are issued; no case-level records are downloaded. The snapshot is the openFDA release of 2026-10-28, holding 21,054,159 reports received between 24 December 1986 and 30 September 2026 (latest quarter 2026 Q3). Every response is cached in `data/raw/faers/` before use. All 37,138 of the 42,224 cached responses that carry metadata report the same release date; the other 5,086 are "no matches" answers, which openFDA returns without metadata. The counts therefore form one consistent snapshot even though they were collected over several sessions.

**What is counted.** Disproportionality measures such as the proportional reporting ratio (PRR) and reporting odds ratio (ROR) need the four margins of a 2×2 table: reports with the drug and the reaction, reports with the drug, reports with the reaction, and all reports. These are collected here and the measures themselves are computed in Phase 3. For each ingredient, the step records the number of reports listing the drug and, with a count query over MedDRA preferred terms (`patient.reaction.reactionmeddrapt`), the number of those reports listing each term. For the database as a whole, it records the total report count and the number of reports for every preferred term that appears in any drug's counts: 1,000 terms come from one database-wide count query (openFDA's maximum per query) and the remaining 13,432 from one search each. 126 terms contain characters that openFDA's query parser rejects (e.g. *5^NUCLEOTIDASE INCREASED*); for these, the exact term's count is read from a count query over the reports whose terms contain its words as a phrase, which is exact because every report with the term is in that set. All 14,432 term spellings were resolved; after the spelling merge below they form 14,370 terms, 10 of which have a total of 0 (SIDER terms that no FAERS report uses).

**Identifying the drug.** Reports are matched to an ingredient by identifiers first: its UNII codes, including salt forms, against `patient.drug.openfda.unii`, or its single-ingredient clinical drugs against `patient.drug.openfda.rxcui`. openFDA fills these harmonized fields only from products with a current label, so every ingredient without a current label (Step 4) receives no reports this way, including widely used drugs such as rofecoxib and domperidone. For ingredients with no report by identifier, FAERS's own standardized active-substance field (`activesubstancename`) is searched with the exact RxNorm ingredient name and its salt-form names. These name-based counts are flagged (`query_route = activesubstance_name`) so that later phases can weight or exclude them. Count queries cannot tie a drug's role (primary suspect, concomitant) to the matched entry, so counts include every report that lists the drug in any role.

**Coverage.** 1,205 of the 1,259 ingredients (95.7%) have at least one report: 1,001 by identifier and 204 by the active-substance name (median 151 reports per name-matched ingredient). This covers 1,266 of the 1,321 SIDER drugs (95.8%). The 54 ingredients without reports are mostly ions, diagnostic and imaging agents, and metabolite records (e.g. *ramiprilat*), together with a few discontinued drugs (dothiepin, floxacillin, lisuride).

| Reports per ingredient | Ingredients |
|---|---|
| 0 | 54 |
| 1–9 | 41 |
| 10–99 | 95 |
| 100–999 | 238 |
| 1,000–9,999 | 371 |
| ≥ 10,000 | 460 |

The 95 ingredients with fewer than 100 reports, and especially the 41 with fewer than 10, will yield few or no drug–reaction pairs that meet the usual minimum of three reports for a signal; that threshold is applied in Phase 3 rather than here. The drug–reaction table is built from 994,196 counts: 971,069 from the top-1,000 lists (888,462 by identifier, 82,607 by name), 20,834 exact pair counts and 2,293 exact counts of variant spellings (both below). Merging the spelling variants gives 991,605 rows over 14,370 distinct terms, of which 779,223 have at least three reports. FAERS reports 108,140 of the 132,567 SIDER ingredient–term pairs (81.6%; 98,090 or 74.0% with at least three reports), and 4,022 of SIDER's 4,149 preferred terms are reported with at least one drug of the universe. From the top-1,000 lists alone these figures are 90,843 pairs (68.5%) and 3,978 terms.

**Truncation.** openFDA returns at most 1,000 terms per count query. The cap affects only the per-drug term lists. The overall report total and all 14,370 per-term totals are exact and unaffected by it, because each is the total of a search rather than an entry in a top-1,000 list. For 830 ingredients the drug's term list reaches the limit, so its rarest terms are missing. The cut-off is low for most of them (median 7 reports at the 1,000th term; under 3 reports for 264 ingredients), but for the most-reported drugs it is higher (90th percentile 71, maximum 443), so some pairs that would pass the three-report minimum are absent. Splitting the query by receipt date does not remove the cap: for metformin, quarterly, monthly and two-week partitions all still returned 1,000 terms.

*Truncation fraction.* For each truncated ingredient, `faers_drug_totals` records how much of the drug's report volume its term list accounts for (`cover_k`, `cover_reports`, `cover_fraction_lower`, `cover_method`), for use in any later weighting. **It is a lower bound computed from each drug's top K terms (median K = 280, minimum 214) rather than all 1,000, because a query naming more terms exceeds openFDA's URL length limit (HTTP 414).** It is the exact share of the drug's reports that list at least one of those K terms: median 0.881, minimum 0.762 across the 830 ingredients. The true coverage of the full 1,000-term list is at least this value. Ingredients whose list is not truncated have a complete list (`cover_method = complete_list`).

*Exact pair counts.* For the 566 truncated ingredients whose cut-off is 3 or more reports, the 20,834 SIDER ingredient–term pairs absent from their lists were fetched with one search per pair (drug query AND exact term), from the same release (2026-10-28). These rows carry `query_route = pair_exact`; rows from the top-1,000 lists carry `query_route = top1000`. All 20,834 searches returned a count directly (none needed the phrase fallback): 17,321 pairs have at least one report and 13,634 at least three, so 13,634 SIDER pairs that pass the signal minimum were missing from the top-1,000 lists. The 3,513 pairs with no report are kept as exact zeros (`n_reports = 0`), which the top-1,000 rows never contain. The pair rows add terms that no top-1,000 list contains: 124 after the spelling merge, of which 44 have at least one report in some pair and 16 at least three; their per-term totals were fetched in the same run. For the other 264 truncated ingredients the cut-off is below 3, so any missing pair has fewer than three reports and falls below the signal threshold.

*Spelling variants.* FAERS stores 61 preferred terms under two spellings, one with an apostrophe and one with a caret in its place (*ADDISON'S DISEASE* and *ADDISON^S DISEASE*), and one term also with a doubled space (*ALLERGIC  EPISODE*). Each spelling has its own reports, and the split is large for some terms: *CROHN'S DISEASE* has 6,865 reports under the apostrophe and 59,092 under the caret. The 62 pairs are merged into one term each (caret read as an apostrophe, whitespace collapsed) by summing their counts, in the drug–reaction table and in the per-term totals alike, so that the numerators and denominators of PRR and ROR use the same definition. Before merging, every spelling missing from a (drug, term) pair was counted exactly: for the 830 truncated drug lists the other spelling may fall below the cut-off, and the `pair_exact` searches had used SIDER's apostrophe spelling only. This took 2,293 searches from the same release (`query_route` includes `spelling_exact`), 1,076 of which found reports. For drugs with a complete list a missing spelling has no reports. Of the 991,605 rows, 2,591 are merged, 1,354 of them with reports under both spellings. Summing would count twice any report listing both spellings of a term; an exact check (searching each term's apostrophe spelling and counting its other spellings in those reports) found one such report across all 62 terms (*ALLERGIC EPISODE*), so the merged totals are exact for the other 61. Each row keeps the raw spellings and their counts (`pt_spellings`, `n_reports_by_spelling`), so the merge can be audited and undone.

*Limitation.* Only SIDER's terms were recovered. Terms outside SIDER's vocabulary that fall below a truncated drug's cut-off are not retrieved, so FAERS-only signals for these 830 ingredients are incomplete. This follows from the count-query design (no case-level downloads) and is stated as a limitation of the graph's FAERS evidence.

**Outputs.** `faers_drug_totals` (per ingredient: route, identifiers or names queried, reports, number of terms returned, truncation flag, truncation fraction `cover_*`), `faers_drug_reactions` (ingredient, term, reports, `drug_route`, `query_route` = `top1000`, `pair_exact` or `spelling_exact`, joined with `+` for merged rows, `pair_method`, `pt_spellings`, `n_reports_by_spelling`), `faers_reaction_totals` (term, reports, how the total was obtained, `pt_spellings`, `n_reports_by_spelling`) and `faers_meta` (overall total, release date, received-date range, latest quarter), each with provenance `source` and `source_date`.

**Figures to include.** A histogram of reports per ingredient (log scale) coloured by route; the share of SIDER pairs found in FAERS.

**Open questions.**
- Truncated drugs (830) lack their rarest terms outside SIDER's vocabulary. If Phase 3 needs FDA-label terms that are absent from SIDER, they can be fetched the same way as the `pair_exact` rows. Whether `cover_fraction_lower` should down-weight FAERS evidence for truncated drugs is a Phase 4 decision.
- Name-matched counts (204 ingredients) depend on FAERS's active-substance coding rather than openFDA harmonization; Phase 3 should test whether they behave like identifier-matched counts before mixing them in one signal model.
- Counts include concomitant mentions; restricting to suspect drugs would need case-level data, which this project does not download.

### Step 6: DDIExtraction 2013 corpus

**Role.** The DDIExtraction 2013 corpus is used only as an evaluation benchmark for the extraction components of Phase 2 (drug mention recognition and interaction classification); none of its content enters the knowledge graph.

**Parsing.** The XML release is parsed into three tables that keep the corpus identifiers: sentences (document and sentence IDs, text), entities (entity ID, character offsets, type, surface text) and candidate pairs (pair ID, the two entity IDs, the interaction flag and type). Three splits are kept separate: the training set, the test set of the interaction-extraction task, and the test set of the drug-recognition (NER) task, each with documents from DrugBank and MedLine. Entity offsets are inclusive character spans, and 49 mentions are discontinuous (several spans, e.g. "(R)- or (S)-warfarin" annotating "(R)-warfarin"). Every span was checked against its sentence: all 18,491 entity texts match their offsets except that one discontinuous mention, whose annotated text joins the two spans without a space; it is kept and flagged. Interaction types keep the corpus labels, *mechanism*, *effect*, *advise* (the corpus spelling of *advice*) and *int*; one positive training pair has no type in the source and is kept with the type left empty.

| Split | Documents (DrugBank / MedLine) | Sentences | Entities | Candidate pairs | Positive pairs |
|---|---|---|---|---|---|
| Train | 714 (572 / 142) | 6,976 | 14,765 | 27,792 | 4,021 |
| Test, DDI task | 191 (158 / 33) | 1,299 | 3,040 | 5,716 | 979 |
| Test, NER task | 112 (54 / 58) | 665 | 686 | 941 | 0 |

| Interaction type | Train | Test (DDI task) |
|---|---|---|
| Effect | 1,687 | 360 |
| Mechanism | 1,319 | 302 |
| Advise | 826 | 221 |
| Int | 188 | 96 |
| (no type) | 1 | 0 |

| Entity type | Train | Test (DDI task) | Test (NER task) |
|---|---|---|---|
| Drug | 9,425 | 1,864 | 351 |
| Group | 3,399 | 667 | 155 |
| Brand | 1,437 | 369 | 59 |
| Drug_n (not approved for human use) | 504 | 140 | 121 |

Positive pairs make up 14.5% of training pairs and 17.1% of DDI-task test pairs; the NER test set has candidate pairs but no positive interactions. The DrugBank part dominates the interaction data (3,789 of 4,021 positive training pairs).

**Outputs.** `ddi2013_sentences`, `ddi2013_entities`, `ddi2013_pairs` (Parquet, `data/processed/`).

**Open questions.** Phase 2 must decide whether entity types *group* and *drug_n* count as drug mentions for normalization scoring, since neither maps to a single RxNorm ingredient.

## Design decisions across the phase

- **Identifiers before names.** Every join between sources uses RxCUIs, UNII codes or PubChem CIDs first. Names are used only where identifiers cannot work (SIDER's truncated names as a last mapping route; FAERS's active-substance name for drugs without current labels), and every such match is flagged.
- **Disagreement is surfaced, not resolved silently.** Where independent identifiers disagree (SIDER's PubChem routes, DrugCentral's RxCUI versus its structure UNII), the record is dropped or sent to review and the reason logged; 53 SIDER and 26 DrugCentral decisions are recorded with reasons in `data/manual/`, and each DrugCentral decision records whether the automatic rules now agree with it.
- **Provenance on every fact row.** Source, version or release date and an original reference (STITCH ID, DrugCentral struct ID, openFDA set ID and version, FAERS release) are kept, so that the same fact from two sources can become two graph edges (Novelty 1).
- **Reproducibility.** All remote data is snapshotted or cached on disk (DrugCentral tables, RxNav, PubChem and openFDA responses), so every number in this entry can be regenerated without network access.

## Open questions for later phases

- **Phase 2.** Mechanism text of older labels sits inside *Clinical Pharmacology*; DDI 2013 entity types *group* and *drug_n* need a normalization policy.
- **Phase 3.** Merge the 17 RxNorm split pairs and collapse salt, ester and parent structures before building `Drug` nodes; decide between class-level and ingredient-level DrugCentral interactions (16,188 implied pairs); fetch FAERS counts for any FDA-label terms of the 830 truncated drugs that are not SIDER terms (SIDER pairs are done); compute PRR/ROR with a minimum-report threshold; decide how combination-label and name-matched FAERS evidence is weighted.
- **Coverage limits.** 240 ingredients have no current FDA label and 54 have no FAERS report; most are discontinued, non-US, diagnostic or ionic substances.

