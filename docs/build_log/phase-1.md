# Phase 1: Data Ingestion and Cleaning

*Draft in progress. The full entry is written at the end of Phase 1; the notes below are collected step by step.*

## Working notes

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
- The 15 RxNorm split pairs must be merged (or linked) before SIDER, DrugCentral, FDA-label and FAERS edges are joined on RxCUI.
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

**Matching SIDER drugs to structures.** The drug universe is the 1,321 SIDER drugs mapped in Step 2 (1,259 distinct ingredients). Joins use identifiers only, never names, through three independent routes: (1) *RxNorm*, a structure whose direct RxCUIs resolve to the drug's ingredient; (2) *UNII*, a structure sharing a UNII code with the drug's PubChem records (flat and stereo CIDs); (3) *PubChem*, a structure sharing one of the drug's CIDs. A fourth, flagged route links a structure whose parent-match RxCUI resolves to the drug's ingredient (`match_via_parent`), which typically connects a parent drug to its esters and prodrugs. Every candidate structure is then checked against RxNorm:

- *same ingredient*: the structure's direct RxCUIs include the drug's ingredient; kept.
- *no RxCUI*: the structure has no RxNorm identifier; kept (identity rests on UNII or CID).
- *parent only*: the structure has only parent-match RxCUIs; kept only if a UNII also matches.
- *other ingredient*: the structure's direct RxCUIs resolve to a different ingredient; dropped and logged.

Several structures per drug are kept when they resolve to the same ingredient (salt and ester forms); every output row carries its `struct_id`, and collapsing these forms is left to Phase 3. The structure check is necessary because the PubChem and UNII routes are permissive: PubChem synonym lists include the UNIIs of stereoisomers and related forms, so salbutamol's records also match levosalbutamol, and citalopram's match escitalopram. Of 48 candidate rows with a conflicting ingredient, 37 are such genuinely different substances (enantiomers, prodrugs of other drugs, related compounds) and remain dropped.

**Manual decisions.** The remaining conflicts were examined individually and are recorded in `data/manual/drugcentral_decisions.csv` (19 rows, tracked in version control), applied after the automatic rules; each row is keyed by SIDER compound and structure and must name the drug's current ingredient, so a decision cannot silently apply after an upstream mapping changes. In eleven cases DrugCentral attaches an RxCUI that is not the structure's own: a salt of another ingredient (the salicylic acid structure carries *choline salicylate*; edetic acid carries *edetate calcium disodium*), a broader concept (*vitamin D* on ergocalciferol), or one of two RxNorm ingredients for the same compound (*succimer* and *dimercaptosuccinic acid*; *4-aminohippuric acid* and *p-aminohippurate*). For every such structure with a UNII known to RxNav, the structure's own UNII resolves to exactly the SIDER drug's ingredient, which identifies the attached RxCUI as the error. Further rows accept marketed prodrug or ester forms when SIDER records the parent compound (dabigatran etexilate, ceftobiprole medocaril, halobetasol propionate) and keep two candidates dropped (mycophenolate mofetil, a distinct product; human synthetic secretin, where the SIDER record does not identify the product). In total 17 rows accept a structure (16 changing the outcome) and 2 confirm a drop.

**Coverage.**

| Basis of the match (per drug) | Drugs |
|---|---|
| Structure with the same RxNorm ingredient | 1,149 |
| Structure without RxNorm identifier (UNII/CID) | 70 |
| Structure with parent-match RxCUI and UNII agreement | 31 |
| Manual decision only | 16 |
| **Matched** | **1,266 of 1,321 (95.8%)** |
| Unmatched | 55 |

Of the matched drugs, 823 are supported by all three identifier routes, 185 by two, 255 by one and 3 by the parent route alone; 71 drugs keep more than one structure and 35 keep a structure through `match_via_parent`. The matched drugs cover 1,205 of the 1,259 ingredients (95.7%) and 132,402 of the 136,761 mapped SIDER side-effect pairs (96.8%). Most unmatched drugs are ions, elements and mixtures (calcium, zinc, omega-3 esters, dextran). Eight are ordinary drugs, and they show two systematic gaps rather than missing data. For five (paclitaxel, moxifloxacin, flecainide, saquinavir, didanosine), DrugCentral's only RxCUI is an obsolete brand name (e.g. *Taxol*, *Tambocor*) that resolves to no ingredient, while SIDER's PubChem records describe a salt or charged form whose CIDs and UNIIs differ from DrugCentral's. For three ACE inhibitors (perindopril, quinapril, fosinopril), the structure's only RxCUI is a parent match to the active metabolite, and again the SIDER records are salt forms. In all eight cases the DrugCentral structure's own UNII resolves through RxNav to the SIDER drug's ingredient. Perindopril is in any case covered by a second SIDER compound.

**Extracted tables.** Each fact table joins the kept (ingredient, structure) pairs and carries the provenance columns `source` (DrugCentral), `source_version` (56) and `source_date` (2026-09-02), together with DrugCentral's own per-row source fields.

| Output | Rows | Ingredients | Notes |
|---|---|---|---|
| `drugcentral_drug_map` | 1,568 | — | All candidate (drug, structure) rows with routes, check result, parent concept and decision |
| `drugcentral_targets` | 12,804 | 1,095 | 2,458 targets; 1,584 mechanism-of-action rows (1,401 human); flags `is_moa`, `is_human`, `is_cyp` (349), `is_enzyme` (5,498) |
| `drugcentral_indications` | 29,883 | 1,150 | 19,812 contraindications, 8,015 indications, 2,054 off-label uses over 3,243 concepts |
| `drugcentral_pharma_class` | 16,194 | 1,198 | FDA (EPC 1,088, MoA 870, PE 206, CS 306), MeSH PA 5,743, ChEBI roles 7,942 |
| `drugcentral_drug_class` | 1,979 | 1,171 | Membership in 1,270 DDI drug classes |
| `drugcentral_ddi` | 7,437 | — | Class pairs touching a matched drug; 5,645 with both classes matched |

Target activities come from ChEMBL (7,730 rows), WOMBAT-PK (2,120), DrugMatrix (1,539), IUPHAR (719), PDSP (452), the literature (156), drug labels (38) and DrugBank (35); non-human targets are kept and flagged (9,375 of 12,804 rows are human). Indication rows carry an `evidence_tier`: approved indications and label contraindications are `approved` (27,827 rows) and off-label uses `off_label` (2,054). The interaction table is class-level: each row links two DrugCentral drug classes, most of which contain a single drug (e.g. clozapine–fluvoxamine, *Critical*), with a risk level (5,133 *Significant*, 2,254 *Critical*, 26 *Potentially significant*, 15 *Avoid combination*, 9 *Contraindicated*). Expanding class pairs to matched ingredients implies 15,728 distinct ingredient pairs. DrugCentral's `pharma_class.source` column, which names the class vocabulary, is stored as `class_source` to keep it distinct from the provenance column.

**Figures to include.** A per-drug match funnel (1,321 drugs → candidate structures → structure check → manual decisions → 1,266 matched); an UpSet plot of the three identifier routes over matched drugs; a bar chart of interaction rows by risk level.

**Open questions.**
- A fifth route, resolving each DrugCentral structure's own UNII through RxNav, would recover the eight ordinary unmatched drugs above and could replace most wrong-RxCUI manual decisions; it should be evaluated before Phase 3.
- 165 DrugCentral RxCUIs (mostly obsolete brand names) resolve to no ingredient; their structures are reachable only by UNII or CID.
- Parent-only ester structures are kept unevenly (the three SIDER testosterone compounds each keep a different ester) because the UNII test depends on which UNIIs PubChem lists. Phase 3 must collapse salt, ester and parent structures before building `Drug` nodes.
- Two further RxNorm ingredient pairs denote the same compound (*succimer* / *dimercaptosuccinic acid*; *4-aminohippuric acid* / *p-aminohippurate*) and should join the split list in `logs/rxcui_splits.csv`.
- Interactions are recorded between drug classes; Phase 3 must decide whether to expand them to ingredient-level `INTERACTS_WITH` edges (15,728 pairs) or keep class nodes.
