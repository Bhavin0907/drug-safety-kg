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

The truncated SIDER name is then used in two further ways. As a check, any accepted mapping whose SIDER name exact-matches a different single ingredient is sent to review; this caught chiral switches (citalopram to escitalopram, ofloxacin to levofloxacin) and outright errors (colestipol to alseroxylon). As a final route, a drug still unmapped is mapped from its SIDER name if that name is not shared by several compounds, is not a chemical element name, matches exactly one ingredient, and no UNII or synonym result for the drug points elsewhere (`sider_name_exact`). For drugs whose routes disagree, the SIDER name may break the tie only if its ingredient is one of the disputed candidates (`sider_name_tiebreak`). Finally, 52 manual decisions (`data/manual/sider_decisions.csv`, tracked in version control) resolve the conflict cases, map development codes and brand names (e.g. LY146032 to daptomycin), and exclude 14 combination products and one unreliable record. Approximate and fuzzy-string matches are never accepted automatically; they are written to a review file sorted by each drug's number of side-effect rows.

**Validation.** Where both independent routes produce a single ingredient, they agree for 928 of 930 drugs (99.8%). Single-route mappings were spot-checked on random samples (30 drugs each, fixed seed), together with every tie-break case.

**Final coverage (1,430 drugs with side-effect data).**

| Mapping route | Drugs |
|---|---|
| UNII and synonym routes agree | 903 |
| Synonym route only | 237 |
| UNII route only | 13 |
| SIDER name (exact 117, tie-break 14) | 131 |
| Manual decision | 37 |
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
