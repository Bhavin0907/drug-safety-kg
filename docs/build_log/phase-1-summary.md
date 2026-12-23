# Phase 1 summary: data sources and preparation

*Draft prose for the paper's Dataset section. Every number comes from the logged pipeline runs recorded in `docs/build_log/phase-1.md`, which also holds the per-step details, figures and open questions.*

## Overview

The knowledge graph draws on five public sources of drug safety evidence and one annotated corpus. Side-effect data from SIDER define the drug universe; drug–target activities, indications and contraindications, pharmacological classes and drug–drug interactions come from DrugCentral; regulatory warnings, contraindications, interactions and adverse reactions come from FDA drug labels; and post-marketing signal counts come from the FDA Adverse Event Reporting System (FAERS). The DDIExtraction 2013 corpus is held out as an evaluation benchmark for the extraction components and contributes nothing to the graph. All drugs are normalized to ingredient-level concepts of RxNorm, the US National Library of Medicine's drug terminology, using its public-domain Current Prescribable Content release supplemented by the RxNav service. Every record that will become a graph relationship keeps its source, the source's version or release date, and a reference to the original record, so that the same fact reported by two sources can be represented as two separately attributed edges.

Table 1 summarizes the sources after preparation. Coverage is measured against the drug universe of 1,321 SIDER drugs, which map to 1,259 distinct RxNorm ingredients.

**Table 1.** Data sources after preparation.

| Source (version) | Content used | Size after preparation | Drug coverage |
|---|---|---|---|
| SIDER 4.1 (2015) | Drug–side-effect pairs, frequencies, indications (MedDRA preferred terms) | 145,321 drug–side-effect pairs over 4,251 terms | 1,321 of 1,430 drugs mapped (92.4%), carrying 94.1% of pairs |
| DrugCentral (release 56, September 2026) | Targets and mechanisms, indications, contraindications, off-label uses, pharmacological classes, interactions | 12,875 target activities; 30,191 indication-type rows; 16,344 class assignments; 7,466 class-level interactions | 1,271 drugs (96.2%) |
| FDA drug labels (openFDA) | Boxed warning, contraindications, warnings and precautions, drug interactions, adverse reactions, mechanism of action | 1,019 current labels | 1,074 drugs (81.3%); 1,019 ingredients (80.9%) |
| FAERS (openFDA release of 28 October 2026, reports through the third quarter of 2026) | Report counts per drug, per reaction and per drug–reaction pair | 21,054,159 reports; 991,903 drug–reaction counts | 1,266 drugs (95.8%); 1,205 ingredients (95.7%) |
| DDIExtraction 2013 | Annotated sentences with drug mentions and interactions | 8,940 sentences; 18,491 drug mentions; 34,449 candidate pairs (5,000 interactions) | Evaluation only |

Of the 1,321 drugs, 1,048 (79.3%) are covered by all three of DrugCentral, an FDA label and FAERS, 213 by two of them, 41 by one and 19 by none.

## Drug normalization

SIDER identifies drugs by STITCH compound identifiers, which encode PubChem compound identifiers, and lists a drug name truncated to its first word (eleven different compounds are named simply "sodium"). Drugs were therefore mapped through PubChem rather than by name. Each compound's PubChem record was resolved to an RxNorm ingredient by two independent routes, through its FDA Unique Ingredient Identifier (UNII) codes and through exact matches of its title and synonyms, with stereo-specific identifiers used where the stereochemistry-free record was uninformative. Where both routes produced a single ingredient, they agreed for 928 of 930 drugs (99.8%). Conflicts, development codes and brand names were resolved by 53 recorded manual decisions, and fuzzy string matches were never accepted automatically. In total 1,321 of SIDER's 1,430 drugs with side-effect data were mapped; 13 combination products or unreliable records were excluded and 96 remain unresolved.

## Linking the other sources

DrugCentral structures were matched to the SIDER drugs by four identifier routes: RxNorm concepts, UNII codes, PubChem identifiers, and each structure's own UNII resolved through RxNorm. Because DrugCentral's RxNorm annotations sometimes point to a salt of another ingredient, a broader concept or an active metabolite, every candidate structure was checked against both its RxNorm concept and its own UNII. A structure whose identifiers named a different ingredient was rejected, which excluded enantiomers, prodrugs of other drugs and several annotation errors. Twenty-six such cases were decided individually and recorded. The resulting match covers 1,271 drugs; 737 of them are supported by all four identifier routes.

FDA labels were retrieved from openFDA, which serves the current version of each label. For each ingredient, labels were sought by the RxNorm identifiers of its single-ingredient clinical drugs, then by UNII, then by exact name, and the most recent single-ingredient label was kept, preferring prescription labels. A combination-product label was used only when no single-ingredient label existed (28 ingredients), and these are flagged. Label coverage is bounded by what is currently marketed in the United States: among ingredients in RxNorm's prescribable subset, 94.1% have a label, while most of the 240 ingredients without one are discontinued, marketed only outside the US, or are ions and diagnostic agents.

FAERS was accessed only through aggregate count queries, which yield the four margins needed for disproportionality analysis: reports listing the drug and the reaction, reports listing the drug, reports listing the reaction, and all reports. Reports were matched to drugs by UNII and RxNorm identifiers. openFDA fills these harmonized fields only for products with a current label, so for 204 ingredients without identifier matches, FAERS's standardized active-substance field was searched by exact ingredient and salt name; these counts are flagged. Counts include every report that lists the drug, whatever its role in the report. Because openFDA returns at most 1,000 reaction terms per query, the reaction lists of 830 heavily reported drugs omit their rarest terms. For the 566 of these drugs whose omitted terms could still reach three reports, every SIDER side effect missing from the list was counted with its own exact search (20,834 pairs); 13,634 of them reach three reports. With these counts, FAERS contains 108,109 of SIDER's 132,567 ingredient–side-effect pairs (81.6%), 98,041 of them (74.0%) with at least three reports. Side effects outside SIDER's vocabulary that fall below a drug's cut-off are not recovered, which is a limitation of count-query access. Disproportionality scores are computed at graph-construction time, not during data preparation.

## Evaluation corpus

The DDIExtraction 2013 corpus provides 1,017 documents from DrugBank and MEDLINE, split into a training set (714 documents, 27,792 candidate drug pairs, 4,021 interactions), a test set for interaction extraction (191 documents, 5,716 pairs, 979 interactions) and a test set for drug-mention recognition (112 documents). Interactions are typed as effect, mechanism, advice or unspecified interaction; in the training set these account for 1,687, 1,319, 826 and 188 pairs respectively. Mentions are typed as drug, drug group, brand name or substance not approved for human use. Character offsets were verified against the sentence text for all 18,491 mentions.

## Reproducibility

Every remote source was snapshotted or cached before use: the 14 DrugCentral tables (each row count verified against the server), and every RxNav, PubChem and openFDA response. All processing steps are re-runnable scripts with logs, and all manual decisions are stored with written reasons in version-controlled files.
