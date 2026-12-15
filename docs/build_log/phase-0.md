# Phase 0: Environment and Data Acquisition

The system was implemented in Python 3.11, with the knowledge graph stored in a locally hosted Neo4j graph database (version 2026.11.0) queried through the Cypher language and extended with the APOC procedure library (version 2026.11.0). A local deployment was chosen over a managed free-tier cloud instance because the expected graph size exceeds free-tier node and relationship limits.

Six data sources were selected to cover the principal categories of drug safety knowledge. Official FDA drug labels and FAERS spontaneous adverse event reports are accessed programmatically through the openFDA API. FAERS is used only through aggregate count queries to derive disproportionality statistics, rather than as individual case reports. Drug and target information is obtained from DrugCentral (database version 56) through its public database instance, drug to side effect associations from SIDER 4.1, and annotated drug interaction sentences from the DDIExtraction 2013 corpus, which serves as an evaluation benchmark for the extraction component.

Drug entities are normalized to RxNorm concept identifiers using the RxNorm Current Prescribable Content subset (release of 7 December 2026), which is in the public domain. Adverse reactions are normalized against MedDRA preferred terms as distributed within FAERS and SIDER 4.1, which avoids the need for a separate MedDRA licence. All sources are used in accordance with their respective licence terms: RxNorm Current Prescribable Content and the openFDA data are in the public domain, while SIDER 4.1 (CC BY-NC-SA 4.0) and the DDIExtraction 2013 corpus (CC BY-NC 4.0) are licensed for non-commercial research use.

Connectivity to the openFDA label endpoint, the RxNav API and the DrugCentral database was verified by an automated setup check (src/check_setup.py). The locally stored source files are listed below.

| Source | File | Size |
|---|---|---|
| RxNorm Prescribable | RXNCONSO.RRF | 29.4 MB |
| RxNorm Prescribable | RXNREL.RRF | 190.5 MB |
| RxNorm Prescribable | RXNSAT.RRF | 271.8 MB |
| SIDER 4.1 | drug_names.tsv | 33.9 KB |
| SIDER 4.1 | meddra_all_se.tsv | 18.6 MB |
| SIDER 4.1 | meddra_freq.tsv | 22.4 MB |
| SIDER 4.1 | meddra_all_indications.tsv | 2.5 MB |
| DDIExtraction 2013 | Train | 6.4 MB |
| DDIExtraction 2013 | Test | 1.6 MB |

Record counts and dataset statistics will be reported in the Phase 1 entry, once the ingestion code has counted them.
