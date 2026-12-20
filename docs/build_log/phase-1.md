# Phase 1: Data Ingestion and Cleaning

*Draft in progress. The full entry is written at the end of Phase 1; the notes below are collected step by step.*

## Working notes

### Step 1: RxNorm name to ingredient lookup

- **PIN-to-ingredient relation.** In the RxNorm Current Prescribable Content (RRF), a precise ingredient (PIN, typically a salt such as *atorvastatin calcium*) is linked to its base ingredient (IN, *atorvastatin*) by the relation `form_of`, not `precise_ingredient_of`. The latter links PINs to clinical drug components and brand names. Our first implementation assumed `precise_ingredient_of`; a run-time direction check, which verifies the term types at both ends of every relation used, rejected it before any output was written (0 of 4,710 rows matched the expected PIN-to-IN pattern). Using `form_of`, all 1,666 PIN-to-IN pairs matched with no reversed pairs. RRF rows read as "RXCUI2 *RELA* RXCUI1"; e.g. `83366 form_of 83367`.
- **Combinations listing a salt.** 41 multi-ingredient (MIN) `has_part` links point at a PIN rather than an IN; these are resolved through the PIN to its IN, after which all 962 MIN concepts resolve.
- **Unresolved concepts.** 301 PINs have no `form_of` link to an IN in the Prescribable subset; all inspected cases are excipients or contrast agents (e.g. sodium anisate, diatrizoate meglumine).
- **Coverage limit.** Discontinued brands (e.g. Coumadin, Vicodin) are absent from the Prescribable subset; such names must be resolved through other routes.
- **Counts (from `logs/rxnorm_lookup.log`).** 248,232 RXNCONSO rows; 5,904 IN, 1,967 PIN, 962 MIN and 4,152 BN concepts; 12,684 of 12,985 concepts resolved to at least one ingredient; 19,882 lookup rows over 15,854 distinct normalised names, of which 14,050 map to a single ingredient and 1,804 to more than one (964 MIN, 826 combination brands, 14 homonyms among allergen extracts and excipients).
