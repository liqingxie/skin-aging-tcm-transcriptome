# 392 records → 140 structures → 194 exclusions: read-only closure audit

## Audit boundary

This audit read frozen Phase 1 files only. It did not modify the manuscript, Figure 5A, legends, supplementary tables, frozen chemical sets, LINCS coverage, perturbational scores, tiers, or rankings. It did not rerun LINCS/L1000, random-background, or perturbational screening.

## Authoritative-source determination

The authoritative chain is the Phase 1 directory `<PROJECT_ROOT>\90_pre_lincs_compound_expansion\2026-08-14_stage01_systematic_expansion` because it contains the generation code, raw evidence table, normalization/structure tables, duplicate-resolution table, exclusion table, provenance-edge mapping, frozen pre-LINCS input, contemporaneous QA/report, and SHA-256 freeze manifest. Submission S21/S22/S23/S24 files and later package copies are treated as derived/submission copies, not as the primary source. Candidate-file inventory: `CHEMICAL_FLOW_SOURCE_FILE_INVENTORY.csv`.

Frozen manifest recheck: **PASS** (15/15 listed frozen files matched their recorded SHA-256).

## Direct result

- `392` is simultaneously **392 CSV data rows** and **392 unique evidence IDs** (`EV00001`–style IDs). Operationally each row carries one candidate-name cell, so there are 392 record-level candidate mentions; however, 38 excluded rows contain ambiguous/grouped identity mentions and therefore must not be interpreted as one resolved structure each.
- Frozen record-level eligibility resolves as **198 eligible, structure-resolved records + 0 eligible unresolved records + 194 excluded records + 0 unresolved-status records = 392 records**.
- The 198 retained provenance records map one-to-one by `evidence_id` into `10_compound_herb_mapping.csv`, then deduplicate by **full InChIKey** into **140 unique CHEM-A/B structures**.
- Structure-level closure is **198 resolved eligible records = 140 full-InChIKey structure representatives + 58 duplicate evidence records pointing to already represented structures**.
- The 194 exclusions are read directly from `09_excluded_compounds_with_reasons.csv` and the final frozen `candidate_eligibility=EXCLUDED` field, not calculated as `392−194` or inferred from the 140 structures.

## Record-level closure

| Quantity | Count | Unit |
|---|---:|---|
| TOTAL_EVIDENCE_RECORDS | 392 | evidence records |
| ELIGIBLE_STRUCTURE_RESOLVED_RECORDS | 198 | evidence records |
| ELIGIBLE_STRUCTURE_UNRESOLVED_RECORDS | 0 | evidence records |
| EXCLUDED_RECORDS | 194 | evidence records |
| STATUS_UNRESOLVED_RECORDS | 0 | evidence records |

Mutually exclusive closure used for audit: `TOTAL = resolved eligible + unresolved eligible + excluded + status unresolved` → `392 = 198 + 0 + 194 + 0` (**PASS**).

The user-supplied literal expression used a minus sign before `STATUS_UNRESOLVED_RECORDS`. It also evaluates as **PASS** here only because that count is zero. For a general nonzero unresolved category, the mutually exclusive partition requires addition, not subtraction.

## Structure-level closure

| Quantity | Count | Unit |
|---|---:|---|
| Eligible, structure-resolved provenance edges | 198 | evidence records |
| Unique structures by full InChIKey | 140 | unique structures |
| Duplicate eligible evidence beyond one audit representative per structure | 58 | evidence records |
| Singleton full-InChIKey groups | 104 | structure groups |
| Multi-record full-InChIKey groups | 36 | structure groups |

Closure: `198 eligible resolved records = 140 unique full-InChIKey structures + 58 duplicate evidence records` (**PASS**). This is the valid bridge between record and structure units; exclusions remain a separate record-level branch.

## Exclusion provenance

The 194 unique excluded evidence IDs are mutually exclusive at row level and have one standardized reason each:

| Frozen reason | Records |
|---|---:|
| AMBIGUOUS_OR_GROUPED_IDENTITY | 38 |
| NO_EXPLICIT_COMPOUND_NAME | 31 |
| STRUCTURE_UNRESOLVED_NO_CID_OR_FULL_INCHIKEY | 125 |

The frozen pipeline first retained explicit candidate rows for PubChem resolution, then moved rows lacking both CID and full InChIKey to `STRUCTURE_UNRESOLVED_NO_CID_OR_FULL_INCHIKEY`. Consequently, there are no remaining eligible-but-structure-unresolved records in the final frozen chain.

## Answers to the 12 required questions

1. **Meaning of 392:** 392 data rows and 392 unique `evidence_id` values; each row has one candidate-name cell. It is therefore a record count and operational mention count, not a structure count.
2. **Multiple compounds/structures per record:** the schema has one candidate-name field per row. No eligible row maps to more than one CID/full InChIKey. Ambiguous or grouped mentions exist only in the excluded branch (38 records), so those rows cannot be treated as resolved multi-structure entries.
3. **Source of 194:** `09_excluded_compounds_with_reasons.csv`, keyed by unique `evidence_id`, with `candidate_eligibility=EXCLUDED` and one `standardized_exclusion_reason`. It contains no overlap with the 198 mapped eligible IDs. Duplicate eligible provenance is not included in the 194.
4. **Deduplication key for 140:** full InChIKey, explicitly stated and implemented in `build_expanded_library.py`; `unique_compound_id` is assigned after sorting full-InChIKey groups. It is not based on standard name, CID alone, or connectivity block.
5. **CHEM-A/B membership:** yes. All 140 unique structures are in the CHEM-A/B main universe: 49 CHEM-A and 91 CHEM-B; CHEM-C is zero.
6. **CID multiplicity:** 140 distinct CIDs occur among 140 structures; duplicate CID groups = 0. Each CID may have multiple evidence records through its structure group, but no CID maps to multiple frozen full-InChIKey rows in the 140-row unique table.
7. **Salt/isomer/stereochemistry:** the frozen rule labels retained PubChem identities as `FREE_FORM_OR_NEUTRAL_AS_PUBCHEM_RECORD` and deduplicates only identical full InChIKeys. It does not parent-normalize salts or merge stereoisomers by connectivity. There are 2 connectivity groups containing more than one distinct full InChIKey (4 structure rows); these remain split and are listed in `CHEMICAL_FLOW_STEREOCHEMISTRY_CONNECTIVITY_AUDIT.csv`. The frozen evidence does not support a broader salt-parent merge rule.
8. **Eligible records before deduplication:** 198.
9. **Eligible records resolved to frozen structure:** 198.
10. **Duplicate evidence records pointing to an already represented structure:** 58, distributed across 36 multi-record structure groups.
11. **Eligible but unresolved:** 0.
12. **Mathematical closure:** yes, when units are kept separate: record partition `392=198+0+194+0`, followed by structure deduplication `198=140+58`. The invalid shortcut `392−194=140` is neither used nor true.

## Additional identity checks

- Unique full InChIKeys in 140-row table: 140; duplicate full-key groups: 0.
- Unique PubChem CIDs in 140-row table: 140; duplicate CID groups: 0.
- Candidate-name standardization table: 269 queried names; 152 CID-resolved and 117 unresolved. The 152 resolved names collapse to 140 full-InChIKey structures. These name-level counts are not record-level counts.
- Explicit join coverage and disjointness: **PASS**.
- `07_expanded_CHEM_AB_unique_compounds.csv` and `11_pre_LINCS_frozen_input.csv` byte identity: **PASS**.

## Audit status

`CHEMICAL_FLOW_CLOSURE_STATUS = PASS`

No source row, chemical decision, result, manuscript text, figure, or supplementary file was changed.
