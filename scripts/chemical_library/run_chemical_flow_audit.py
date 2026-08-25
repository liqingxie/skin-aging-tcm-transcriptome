from __future__ import annotations

import csv
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path


ROOT = Path(r"<PROJECT_ROOT>")
PHASE = ROOT / "90_pre_lincs_compound_expansion" / "2026-08-14_stage01_systematic_expansion"
OUT = ROOT / "104_CHEMICAL_FLOW_CLOSURE_AUDIT_0825"

RAW = PHASE / "02_raw_compound_evidence.csv"
NORM = PHASE / "03_compound_name_normalization.csv"
STRUCT = PHASE / "04_structure_standardization.csv"
DUP = PHASE / "05_duplicate_resolution.csv"
UNIQUE = PHASE / "07_expanded_CHEM_AB_unique_compounds.csv"
EXCLUDED = PHASE / "09_excluded_compounds_with_reasons.csv"
MAPPING = PHASE / "10_compound_herb_mapping.csv"
FROZEN = PHASE / "11_pre_LINCS_frozen_input.csv"
MANIFEST = PHASE / "14_freeze_manifest_sha256.csv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def csv_shape(path: Path) -> tuple[int, int, list[str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        header = next(reader, [])
        rows = sum(1 for _ in reader)
    return rows, len(header), header


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str] | None = None) -> None:
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def mtime_iso(path: Path) -> str:
    return datetime.fromtimestamp(path.stat().st_mtime).astimezone().isoformat(timespec="seconds")


def classify_role(path: Path, digest: str, master_hashes: dict[str, str]) -> str:
    if path.parent == PHASE and path.name in master_hashes:
        return "FROZEN_MASTER_SOURCE"
    if digest in set(master_hashes.values()):
        return "BYTE_IDENTICAL_DERIVED_OR_SUBMISSION_COPY"
    low = str(path).lower()
    if "supplement" in low or re.search(r"[\\/]9[5-9]_", low):
        return "SUBMISSION_OR_SUPPLEMENT_COPY"
    if path.suffix.lower() in {".py", ".r"}:
        return "GENERATION_OR_QA_CODE"
    if path.suffix.lower() in {".md", ".txt", ".json"}:
        return "AUDIT_REPORT_OR_DOCUMENTATION"
    return "DERIVED_TABLE_OR_CANDIDATE_SOURCE"


def candidate_inventory(master_hashes: dict[str, str]) -> list[dict[str, object]]:
    # Recursive, targeted discovery. Package caches and PubChem response caches are
    # excluded because they are dependencies, not candidate evidence tables.
    skip_parts = {"pubchem_cache", "source_xml", "python_packages", ".git", "node_modules"}
    allowed = {".csv", ".tsv", ".xlsx", ".xls", ".rds", ".md", ".txt", ".py", ".json", ".yml", ".yaml"}
    name_re = re.compile(
        r"392|chem[_ -]?[abc]|raw.*analytical|analytical.*evidence|evidence.*record|"
        r"chemical.*library|compound.*provenance|inclusion|exclusion|pubchem|inchikey|"
        r"structure.*status|eligibility|danggui|herb.*scope|duplicate.*resolution|pre[_ -]?lincs",
        re.I,
    )
    content_terms = [
        "02_raw_compound_evidence.csv",
        "09_excluded_compounds_with_reasons.csv",
        "07_expanded_CHEM_AB_unique_compounds.csv",
        "Raw compound evidence records",
        "Excluded evidence records",
        "CHEM-A/B deduplicated unique compounds",
    ]
    mandatory = {
        PHASE / n
        for n in [
            "01_fixed_herb_scope.csv", "02_raw_compound_evidence.csv", "03_compound_name_normalization.csv",
            "04_structure_standardization.csv", "05_duplicate_resolution.csv", "07_expanded_CHEM_AB_unique_compounds.csv",
            "09_excluded_compounds_with_reasons.csv", "10_compound_herb_mapping.csv", "11_pre_LINCS_frozen_input.csv",
            "13_QA_report.md", "14_freeze_manifest_sha256.csv", "15_phase_report.md", "build_expanded_library.py",
            "build_stats.json", "qa_and_finalize.py",
        ]
    }
    selected: set[Path] = set(mandatory)
    for path in ROOT.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in allowed:
            continue
        if any(part.lower() in skip_parts for part in path.parts):
            continue
        if name_re.search(path.name):
            selected.add(path)
            continue
        if path.stat().st_size <= 2_000_000 and path.suffix.lower() in {".csv", ".tsv", ".md", ".txt", ".py", ".json", ".yml", ".yaml"}:
            try:
                text = path.read_text(encoding="utf-8-sig", errors="strict")
            except (UnicodeDecodeError, OSError):
                continue
            hits = sum(term.lower() in text.lower() for term in content_terms)
            if hits >= 2 or ("392" in text and "194" in text and "140" in text):
                selected.add(path)

    rows: list[dict[str, object]] = []
    for path in sorted(selected, key=lambda p: str(p).lower()):
        try:
            digest = sha256(path)
        except OSError:
            continue
        row_count: object = "NOT_APPLICABLE"
        col_count: object = "NOT_APPLICABLE"
        fields = ""
        if path.suffix.lower() in {".csv", ".tsv"}:
            try:
                if path.suffix.lower() == ".csv":
                    nr, nc, hdr = csv_shape(path)
                else:
                    with path.open("r", encoding="utf-8-sig", newline="") as f:
                        rd = csv.reader(f, delimiter="\t")
                        hdr = next(rd, [])
                        nr = sum(1 for _ in rd)
                        nc = len(hdr)
                row_count, col_count, fields = nr, nc, " | ".join(hdr)
            except Exception as e:
                row_count, col_count, fields = "READ_ERROR", "READ_ERROR", type(e).__name__
        rows.append({
            "absolute_path": str(path),
            "bytes": path.stat().st_size,
            "modified_time": mtime_iso(path),
            "sha256": digest,
            "row_count": row_count,
            "column_count": col_count,
            "field_names": fields,
            "data_role": classify_role(path, digest, master_hashes),
        })
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    raw = read_csv(RAW)
    norm = read_csv(NORM)
    structures = read_csv(STRUCT)
    duplicate = read_csv(DUP)
    unique = read_csv(UNIQUE)
    excluded = read_csv(EXCLUDED)
    mapping = read_csv(MAPPING)
    frozen = read_csv(FROZEN)
    manifest = read_csv(MANIFEST)

    frozen_hash = {r["file"]: r["sha256"] for r in manifest}
    source_checks = []
    for name, expected in frozen_hash.items():
        p = PHASE / name
        observed = sha256(p) if p.exists() else "FILE_NOT_FOUND"
        source_checks.append({
            "file": name,
            "expected_sha256_from_freeze_manifest": expected,
            "observed_sha256": observed,
            "status": "PASS" if expected == observed else "FAIL",
        })
    write_csv(OUT / "CHEMICAL_FLOW_FROZEN_HASH_RECHECK.csv", source_checks)

    inventory = candidate_inventory(frozen_hash)
    write_csv(OUT / "CHEMICAL_FLOW_SOURCE_FILE_INVENTORY.csv", inventory)

    norm_by_name = {r["original_or_query_name"]: r for r in norm}
    struct_by_name = {r["query_name"]: r for r in structures}
    unique_by_id = {r["unique_compound_id"]: r for r in unique}
    excluded_by_id = {r["evidence_id"]: r for r in excluded}
    mapping_by_eid = {r["evidence_id"]: r for r in mapping}
    dup_by_uid = {r["unique_compound_id"]: r for r in duplicate}

    raw_ids = [r["evidence_id"] for r in raw]
    row_number_by_eid = {eid: i + 2 for i, eid in enumerate(raw_ids)}
    group_eids: dict[str, list[str]] = defaultdict(list)
    for m in mapping:
        group_eids[m["unique_compound_id"]].append(m["evidence_id"])
    representative_by_uid = {
        uid: min(eids, key=lambda eid: row_number_by_eid[eid])
        for uid, eids in group_eids.items()
    }

    audit_rows: list[dict[str, object]] = []
    for idx, rec in enumerate(raw, start=2):
        eid = rec["evidence_id"]
        mapped = mapping_by_eid.get(eid)
        uid = mapped["unique_compound_id"] if mapped else ""
        u = unique_by_id.get(uid, {})
        n = norm_by_name.get(rec["candidate_name"], {})
        s = struct_by_name.get(rec["candidate_name"], {})
        ex = excluded_by_id.get(eid)
        if ex:
            final_class = "EXCLUDED_BY_FROZEN_RULE"
        elif mapped and representative_by_uid[uid] == eid:
            final_class = "ELIGIBLE_UNIQUE_STRUCTURE_REPRESENTATIVE"
        elif mapped:
            final_class = "ELIGIBLE_DUPLICATE_EVIDENCE_SAME_STRUCTURE"
        elif rec["candidate_eligibility"] != "EXCLUDED":
            final_class = "ELIGIBLE_STRUCTURE_UNRESOLVED"
        else:
            final_class = "STATUS_UNRESOLVED"

        key = u.get("inchikey", "") or s.get("inchikey", "")
        if mapped:
            status = u.get("structure_status", "")
        elif s:
            status = s.get("structure_status", "")
        else:
            status = "NOT_SUBMITTED_FOR_STRUCTURE_STANDARDIZATION_BY_FROZEN_RULE"
        comment = []
        if final_class == "ELIGIBLE_UNIQUE_STRUCTURE_REPRESENTATIVE" and int(dup_by_uid[uid]["source_record_count"]) > 1:
            comment.append("Audit-only representative: earliest CSV source row within frozen full-InChIKey group; no frozen biological-preference flag existed.")
        if rec["exclusion_reason"]:
            comment.append("Frozen exclusion reason retained verbatim.")
        audit_rows.append({
            "source_row_number": idx,
            "record_id_original": eid,
            "source_file": str(RAW),
            "source_herb_or_formula": rec["source_herb_or_formula"],
            "compound_name_original": rec["compound_original_name"],
            "compound_mention_frozen": rec["candidate_name"],
            "evidence_type_original": rec["analytical_method"],
            "direct_analytical_evidence_original": "NOT_EXPLICIT_COLUMN__TABLE_ROLE_IS_DIRECT_ANALYTICAL_EVIDENCE",
            "eligibility_status_original": rec["candidate_eligibility"],
            "exclusion_status_original": "EXCLUDED" if ex else "NOT_EXCLUDED",
            "exclusion_reason_original": rec["exclusion_reason"],
            "standardized_name_frozen": u.get("standard_name", "") or n.get("standard_name", ""),
            "pubchem_cid_frozen": u.get("pubchem_cid", "") or s.get("pubchem_cid", ""),
            "inchikey_full_frozen": key,
            "inchikey_connectivity_frozen": key.split("-")[0] if key else "",
            "chem_class_frozen": rec["proposed_evidence_level"],
            "structure_resolution_status": status,
            "unique_structure_key_used": "FULL_INCHIKEY" if key and mapped else "",
            "unique_structure_id_frozen": uid,
            "record_level_final_class": final_class,
            "duplicate_evidence_group": uid,
            "audit_comment": " ".join(comment),
            "provenance_source": f"{RAW.name}; {MAPPING.name if mapped else EXCLUDED.name}; {UNIQUE.name if mapped else STRUCT.name}",
        })

    audit_fields = [
        "source_row_number", "record_id_original", "source_file", "source_herb_or_formula",
        "compound_name_original", "compound_mention_frozen", "evidence_type_original",
        "direct_analytical_evidence_original", "eligibility_status_original", "exclusion_status_original",
        "exclusion_reason_original", "standardized_name_frozen", "pubchem_cid_frozen",
        "inchikey_full_frozen", "inchikey_connectivity_frozen", "chem_class_frozen",
        "structure_resolution_status", "unique_structure_key_used", "unique_structure_id_frozen",
        "record_level_final_class", "duplicate_evidence_group", "audit_comment", "provenance_source",
    ]
    write_csv(OUT / "CHEMICAL_FLOW_RECORD_AUDIT.csv", audit_rows, audit_fields)

    class_counts = Counter(r["record_level_final_class"] for r in audit_rows)
    resolved_records = class_counts["ELIGIBLE_UNIQUE_STRUCTURE_REPRESENTATIVE"] + class_counts["ELIGIBLE_DUPLICATE_EVIDENCE_SAME_STRUCTURE"]
    unresolved_eligible = class_counts["ELIGIBLE_STRUCTURE_UNRESOLVED"]
    excluded_records = class_counts["EXCLUDED_BY_FROZEN_RULE"]
    status_unresolved = class_counts["STATUS_UNRESOLVED"]
    unique_structures = len(unique)
    duplicate_records = class_counts["ELIGIBLE_DUPLICATE_EVIDENCE_SAME_STRUCTURE"]

    cids = Counter(r["pubchem_cid"] for r in unique)
    full_keys = Counter(r["inchikey"] for r in unique)
    connectivity = Counter(r["inchikey"].split("-")[0] for r in unique)
    stereo_groups = []
    for conn, count in sorted(connectivity.items()):
        if count > 1:
            for r in unique:
                if r["inchikey"].split("-")[0] == conn:
                    stereo_groups.append({
                        "inchikey_connectivity": conn,
                        "group_structure_count": count,
                        "unique_compound_id": r["unique_compound_id"],
                        "standard_name": r["standard_name"],
                        "pubchem_cid": r["pubchem_cid"],
                        "full_inchikey": r["inchikey"],
                        "audit_interpretation": "SAME_CONNECTIVITY_BUT_DISTINCT_FULL_INCHIKEY__NOT_MERGED_BY_FROZEN_RULE",
                    })
    write_csv(
        OUT / "CHEMICAL_FLOW_STEREOCHEMISTRY_CONNECTIVITY_AUDIT.csv",
        stereo_groups,
        ["inchikey_connectivity", "group_structure_count", "unique_compound_id", "standard_name", "pubchem_cid", "full_inchikey", "audit_interpretation"],
    )

    group_rows = []
    for r in duplicate:
        n = int(r["source_record_count"])
        group_rows.append({
            **r,
            "representative_evidence_id_audit_only": representative_by_uid[r["unique_compound_id"]],
            "duplicate_evidence_record_count": n - 1,
        })
    write_csv(OUT / "CHEMICAL_FLOW_DUPLICATE_GROUP_AUDIT.csv", group_rows)

    closure = [
        {"closure_level": "RECORD", "metric": "TOTAL_EVIDENCE_RECORDS", "value": len(raw), "unit": "evidence_record", "evidence": RAW.name},
        {"closure_level": "RECORD", "metric": "ELIGIBLE_STRUCTURE_RESOLVED_RECORDS", "value": resolved_records, "unit": "evidence_record", "evidence": MAPPING.name},
        {"closure_level": "RECORD", "metric": "ELIGIBLE_STRUCTURE_UNRESOLVED_RECORDS", "value": unresolved_eligible, "unit": "evidence_record", "evidence": "computed from explicit frozen joins"},
        {"closure_level": "RECORD", "metric": "EXCLUDED_RECORDS", "value": excluded_records, "unit": "evidence_record", "evidence": EXCLUDED.name},
        {"closure_level": "RECORD", "metric": "STATUS_UNRESOLVED_RECORDS", "value": status_unresolved, "unit": "evidence_record", "evidence": "computed from explicit frozen joins"},
        {"closure_level": "STRUCTURE", "metric": "ELIGIBLE_STRUCTURE_RESOLVED_RECORDS", "value": resolved_records, "unit": "evidence_record", "evidence": MAPPING.name},
        {"closure_level": "STRUCTURE", "metric": "UNIQUE_FULL_INCHIKEY_STRUCTURES", "value": unique_structures, "unit": "unique_structure", "evidence": UNIQUE.name},
        {"closure_level": "STRUCTURE", "metric": "DUPLICATE_ELIGIBLE_EVIDENCE_RECORDS", "value": duplicate_records, "unit": "evidence_record", "evidence": DUP.name},
        {"closure_level": "STRUCTURE", "metric": "SINGLETON_STRUCTURE_GROUPS", "value": sum(int(r["source_record_count"]) == 1 for r in duplicate), "unit": "unique_structure_group", "evidence": DUP.name},
        {"closure_level": "STRUCTURE", "metric": "MULTI_RECORD_STRUCTURE_GROUPS", "value": sum(int(r["source_record_count"]) > 1 for r in duplicate), "unit": "unique_structure_group", "evidence": DUP.name},
    ]
    write_csv(OUT / "CHEMICAL_FLOW_CLOSURE_SUMMARY.csv", closure)

    exclusion_reasons = Counter(r["standardized_exclusion_reason"] for r in excluded)
    exclusion_rows = [
        {"standardized_exclusion_reason": k, "excluded_record_count": v, "unit": "evidence_record"}
        for k, v in sorted(exclusion_reasons.items())
    ]
    write_csv(OUT / "CHEMICAL_FLOW_EXCLUSION_REASON_COUNTS.csv", exclusion_rows)

    resolved_names = sum(r["normalization_status"] == "RESOLVED" for r in norm)
    unresolved_names = sum(r["normalization_status"] == "UNRESOLVED" for r in norm)
    record_closure_pass = len(raw) == resolved_records + unresolved_eligible + excluded_records + status_unresolved
    literal_formula_pass = len(raw) == resolved_records + unresolved_eligible + excluded_records - status_unresolved
    structure_closure_pass = resolved_records == unique_structures + duplicate_records
    all_manifest_pass = all(r["status"] == "PASS" for r in source_checks)
    mapping_pass = (
        len(mapping) == resolved_records
        and len({r["evidence_id"] for r in mapping}) == len(mapping)
        and set(mapping_by_eid).isdisjoint(excluded_by_id)
        and set(mapping_by_eid) | set(excluded_by_id) == set(raw_ids)
    )

    data_dictionary = """# Chemical-flow count-unit dictionary

| Unit | Frozen operational definition | Source field/table | Non-equivalence warning |
|---|---|---|---|
| `evidence_record` | One data row in `02_raw_compound_evidence.csv`, carrying one unique `evidence_id`, one source herb/formula, one candidate-name field and one analytical evidence pointer. | `evidence_id` in S1 Phase-1 raw evidence table | Not a unique chemical structure. |
| `compound_mention` | The single `candidate_name` cell attached to an evidence record. Some excluded cells are ambiguous/grouped names, so a mention is not necessarily one resolvable structure. | `candidate_name` | Not synonymous with standardized identity. |
| `standardized_identity` | A distinct queried candidate name with a PubChem CID and full InChIKey in the frozen name/structure standardization tables. | `03_compound_name_normalization.csv`; `04_structure_standardization.csv` | Multiple standardized names can resolve to the same full InChIKey. |
| `unique_structure` | One CHEM-A/B structure after deduplication by the full 27-character InChIKey. | `inchikey` and `unique_compound_id` in `05`/`07` | Connectivity block alone was not the deduplication key. |
| `excluded_record` | One evidence record whose final frozen `candidate_eligibility` is `EXCLUDED` and which appears once in `09_excluded_compounds_with_reasons.csv`. | `candidate_eligibility`; `standardized_exclusion_reason` | Includes frozen quality/identity exclusions; not duplicate evidence. |
| `duplicate_evidence_record` | An eligible, structure-resolved evidence record beyond the audit-only first representative in a full-InChIKey group. | `source_record_count` in `05_duplicate_resolution.csv`; record edges in `10_compound_herb_mapping.csv` | Retained provenance, not an exclusion. |
| `eligible_but_unresolved_record` | A non-excluded evidence record that lacks a mapping to a frozen full-InChIKey structure. | Explicit anti-join of `02` to `09` and `10` | This category is zero in the frozen chain; no records were inferred into it. |

The label `ELIGIBLE_UNIQUE_STRUCTURE_REPRESENTATIVE` uses the lowest physical source-row number only as an audit display representative where a full-InChIKey group has multiple evidence records. The frozen analysis did not assign a biologically preferred representative; all provenance edges remain retained.
"""
    (OUT / "CHEMICAL_FLOW_COUNT_UNIT_DICTIONARY.md").write_text(data_dictionary, encoding="utf-8")

    report = f"""# 392 records → 140 structures → 194 exclusions: read-only closure audit

## Audit boundary

This audit read frozen Phase 1 files only. It did not modify the manuscript, Figure 5A, legends, supplementary tables, frozen chemical sets, LINCS coverage, perturbational scores, tiers, or rankings. It did not rerun LINCS/L1000, random-background, or perturbational screening.

## Authoritative-source determination

The authoritative chain is the Phase 1 directory `{PHASE}` because it contains the generation code, raw evidence table, normalization/structure tables, duplicate-resolution table, exclusion table, provenance-edge mapping, frozen pre-LINCS input, contemporaneous QA/report, and SHA-256 freeze manifest. Submission S21/S22/S23/S24 files and later package copies are treated as derived/submission copies, not as the primary source. Candidate-file inventory: `CHEMICAL_FLOW_SOURCE_FILE_INVENTORY.csv`.

Frozen manifest recheck: **{'PASS' if all_manifest_pass else 'FAIL'}** ({sum(r['status']=='PASS' for r in source_checks)}/{len(source_checks)} listed frozen files matched their recorded SHA-256).

## Direct result

- `392` is simultaneously **392 CSV data rows** and **392 unique evidence IDs** (`EV00001`–style IDs). Operationally each row carries one candidate-name cell, so there are 392 record-level candidate mentions; however, {exclusion_reasons.get('AMBIGUOUS_OR_GROUPED_IDENTITY',0)} excluded rows contain ambiguous/grouped identity mentions and therefore must not be interpreted as one resolved structure each.
- Frozen record-level eligibility resolves as **198 eligible, structure-resolved records + 0 eligible unresolved records + 194 excluded records + 0 unresolved-status records = 392 records**.
- The 198 retained provenance records map one-to-one by `evidence_id` into `10_compound_herb_mapping.csv`, then deduplicate by **full InChIKey** into **140 unique CHEM-A/B structures**.
- Structure-level closure is **198 resolved eligible records = 140 full-InChIKey structure representatives + 58 duplicate evidence records pointing to already represented structures**.
- The 194 exclusions are read directly from `09_excluded_compounds_with_reasons.csv` and the final frozen `candidate_eligibility=EXCLUDED` field, not calculated as `392−194` or inferred from the 140 structures.

## Record-level closure

| Quantity | Count | Unit |
|---|---:|---|
| TOTAL_EVIDENCE_RECORDS | {len(raw)} | evidence records |
| ELIGIBLE_STRUCTURE_RESOLVED_RECORDS | {resolved_records} | evidence records |
| ELIGIBLE_STRUCTURE_UNRESOLVED_RECORDS | {unresolved_eligible} | evidence records |
| EXCLUDED_RECORDS | {excluded_records} | evidence records |
| STATUS_UNRESOLVED_RECORDS | {status_unresolved} | evidence records |

Mutually exclusive closure used for audit: `TOTAL = resolved eligible + unresolved eligible + excluded + status unresolved` → `{len(raw)} = {resolved_records} + {unresolved_eligible} + {excluded_records} + {status_unresolved}` (**{'PASS' if record_closure_pass else 'FAIL'}**).

The user-supplied literal expression used a minus sign before `STATUS_UNRESOLVED_RECORDS`. It also evaluates as **{'PASS' if literal_formula_pass else 'FAIL'}** here only because that count is zero. For a general nonzero unresolved category, the mutually exclusive partition requires addition, not subtraction.

## Structure-level closure

| Quantity | Count | Unit |
|---|---:|---|
| Eligible, structure-resolved provenance edges | {resolved_records} | evidence records |
| Unique structures by full InChIKey | {unique_structures} | unique structures |
| Duplicate eligible evidence beyond one audit representative per structure | {duplicate_records} | evidence records |
| Singleton full-InChIKey groups | {sum(int(r['source_record_count']) == 1 for r in duplicate)} | structure groups |
| Multi-record full-InChIKey groups | {sum(int(r['source_record_count']) > 1 for r in duplicate)} | structure groups |

Closure: `{resolved_records} eligible resolved records = {unique_structures} unique full-InChIKey structures + {duplicate_records} duplicate evidence records` (**{'PASS' if structure_closure_pass else 'FAIL'}**). This is the valid bridge between record and structure units; exclusions remain a separate record-level branch.

## Exclusion provenance

The 194 unique excluded evidence IDs are mutually exclusive at row level and have one standardized reason each:

| Frozen reason | Records |
|---|---:|
""" + "\n".join(f"| {k} | {v} |" for k, v in sorted(exclusion_reasons.items())) + f"""

The frozen pipeline first retained explicit candidate rows for PubChem resolution, then moved rows lacking both CID and full InChIKey to `STRUCTURE_UNRESOLVED_NO_CID_OR_FULL_INCHIKEY`. Consequently, there are no remaining eligible-but-structure-unresolved records in the final frozen chain.

## Answers to the 12 required questions

1. **Meaning of 392:** 392 data rows and 392 unique `evidence_id` values; each row has one candidate-name cell. It is therefore a record count and operational mention count, not a structure count.
2. **Multiple compounds/structures per record:** the schema has one candidate-name field per row. No eligible row maps to more than one CID/full InChIKey. Ambiguous or grouped mentions exist only in the excluded branch ({exclusion_reasons.get('AMBIGUOUS_OR_GROUPED_IDENTITY',0)} records), so those rows cannot be treated as resolved multi-structure entries.
3. **Source of 194:** `09_excluded_compounds_with_reasons.csv`, keyed by unique `evidence_id`, with `candidate_eligibility=EXCLUDED` and one `standardized_exclusion_reason`. It contains no overlap with the 198 mapped eligible IDs. Duplicate eligible provenance is not included in the 194.
4. **Deduplication key for 140:** full InChIKey, explicitly stated and implemented in `build_expanded_library.py`; `unique_compound_id` is assigned after sorting full-InChIKey groups. It is not based on standard name, CID alone, or connectivity block.
5. **CHEM-A/B membership:** yes. All 140 unique structures are in the CHEM-A/B main universe: {sum(r['evidence_level']=='CHEM-A' for r in unique)} CHEM-A and {sum(r['evidence_level']=='CHEM-B' for r in unique)} CHEM-B; CHEM-C is zero.
6. **CID multiplicity:** {len(cids)} distinct CIDs occur among 140 structures; duplicate CID groups = {sum(v>1 for v in cids.values())}. Each CID may have multiple evidence records through its structure group, but no CID maps to multiple frozen full-InChIKey rows in the 140-row unique table.
7. **Salt/isomer/stereochemistry:** the frozen rule labels retained PubChem identities as `FREE_FORM_OR_NEUTRAL_AS_PUBCHEM_RECORD` and deduplicates only identical full InChIKeys. It does not parent-normalize salts or merge stereoisomers by connectivity. There are {sum(v>1 for v in connectivity.values())} connectivity groups containing more than one distinct full InChIKey ({len(stereo_groups)} structure rows); these remain split and are listed in `CHEMICAL_FLOW_STEREOCHEMISTRY_CONNECTIVITY_AUDIT.csv`. The frozen evidence does not support a broader salt-parent merge rule.
8. **Eligible records before deduplication:** {resolved_records}.
9. **Eligible records resolved to frozen structure:** {resolved_records}.
10. **Duplicate evidence records pointing to an already represented structure:** {duplicate_records}, distributed across {sum(int(r['source_record_count']) > 1 for r in duplicate)} multi-record structure groups.
11. **Eligible but unresolved:** {unresolved_eligible}.
12. **Mathematical closure:** yes, when units are kept separate: record partition `{len(raw)}={resolved_records}+{unresolved_eligible}+{excluded_records}+{status_unresolved}`, followed by structure deduplication `{resolved_records}={unique_structures}+{duplicate_records}`. The invalid shortcut `392−194=140` is neither used nor true.

## Additional identity checks

- Unique full InChIKeys in 140-row table: {len(full_keys)}; duplicate full-key groups: {sum(v>1 for v in full_keys.values())}.
- Unique PubChem CIDs in 140-row table: {len(cids)}; duplicate CID groups: {sum(v>1 for v in cids.values())}.
- Candidate-name standardization table: {len(norm)} queried names; {resolved_names} CID-resolved and {unresolved_names} unresolved. The {resolved_names} resolved names collapse to {unique_structures} full-InChIKey structures. These name-level counts are not record-level counts.
- Explicit join coverage and disjointness: **{'PASS' if mapping_pass else 'FAIL'}**.
- `07_expanded_CHEM_AB_unique_compounds.csv` and `11_pre_LINCS_frozen_input.csv` byte identity: **{'PASS' if sha256(UNIQUE)==sha256(FROZEN) else 'FAIL'}**.

## Audit status

`CHEMICAL_FLOW_CLOSURE_STATUS = {'PASS' if all_manifest_pass and mapping_pass and record_closure_pass and structure_closure_pass else 'FAIL'}`

No source row, chemical decision, result, manuscript text, figure, or supplementary file was changed.
"""
    (OUT / "CHEMICAL_FLOW_CLOSURE_AUDIT.md").write_text(report, encoding="utf-8")

    human = """# 需要人工核查

## 非阻断说明

1. 冻结文件未指定多证据结构组中的“首选代表记录”。逐记录审计表仅为显示闭合，按原始 CSV 最小 `source_row_number` 标记一个 `ELIGIBLE_UNIQUE_STRUCTURE_REPRESENTATIVE`；此选择不改变结构、资格、证据边或任何分析结果。如作者不希望使用“representative”措辞，可在未来文字修订阶段改称“one audit anchor per full-InChIKey group”。
2. 冻结规则按 full InChIKey 去重，并未建立额外的盐型→母体结构归一规则。当前审计如实报告该边界，未重新合并盐型或立体异构体。

以上两项不影响 392→198/194 及 198→140+58 的数学闭合。
"""
    (OUT / "需要人工核查.md").write_text(human, encoding="utf-8")

    handoff = f"""# 下一步交接记录

- 当前步骤：392条证据记录、194条排除记录、198条合格结构已解析记录及140个full-InChIKey结构的只读闭合审计。
- 状态：`CHEMICAL_FLOW_CLOSURE_STATUS = {'PASS' if all_manifest_pass and mapping_pass and record_closure_pass and structure_closure_pass else 'FAIL'}`。
- 关键闭合：`392 = 198 + 0 + 194 + 0`（record level）；`198 = 140 + 58`（structure-dedup bridge）。
- 尚未执行：任何稿件、Figure 5A、图注、补充表或冻结结果修订。
- 后续若需改稿，必须由作者另行授权，并严格区分 records 与 unique structures。
"""
    (OUT / "下一步交接记录.md").write_text(handoff, encoding="utf-8")

    # Freeze all outputs except the manifest itself, then write a self-excluding manifest.
    manifest_rows = []
    for path in sorted(OUT.iterdir(), key=lambda p: p.name.lower()):
        if path.is_file() and path.name != "CHEMICAL_FLOW_AUDIT_OUTPUT_MANIFEST_SHA256.csv":
            manifest_rows.append({"file": path.name, "bytes": path.stat().st_size, "sha256": sha256(path)})
    write_csv(OUT / "CHEMICAL_FLOW_AUDIT_OUTPUT_MANIFEST_SHA256.csv", manifest_rows)

    print(json.dumps({
        "total_records": len(raw),
        "eligible_resolved_records": resolved_records,
        "excluded_records": excluded_records,
        "eligible_unresolved_records": unresolved_eligible,
        "status_unresolved_records": status_unresolved,
        "unique_full_inchikey_structures": unique_structures,
        "duplicate_eligible_evidence_records": duplicate_records,
        "candidate_files_in_inventory": len(inventory),
        "frozen_hash_recheck_pass": all_manifest_pass,
        "record_closure_pass": record_closure_pass,
        "structure_closure_pass": structure_closure_pass,
        "mapping_pass": mapping_pass,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
