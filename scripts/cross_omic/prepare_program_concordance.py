"""Phase 05A only: hash inputs, audit frozen members, and write preregistration."""
import hashlib
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

ROOT = Path(r"<PROJECT_ROOT>")
OUT = ROOT / "103_PXD029785_external_proteomics_audit" / "05_secondary_cross_omic_program_concordance"
OUT.mkdir(exist_ok=True)

inputs = {
    "comparison_table": ROOT / "103_PXD029785_external_proteomics_audit" / "04_confirmatory_cross_omic_comparison" / "CROSS_OMIC_UNIQUE_GENE_PROTEIN_COMPARISON.csv",
    "confirmation_summary": ROOT / "103_PXD029785_external_proteomics_audit" / "04_confirmatory_cross_omic_comparison" / "CROSS_OMIC_CONFIRMATORY_SUMMARY.csv",
    "confirmation_report": ROOT / "103_PXD029785_external_proteomics_audit" / "04_confirmatory_cross_omic_comparison" / "CONFIRMATORY_CROSS_OMIC_COMPARISON_REPORT.md",
    "protein_linkage_table": ROOT / "103_PXD029785_external_proteomics_audit" / "03_cohort_identity_and_protein_id_linkage" / "PXD029785_PROTEIN_IDENTIFIER_LINKAGE.csv",
    "direction_rules": ROOT / "103_PXD029785_external_proteomics_audit" / "03_cohort_identity_and_protein_id_linkage" / "TRANSCRIPT_PROTEIN_DIRECTION_CONCORDANCE_RULES.md",
    "frozen_rna_effect_table": ROOT / "14_phase2_results" / "GSE226189_age_linear_all_genes.csv",
    "published_protein_s1": ROOT / "103_PXD029785_external_proteomics_audit" / "02_wiley_supplement" / "acel13609-sup-0001-files1.xlsx",
    "preset_gene_set_members": ROOT / "11_phase2_input" / "PREDEFINED_GENE_SETS_LONG.csv",
    "frozen_stability_table": ROOT / "22_phase2_5_results" / "GSE226189_FINAL_SIGNATURE_STABILITY.csv",
}

if any(not path.is_file() for path in inputs.values()):
    missing = [str(path) for path in inputs.values() if not path.is_file()]
    raise RuntimeError("SECONDARY_CROSS_OMIC_INPUT_UNRESOLVED: " + " | ".join(missing))

def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest().upper()

manifest = pd.DataFrame(
    [
        {
            "input_name": name,
            "file_path": str(path),
            "file_size_bytes": path.stat().st_size,
            "modified_time_local": datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec="seconds"),
            "sha256": sha256(path),
        }
        for name, path in inputs.items()
    ]
)
manifest.to_csv(OUT / "INPUT_MANIFEST_SHA256.csv", index=False)

comparison = pd.read_csv(inputs["comparison_table"])
sets = pd.read_csv(inputs["preset_gene_set_members"])
stable = pd.read_csv(inputs["frozen_stability_table"], usecols=["gene_symbol", "stability_class"])

comparison["gene_symbol"] = comparison["gene_symbol"].astype(str).str.upper()
sets["gene_symbol"] = sets["gene_symbol"].astype(str).str.upper()
stable["gene_symbol"] = stable["gene_symbol"].astype(str).str.upper()

set_defs = {
    "translation": ["GOBP_CYTOPLASMIC_TRANSLATION"],
    "macroautophagy": ["GOBP_MACROAUTOPHAGY"],
    "mTORC1": ["HALLMARK_MTORC1_SIGNALING"],
    "PI3K_AKT_mTOR": ["HALLMARK_PI3K_AKT_MTOR_SIGNALING"],
}
members = {
    name: sets.loc[sets["gs_name"].isin(ids), "gene_symbol"].tolist()
    for name, ids in set_defs.items()
}
members["robust_transcriptomic_candidates"] = stable.loc[
    stable["stability_class"].isin(["STABLE_A", "STABLE_B"]), "gene_symbol"
].tolist()

eligible = set(comparison["gene_symbol"])
audit = []
for name, genes in members.items():
    original_unique = set(genes)
    audit.append(
        {
            "record_type": "SET_SUMMARY",
            "set_name": name,
            "source_definition": ";".join(set_defs.get(name, ["STABLE_A_OR_STABLE_B"])),
            "source_member_rows": len(genes),
            "source_unique_members": len(original_unique),
            "duplicate_member_rows": len(genes) - len(original_unique),
            "mapped_to_8938_pairs": len(original_unique & eligible),
            "unmapped_members": len(original_unique - eligible),
            "overlap_set": "",
            "overlap_members": "",
            "frozen_before_phase05_statistics": "YES",
            "notes": "robust set is selection-conditioned descriptive only" if name == "robust_transcriptomic_candidates" else "prespecified program set",
        }
    )

names = list(members)
for i, left in enumerate(names):
    for right in names[i + 1:]:
        audit.append(
            {
                "record_type": "PAIRWISE_OVERLAP",
                "set_name": left,
                "source_definition": "",
                "source_member_rows": "",
                "source_unique_members": "",
                "duplicate_member_rows": "",
                "mapped_to_8938_pairs": "",
                "unmapped_members": "",
                "overlap_set": right,
                "overlap_members": len(set(members[left]) & set(members[right])),
                "frozen_before_phase05_statistics": "YES",
                "notes": "overlap calculated on source symbols before Phase 05 statistics",
            }
        )
pd.DataFrame(audit).to_csv(OUT / "PRESET_GENESET_MEMBERSHIP_AUDIT.csv", index=False)

anchor_8938 = len(comparison) == 8938
anchor_same_sign = int(comparison["direction_relation"].eq("CONCORDANT").sum()) == 4719
expected_mapped = {"translation": 152, "macroautophagy": 312, "mTORC1": 167, "PI3K_AKT_mTOR": 79, "robust_transcriptomic_candidates": 30}
mapped_counts = {name: len(set(genes) & eligible) for name, genes in members.items()}
anchor_sets = mapped_counts == expected_mapped
valid_effects = comparison["beta_per_10_years"].notna().all() and comparison["AgeBeta"].notna().all()
finite_effects = comparison["beta_per_10_years"].map(float).map(lambda x: x == x and abs(x) != float("inf")).all() and comparison["AgeBeta"].map(float).map(lambda x: x == x and abs(x) != float("inf")).all()
unique_rows = not comparison["gene_symbol"].duplicated().any()
protein_p_valid = comparison["protein_pvalue"].notna().all() and comparison["protein_pvalue"].between(0, 1, inclusive="both").all()
protein_p_zero_count = int(comparison["protein_pvalue"].eq(0).sum())

timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
preflight_status = "PHASE05A_PREFLIGHT_PASSED_WITH_DIRECTIONAL_SCORE_NOT_ESTIMABLE"
if not all([anchor_8938, anchor_same_sign, anchor_sets, valid_effects, finite_effects, unique_rows, protein_p_valid]):
    preflight_status = "PHASE05A_PREFLIGHT_FAILED_STOPPED"

preflight = f"""# Secondary cross-omic program concordance: Phase 05A preflight

Timestamp (UTC): {timestamp}

## Frozen-anchor checks

| Check | Expected | Observed | Pass |
|---|---:|---:|---|
| Strict eligible pairs | 8,938 | {len(comparison)} | {anchor_8938} |
| Direction-concordant pairs | 4,719 | {int(comparison['direction_relation'].eq('CONCORDANT').sum())} | {anchor_same_sign} |
| Translation mapped members | 152 | {mapped_counts['translation']} | {mapped_counts['translation'] == 152} |
| Macroautophagy mapped members | 312 | {mapped_counts['macroautophagy']} | {mapped_counts['macroautophagy'] == 312} |
| mTORC1 mapped members | 167 | {mapped_counts['mTORC1']} | {mapped_counts['mTORC1'] == 167} |
| PI3K--AKT--mTOR mapped members | 79 | {mapped_counts['PI3K_AKT_mTOR']} | {mapped_counts['PI3K_AKT_mTOR'] == 79} |
| Robust mapped members | 30 | {mapped_counts['robust_transcriptomic_candidates']} | {mapped_counts['robust_transcriptomic_candidates'] == 30} |

All analysis rows are inherited from the strict unique mapping table, which excludes composite and matrix/result-inconsistent protein identifiers. There are no duplicate gene symbols, and both frozen age-effect columns are finite/nonmissing.

## Protein P-value gate

`protein_pvalue` is numerically valid for all rows; p=0 count is {protein_p_zero_count}. However, the currently auditable publication/workbook materials do not explicitly establish whether this field is a two-sided P value. Thus the requested directional protein program score is predeclared `DIRECTIONAL_PROTEIN_PROGRAM_SCORE_NOT_ESTIMABLE`; no Z-score transformation will be run. This does not block the Fisher, fixed-size permutation, or rank-correlation components.

## Phase 05A status

`{preflight_status}`
"""
(OUT / "SECONDARY_ANALYSIS_PREFLIGHT_REPORT.md").write_text(preflight, encoding="utf-8")

prereg = f"""# Secondary cross-omic program concordance preregistration

Status: frozen before Phase 05B execution. Timestamp (UTC): {timestamp}

## Scope

This is `SECONDARY_CROSS_OMIC_PROGRAM_CONCORDANCE`, not independent external validation, not a new single-gene discovery analysis, and not a replacement for Phase 04. It uses the strict 8,938 unique gene--protein mappings only. The Phase 04 anchors remain unchanged: 4,719/8,938 (52.80%) same-direction pairs, zero dual-FDR pairs, 263 protein-only associations, zero transcript-only associations, and three unresolved donor-metadata conflicts.

## Exclusions

Composite/shared protein columns, matrix/result-inconsistent identifiers, nonunique gene--protein relations, missing/nonfinite age effects, and duplicate relations are excluded before any result-aware calculation. No further exclusion is allowed based on direction or P value.

## Preset sets and hierarchy

Primary: `translation` = `GOBP_CYTOPLASMIC_TRANSLATION`. Secondary program sets: `macroautophagy` = `GOBP_MACROAUTOPHAGY`; `mTORC1` = `HALLMARK_MTORC1_SIGNALING`; `PI3K_AKT_mTOR` = `HALLMARK_PI3K_AKT_MTOR_SIGNALING`. `robust_transcriptomic_candidates` is frozen as `STABLE_A` or `STABLE_B` and is selection-conditioned descriptive only. Membership provenance, original/mapped size, duplicates, unmapped members and pairwise overlaps are recorded in `PRESET_GENESET_MEMBERSHIP_AUDIT.csv`.

## Primary direction analysis

For each set, report set size, same-sign count/proportion, difference from the 52.80% full-universe proportion, Fisher exact odds ratio with 95% confidence interval (set vs all other eligible genes; concordant vs discordant), and a one-sided fixed-size gene-label permutation P value using 100,000 permutations, seed 20260824. The permutation statistic is same-sign proportion and the P value is `(1 + number(permuted proportion >= observed proportion)) / 100001`. Fisher provides effect estimation; permutation is the primary empirical inference. The four program sets are BH-adjusted as one family. Robust candidates are not included in that family.

## Continuous-effect analysis

Spearman correlation (primary rank metric) and Pearson correlation (sensitivity description) will be reported for all mappings, the four program sets and robust candidates. A nonparametric percentile 95% gene-level bootstrap interval will use 10,000 resamples, seed 20260825, and be labeled descriptive because genes are correlated and are not biological replicates.

## Directional protein program score

This component requires the published protein `pvalue` to be confirmed as a valid two-sided P value. Its status is frozen as `DIRECTIONAL_PROTEIN_PROGRAM_SCORE_NOT_ESTIMABLE` pending that confirmation; no Z score will be constructed, and no P-value directionality assumption is allowed.

## Allowed sensitivity analyses

1. Exclude any zero effect (if present).
2. P=0 lower-bound alternatives only if the directional score becomes estimable.
3. Report set overlaps; principal analysis retains all frozen members.
4. A prespecified overlap-excluded program-set sensitivity analysis may be reported only alongside, never replacing, the main frozen-member result.

## Statistical boundaries

Gene-label permutation does not restore pathway correlation. Summary age effects do not identify within-donor cross-omic error covariance. No P>0.05 result will be interpreted as absence of concordance; nominal values will not be called FDR support; same-sign proportions are not replication/validation rates. No pathway scan, new enrichment, or result-driven set change is permitted.

## Input lock

`INPUT_MANIFEST_SHA256.csv` contains the input filenames, timestamps, sizes and SHA-256 hashes used for this preregistration.
"""
(OUT / "SECONDARY_CROSS_OMIC_PROGRAM_CONCORDANCE_PREREGISTRATION.md").write_text(prereg, encoding="utf-8")

print(preflight_status)
