"""Join frozen RNA and published protein summaries; do not refit any model."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"<PROJECT_ROOT>")
OUT = ROOT / "103_PXD029785_external_proteomics_audit" / "04_confirmatory_cross_omic_comparison"

rna = pd.read_csv(ROOT / "14_phase2_results" / "GSE226189_age_linear_all_genes.csv")
stability = pd.read_csv(
    ROOT / "22_phase2_5_results" / "GSE226189_FINAL_SIGNATURE_STABILITY.csv",
    usecols=["gene_symbol", "stability_class"],
)
link = pd.read_csv(
    ROOT / "103_PXD029785_external_proteomics_audit" / "03_cohort_identity_and_protein_id_linkage" / "PXD029785_PROTEIN_IDENTIFIER_LINKAGE.csv"
)
gene_sets = pd.read_csv(ROOT / "11_phase2_input" / "PREDEFINED_GENE_SETS_LONG.csv")

# Strict one-to-one, human-symbol linkage only; no composite matrix columns.
rna = rna[rna["gene_symbol"].notna() & rna["gene_symbol"].astype(str).str.len().gt(0)].copy()
rna["gene_symbol"] = rna["gene_symbol"].astype(str).str.upper()
stability["gene_symbol"] = stability["gene_symbol"].astype(str).str.upper()
rna = rna.merge(stability, on="gene_symbol", how="left")

protein = link[link["linkage_category"].eq("UNIQUE_SINGLE_PROTEIN_ID")].copy()
protein = protein[
    protein["reported_primary_gene_symbol"].notna()
    & protein["reported_primary_gene_symbol"].astype(str).str.len().gt(0)
].copy()
protein["reported_primary_gene_symbol"] = protein["reported_primary_gene_symbol"].astype(str).str.upper()

protein_gene_count = protein.groupby("reported_primary_gene_symbol")["matrix_protein_column"].nunique()
rna_gene_count = rna.groupby("gene_symbol")["gene_id"].nunique()
protein = protein[protein["reported_primary_gene_symbol"].map(protein_gene_count).eq(1)].copy()
rna = rna[rna["gene_symbol"].map(rna_gene_count).eq(1)].copy()

protein = protein[
    [
        "reported_primary_gene_symbol",
        "matrix_protein_column",
        "linked_age_result_ProteinID",
        "UniProt_accession",
        "AgeBeta",
        "pvalue",
        "BHAdjPval",
    ]
].rename(
    columns={
        "reported_primary_gene_symbol": "gene_symbol",
        "matrix_protein_column": "protein_matrix_column",
        "linked_age_result_ProteinID": "protein_result_id",
        "pvalue": "protein_pvalue",
        "BHAdjPval": "protein_FDR",
    }
)

comparison = rna.merge(protein, on="gene_symbol", how="inner")
comparison["rna_direction"] = np.where(
    comparison["beta_per_10_years"].gt(0),
    "HIGHER_WITH_AGE",
    np.where(comparison["beta_per_10_years"].lt(0), "LOWER_WITH_AGE", "ZERO"),
)
comparison["protein_direction"] = np.where(
    comparison["AgeBeta"].gt(0),
    "HIGHER_WITH_AGE",
    np.where(comparison["AgeBeta"].lt(0), "LOWER_WITH_AGE", "ZERO"),
)
comparison["direction_relation"] = np.where(
    comparison["rna_direction"].eq("ZERO") | comparison["protein_direction"].eq("ZERO"),
    "NOT_EVALUABLE_ZERO_EFFECT",
    np.where(comparison["rna_direction"].eq(comparison["protein_direction"]), "CONCORDANT", "DISCORDANT"),
)
comparison["rna_FDR05"] = comparison["FDR"].lt(0.05)
comparison["protein_FDR05"] = comparison["protein_FDR"].lt(0.05)
comparison["evidence_class"] = np.select(
    [
        comparison["rna_FDR05"] & comparison["protein_FDR05"] & comparison["direction_relation"].eq("CONCORDANT"),
        comparison["rna_FDR05"] & comparison["protein_FDR05"] & comparison["direction_relation"].eq("DISCORDANT"),
        ~comparison["rna_FDR05"] & comparison["protein_FDR05"],
        comparison["rna_FDR05"] & ~comparison["protein_FDR05"],
        comparison["direction_relation"].eq("CONCORDANT"),
    ],
    [
        "FDR_SUPPORTED_CROSS_OMIC_AGREEMENT",
        "FDR_SUPPORTED_DISCORDANCE",
        "PROTEIN_ONLY_AGE_ASSOCIATION",
        "TRANSCRIPT_ONLY_AGE_ASSOCIATION",
        "DESCRIPTIVE_DIRECTIONAL_CONCORDANCE",
    ],
    default="DESCRIPTIVE_DIRECTIONAL_DISCORDANCE",
)

focus_definitions = {
    "Ribosome_or_translation__GOBP_CYTOPLASMIC_TRANSLATION": ["GOBP_CYTOPLASMIC_TRANSLATION"],
    "Macroautophagy__GOBP_MACROAUTOPHAGY": ["GOBP_MACROAUTOPHAGY"],
    "mTORC1__HALLMARK_MTORC1_SIGNALING": ["HALLMARK_MTORC1_SIGNALING"],
    "PI3K_AKT_mTOR__HALLMARK_PI3K_AKT_MTOR_SIGNALING": ["HALLMARK_PI3K_AKT_MTOR_SIGNALING"],
}
focus_sets = {
    label: set(gene_sets.loc[gene_sets["gs_name"].isin(names), "gene_symbol"].astype(str).str.upper())
    for label, names in focus_definitions.items()
}
focus_sets["Robust_age_related_candidates__STABLE_A_OR_STABLE_B"] = set(
    comparison.loc[comparison["stability_class"].isin(["STABLE_A", "STABLE_B"]), "gene_symbol"]
)

for label, genes in focus_sets.items():
    comparison[label] = comparison["gene_symbol"].isin(genes)

output_columns = [
    "gene_symbol", "gene_id", "beta_per_10_years", "FDR", "rna_direction",
    "protein_matrix_column", "protein_result_id", "UniProt_accession", "AgeBeta",
    "protein_pvalue", "protein_FDR", "protein_direction", "direction_relation",
    "evidence_class", "stability_class",
] + list(focus_sets)
comparison[output_columns].sort_values("gene_symbol").to_csv(
    OUT / "CROSS_OMIC_UNIQUE_GENE_PROTEIN_COMPARISON.csv", index=False
)

summary_rows = []
for label, subset in [("ALL_UNIQUE_MAPPINGS", comparison)] + [
    (label, comparison[comparison[label]]) for label in focus_sets
]:
    summary_rows.append(
        {
            "analysis_set": label,
            "n_unique_gene_protein_mappings": len(subset),
            "n_detected_proteins": subset["protein_result_id"].nunique(),
            "n_direction_concordant": int(subset["direction_relation"].eq("CONCORDANT").sum()),
            "percent_direction_concordant": 100 * subset["direction_relation"].eq("CONCORDANT").mean() if len(subset) else np.nan,
            "n_both_FDR05": int((subset["rna_FDR05"] & subset["protein_FDR05"]).sum()),
            "n_both_FDR05_direction_concordant": int(subset["evidence_class"].eq("FDR_SUPPORTED_CROSS_OMIC_AGREEMENT").sum()),
            "n_both_FDR05_direction_discordant": int(subset["evidence_class"].eq("FDR_SUPPORTED_DISCORDANCE").sum()),
            "n_protein_only_FDR05": int(subset["evidence_class"].eq("PROTEIN_ONLY_AGE_ASSOCIATION").sum()),
            "n_transcript_only_FDR05": int(subset["evidence_class"].eq("TRANSCRIPT_ONLY_AGE_ASSOCIATION").sum()),
        }
    )
summary = pd.DataFrame(summary_rows)
summary.to_csv(OUT / "CROSS_OMIC_CONFIRMATORY_SUMMARY.csv", index=False)

classes = comparison.groupby("evidence_class").size().reset_index(name="n")
classes["percent_of_unique_mappings"] = 100 * classes["n"] / len(comparison)
classes.to_csv(OUT / "CROSS_OMIC_EVIDENCE_CLASS_COUNTS.csv", index=False)

run_metadata = {
    "rna_frozen_tested_rows": int(len(pd.read_csv(ROOT / "14_phase2_results" / "GSE226189_age_linear_all_genes.csv"))),
    "rna_nonempty_symbol_rows_after_unique_gene_filter": int(len(rna)),
    "protein_matrix_columns": int(len(link)),
    "protein_unique_single_columns": int(link["linkage_category"].eq("UNIQUE_SINGLE_PROTEIN_ID").sum()),
    "strict_unique_gene_protein_mappings": int(len(comparison)),
    "statistical_models_refit": False,
}
(OUT / "RUN_METADATA.json").write_text(json.dumps(run_metadata, indent=2), encoding="utf-8")

print(json.dumps(run_metadata, indent=2))
print(summary.to_string(index=False))
print(classes.to_string(index=False))
