# Analysis order

1. Prepare and audit the bulk transcriptome datasets, then fit the frozen cohort-specific models.
2. Run stability analyses and export the frozen ageing signatures.
3. Run the donor-aware supportive single-cell workflow.
4. Build and freeze the structure-resolved TCM chemical library and LINCS coverage audit.
5. Apply the frozen full-12,328-gene-space LINCS confirmatory screen and its prespecified sensitivity analyses.
6. Run the confirmatory and secondary cross-omic comparisons.
7. Generate manuscript figures from the frozen result/source-data tables.

The supplied scripts retain their stage-oriented naming. See the source-to-release manifest for provenance and SHA-256 values. The public datasets and intermediate objects are not bundled; configure `<PROJECT_ROOT>` and dataset locations before execution.

