# Skin ageing × TCM transcriptome analysis

This repository contains the analysis scripts, frozen result tables, source data, and environment records supporting a study of human skin ageing transcriptomes and traditional Chinese medicine (TCM)-derived compounds.

## Scope

The release covers:

- bulk transcriptome analyses of GSE226189 and GSE85358;
- donor-aware supportive single-cell analysis of GSE130973;
- stability and gene-set analyses;
- systematic TCM chemical-library and LINCS identity audits;
- the preregistered six-compound confirmatory LINCS perturbational screen;
- confirmatory and secondary cross-omic comparison with PXD029785;
- the frozen source data used for the final TCM/LINCS overview figure.

The large public source matrices are not redistributed. Obtain them from their original repositories: GEO accessions GSE226189, GSE85358, GSE130973, and GSE70138, and ProteomeXchange accession PXD029785. Users must comply with the source repositories' terms.

## Important interpretation boundary

The LINCS primary score uses the full 12,328-gene Level-5 space: 978 landmark genes are directly measured and 11,350 genes are model-inferred. Perturbational findings are hypothesis-generating transcriptomic evidence, not proof of anti-ageing activity, a specific molecular mechanism, or clinical efficacy.

## Repository layout

- `scripts/`: analysis and audit scripts grouped by analysis stage.
- `results/`: compact frozen result tables.
- `data/`: selected figure source data and selected supplementary audit tables.
- `environment/`: recovered software-version and R session records.
- `docs/`: frozen protocol and interpretation records.
- `manifest/`: source-to-release SHA-256 manifest.

## Reproducibility notes

This is a source-grounded reproducibility release, not a one-command workflow. Some scripts originated in staged project directories and therefore expect the public datasets and intermediate files described in their headers or companion records. Local absolute paths were replaced in the release copies by `<PROJECT_ROOT>` or `<USER_HOME>`; the original source-file SHA-256 and the released-copy SHA-256 are both recorded in `manifest/PUBLIC_RELEASE_FILE_MANIFEST.csv`.

No statistical analysis was rerun to assemble this repository. The repository excludes raw large matrices, downloaded package libraries, caches, manuscripts, ethics documents, personal contact details, and historical failed outputs.

## Supplementary-table scope

The `data/supplementary` directory contains the frozen tables directly supporting the expanded chemical-library and six-compound screening workflow (S21–S35 subset as listed). It is not presented as a replacement for the journal's complete supplementary-information package. S15 and S16 are intentionally omitted here because the local submission copy requires a separate duplication-resolution audit before public redistribution.

## License

Code is released under the MIT License. Data derived from third-party public repositories remain subject to the terms of the original data providers; citation of the original datasets is required.

## Citation

Please cite the archived release DOI once available. The GitHub release and Zenodo DOI will be recorded in `CITATION.cff` and `CODE_AVAILABILITY.md`.

