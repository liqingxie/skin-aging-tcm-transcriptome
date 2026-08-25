# Software-version recovery audit

## Scope and rules

This was a read-only provenance audit limited to the exact versions of `fgsea`, `GSVA`, `msigdbr`, `GEOquery`, Python, `requests`, and `pandas`. No formal analysis was rerun, and no manuscript, figure, source data, or result was modified. Versions were not inferred from release dates, typical environments, current installations, or package compatibility.

## Results

| SOFTWARE | VERSION | EVIDENCE_FILE | STATUS |
|---|---:|---|---|
| fgsea | UNVERIFIED | `PHASE2_R_sessionInfo.txt`; `PHASE2_5_R_sessionInfo.txt`; `12_phase2_scripts/lib_phase2.R`; `METHODS_FINAL_REAUDIT_SOFTWARE_STATUS.csv` | UNVERIFIED |
| GSVA | UNVERIFIED | `PHASE2_5_R_sessionInfo.txt`; `20_phase2_5_scripts/04_rerun_GSE85358_gene_level.R`; `METHODS_FINAL_REAUDIT_SOFTWARE_STATUS.csv` | UNVERIFIED |
| msigdbr | UNVERIFIED | `PHASE2_R_sessionInfo.txt`; `12_phase2_scripts/lib_phase2.R`; `METHODS_FINAL_REAUDIT_SOFTWARE_STATUS.csv` | UNVERIFIED |
| GEOquery | UNVERIFIED | `PHASE2_R_sessionInfo.txt`; `12_phase2_scripts/lib_phase2.R`; `METHODS_FINAL_REAUDIT_SOFTWARE_STATUS.csv` | UNVERIFIED |
| Python | 3.12.13 | `PHASE3_Python_session.txt`; `PHASE3B_Python_session.txt` | VERIFIED |
| requests | 2.34.2 | `PHASE3_Python_session.txt`; `PHASE3B_Python_session.txt` | VERIFIED |
| pandas | 3.0.1 | `PHASE3_Python_session.txt`; `PHASE3B_Python_session.txt` | VERIFIED |

## Evidence assessment

The two independent Phase 3 Python environment snapshots explicitly record the same values: Python 3.12.13, requests 2.34.2, and pandas 3.0.1. These are direct historical run records and therefore meet the verification standard.

The frozen R scripts confirm that the four requested R packages were used, but they do not encode package versions. The recovered Phase 2 and Phase 2.5 `sessionInfo()` files do not list these packages or their versions. No project `renv.lock`, package-library snapshot, or other formal-run version manifest was found that could reliably bind an exact version of these packages to the relevant analyses. The later environment-recovery session records only R and base-package information; a current or unrelated recovered library cannot establish the historical formal-analysis versions. Therefore all four exact R package versions remain UNVERIFIED.

## Boundary of interpretation

`UNVERIFIED` here concerns reporting-level version provenance. It does not negate the separately documented use of the packages/functions, nor does it establish a scientific-method conflict.

SOFTWARE_VERSION_RECOVERY_STATUS = PARTIAL
