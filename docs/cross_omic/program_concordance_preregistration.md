# Secondary cross-omic program concordance preregistration

Status: frozen before Phase 05B execution. Timestamp (UTC): 2026-08-24T10:32:34+00:00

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
