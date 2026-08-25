# Phase 05B: frozen-estimate secondary program concordance only.
options(stringsAsFactors = FALSE)

root <- "<USER_HOME>/Documents/\u4e2d\u533b\u76ae\u80a4/Skin_Aging_TCM_Transcriptome"
out <- file.path(root, "103_PXD029785_external_proteomics_audit", "05_secondary_cross_omic_program_concordance")
input <- file.path(root, "103_PXD029785_external_proteomics_audit", "04_confirmatory_cross_omic_comparison", "CROSS_OMIC_UNIQUE_GENE_PROTEIN_COMPARISON.csv")
d <- read.csv(input, check.names = FALSE)

set_cols <- c(
  translation = "Ribosome_or_translation__GOBP_CYTOPLASMIC_TRANSLATION",
  macroautophagy = "Macroautophagy__GOBP_MACROAUTOPHAGY",
  mTORC1 = "mTORC1__HALLMARK_MTORC1_SIGNALING",
  PI3K_AKT_mTOR = "PI3K_AKT_mTOR__HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  robust_transcriptomic_candidates = "Robust_age_related_candidates__STABLE_A_OR_STABLE_B"
)
d[set_cols] <- lapply(d[set_cols], function(x) tolower(as.character(x)) == "true")
program_sets <- names(set_cols)[1:4]
seed_perm <- 20260824L
seed_boot <- 20260825L
n_perm <- 100000L
n_boot <- 10000L

if (nrow(d) != 8938L || sum(d$direction_relation == "CONCORDANT") != 4719L || anyDuplicated(d$gene_symbol)) {
  stop("PHASE05A_PREFLIGHT_FAILED_STOPPED: frozen anchors were not reproduced")
}
if (any(!is.finite(d$beta_per_10_years)) || any(!is.finite(d$AgeBeta))) stop("Nonfinite frozen effects")

d$concordant <- d$direction_relation == "CONCORDANT"

wilson_ci <- function(x, n, conf = 0.95) {
  if (n == 0) return(c(NA_real_, NA_real_))
  z <- qnorm(1 - (1 - conf)/2)
  p <- x / n
  den <- 1 + z^2/n
  ctr <- (p + z^2/(2*n))/den
  half <- z * sqrt((p*(1-p) + z^2/(4*n))/n)/den
  c(max(0, ctr-half), min(1, ctr+half))
}

run_sign <- function(name, membership, adjust_family = FALSE) {
  inside <- d$concordant[membership]
  outside <- d$concordant[!membership]
  a <- sum(inside); b <- sum(!inside); c <- sum(outside); e <- sum(!outside)
  tbl <- matrix(c(a, b, c, e), nrow = 2, byrow = TRUE,
                dimnames = list(c("set", "background"), c("concordant", "discordant")))
  ft <- fisher.test(tbl, alternative = "two.sided", conf.level = 0.95)
  set.seed(seed_perm + match(name, names(set_cols)))
  # rhyper samples the same null distribution as assigning a fixed-size label set.
  null_success <- rhyper(n_perm, m = sum(d$concordant), n = sum(!d$concordant), k = length(inside))
  null_prop <- null_success / length(inside)
  obs_prop <- mean(inside)
  p_emp <- (1 + sum(null_prop >= obs_prop)) / (1 + n_perm)
  ci <- wilson_ci(a, length(inside))
  list(
    result = data.frame(
      analysis_set = name, n_set = length(inside), n_background = length(outside),
      n_concordant = a, prop_concordant = obs_prop,
      prop_difference_vs_full = obs_prop - mean(d$concordant),
      prop_wilson_ci_low = ci[1], prop_wilson_ci_high = ci[2],
      fisher_odds_ratio = unname(ft$estimate), fisher_ci_low = ft$conf.int[1], fisher_ci_high = ft$conf.int[2],
      fisher_two_sided_p = ft$p.value, permutation_one_sided_p = p_emp,
      bh_family = if (adjust_family) "four_program_sets" else "selection_conditioned_descriptive",
      stringsAsFactors = FALSE
    ),
    diagnostic = data.frame(
      analysis_set = name, seed = seed_perm + match(name, names(set_cols)), n_permutations = n_perm,
      observed_concordance_proportion = obs_prop, null_mean = mean(null_prop), null_sd = sd(null_prop),
      null_q025 = unname(quantile(null_prop, .025)), null_q50 = unname(quantile(null_prop, .5)),
      null_q975 = unname(quantile(null_prop, .975)), n_null_ge_observed = sum(null_prop >= obs_prop),
      permutation_one_sided_p = p_emp, stringsAsFactors = FALSE
    )
  )
}

sign_output <- lapply(names(set_cols), function(nm) run_sign(nm, d[[set_cols[[nm]]]], nm %in% program_sets))
sign_result <- do.call(rbind, lapply(sign_output, `[[`, "result"))
sign_result$permutation_BH_q <- NA_real_
program_idx <- sign_result$analysis_set %in% program_sets
sign_result$permutation_BH_q[program_idx] <- p.adjust(sign_result$permutation_one_sided_p[program_idx], method = "BH")
write.csv(sign_result, file.path(out, "PROGRAM_SIGN_CONCORDANCE_RESULTS.csv"), row.names = FALSE)
perm_diag <- do.call(rbind, lapply(sign_output, `[[`, "diagnostic"))
write.csv(perm_diag, file.path(out, "PERMUTATION_DIAGNOSTICS.csv"), row.names = FALSE)

bootstrap_cor <- function(x, y, method, seed) {
  n <- length(x)
  set.seed(seed)
  vals <- replicate(n_boot, {
    ix <- sample.int(n, n, replace = TRUE)
    suppressWarnings(cor(x[ix], y[ix], method = method))
  })
  vals <- vals[is.finite(vals)]
  c(low = unname(quantile(vals, .025)), high = unname(quantile(vals, .975)))
}

run_cor <- function(name, membership, index) {
  sub <- d[membership, ]
  rows <- lapply(c("spearman", "pearson"), function(method) {
    ct <- suppressWarnings(cor.test(sub$beta_per_10_years, sub$AgeBeta, method = method, exact = FALSE))
    ci <- bootstrap_cor(sub$beta_per_10_years, sub$AgeBeta, method, seed_boot + index * 10L + ifelse(method == "spearman", 1L, 2L))
    data.frame(
      analysis_set = name, correlation = method, n = nrow(sub), rho_or_r = unname(ct$estimate), nominal_cor_test_p = ct$p.value,
      bootstrap95_low = ci["low"], bootstrap95_high = ci["high"], bootstrap_resamples = n_boot,
      ci_interpretation = "descriptive_gene_level_bootstrap_only__genes_not_independent", stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

cor_output <- list(run_cor("ALL_UNIQUE_MAPPINGS", rep(TRUE, nrow(d)), 0L))
for (i in seq_along(set_cols)) cor_output[[length(cor_output)+1L]] <- run_cor(names(set_cols)[i], d[[set_cols[[i]]]], i)
cor_result <- do.call(rbind, cor_output)
write.csv(cor_result, file.path(out, "PROGRAM_EFFECT_RANK_CORRELATION_RESULTS.csv"), row.names = FALSE)

# Directional score remains explicitly unavailable: p-value sidedness was not established.
score_placeholder <- data.frame(
  status = "DIRECTIONAL_PROTEIN_PROGRAM_SCORE_NOT_ESTIMABLE",
  reason = "Published/workbook materials available to this audit do not explicitly confirm protein_pvalue as a two-sided P value; no Z-score transformation was performed.",
  p_zero_count = sum(d$protein_pvalue == 0),
  p_invalid_count = sum(!is.finite(d$protein_pvalue) | d$protein_pvalue < 0 | d$protein_pvalue > 1),
  stringsAsFactors = FALSE
)
write.csv(score_placeholder, file.path(out, "DIRECTIONAL_PROTEIN_PROGRAM_SCORE_RESULTS.csv"), row.names = FALSE)

# Prespecified sensitivity: exclude zero coefficients. Expected to retain all rows; reported, never substituted.
sens <- d[d$beta_per_10_years != 0 & d$AgeBeta != 0, ]
sensitivity <- data.frame(
  sensitivity = "exclude_zero_effect_in_either_layer", n_before = nrow(d), n_after = nrow(sens),
  n_concordant_after = sum(sens$concordant), prop_concordant_after = mean(sens$concordant),
  conclusion_changed = nrow(sens) != nrow(d), stringsAsFactors = FALSE
)
write.csv(sensitivity, file.path(out, "PRESPECIFIED_SENSITIVITY_RESULTS.csv"), row.names = FALSE)

write.csv(d, file.path(out, "SECONDARY_CROSS_OMIC_GENE_LEVEL_RESULTS.csv"), row.names = FALSE)

cat("PHASE05B_COMPLETE\n")
