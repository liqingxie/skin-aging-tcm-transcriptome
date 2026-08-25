options(stringsAsFactors = FALSE)
root <- "C:/GSE130973_recovery"
out <- file.path(root, "12_sc_supportive_analysis")
map_path <- file.path(root, "11_annotation_recovery/04_barcode_mapping/RDS_CELLXGENE_BARCODE_MAP.csv")
stopifnot(file.exists(map_path))
m <- read.csv(map_path, check.names = FALSE)
required <- c("rds_barcode", "rds_donor", "rds_age_group", "h5ad_author_celltype")
stopifnot(all(required %in% names(m)), nrow(m) == 15457L, !anyDuplicated(m$rds_barcode))

make_coverage <- function(label, file_name, level_name) {
  x <- m[, c("rds_donor", "rds_age_group", label)]
  names(x)[3] <- "label"
  tab <- as.data.frame(table(x$rds_donor, x$rds_age_group, x$label), stringsAsFactors = FALSE)
  names(tab) <- c("donor", "age_group", level_name, "n_cells")
  tab <- tab[tab$n_cells > 0, ]
  tab$cell_count_tier <- ifelse(tab$n_cells >= 50, "PRIORITY_GE50", ifelse(tab$n_cells >= 20, "CONDITIONAL_20_49", "DESCRIPTIVE_LT20"))
  write.csv(tab, file.path(out, "03_cell_coverage", file_name), row.names = FALSE)
  tab
}

main <- make_coverage("h5ad_author_celltype", "DONOR_BY_CELLTYPE_COUNTS.csv", "cell_type")
fibro_labels <- unique(m$h5ad_author_celltype[grepl("fibroblast", m$h5ad_author_celltype, ignore.case = TRUE)])
fibro <- m[m$h5ad_author_celltype %in% fibro_labels, , drop = FALSE]
if (nrow(fibro)) {
  old_m <- m; m <- fibro
  subtype <- make_coverage("h5ad_author_celltype", "DONOR_BY_FIBROBLAST_SUBTYPE_COUNTS.csv", "fibroblast_subtype")
  m <- old_m
} else subtype <- data.frame()

eligibility <- function(tab, label_col, label_kind) {
  labs <- sort(unique(tab[[label_col]]))
  do.call(rbind, lapply(labs, function(z) {
    d <- tab[tab[[label_col]] == z & tab$n_cells >= 20, ]
    ny <- sum(unique(d$donor[d$age_group == "YOUNG"]) != "")
    no <- sum(unique(d$donor[d$age_group == "OLD"]) != "")
    nall <- length(unique(d$donor))
    eligible <- ny >= 2 && no >= 2 && nall >= 4
    priority <- eligible && all(d$n_cells >= 50)
    data.frame(label_kind = label_kind, label = z, n_young_donors_ge20 = ny, n_old_donors_ge20 = no,
               n_total_donors_ge20 = nall, min_included_cells = if(nrow(d)) min(d$n_cells) else NA,
               max_included_cells = if(nrow(d)) max(d$n_cells) else NA,
               analysis_status = ifelse(!eligible, "INELIGIBLE_DESCRIPTIVE_ONLY", ifelse(priority, "ELIGIBLE_PRIORITY", "ELIGIBLE_CONDITIONAL")),
               stringsAsFactors = FALSE)
  }))
}
elig <- eligibility(main, "cell_type", "AUTHOR_CELLTYPE")
if (nrow(subtype)) elig <- rbind(elig, eligibility(subtype, "fibroblast_subtype", "AUTHOR_FIBROBLAST_SUBTYPE"))
write.csv(elig, file.path(out, "03_cell_coverage", "CELLTYPE_ANALYSIS_ELIGIBILITY.csv"), row.names = FALSE)
write.csv(elig[elig$analysis_status != "INELIGIBLE_DESCRIPTIVE_ONLY", ], file.path(out, "03_cell_coverage", "LOCKED_ELIGIBLE_LABELS.csv"), row.names = FALSE)
cat("COVERAGE_AUDIT_COMPLETE\n")
print(elig)
