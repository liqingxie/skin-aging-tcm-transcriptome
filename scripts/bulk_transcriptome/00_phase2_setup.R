options(stringsAsFactors=FALSE, timeout=1800)
set.seed(20260805)
dirs <- c('11_phase2_input','12_phase2_scripts','13_phase2_qc','14_phase2_results','15_phase2_figures','16_phase2_reports','17_phase2_logs','18_phase3_signature_exports')
invisible(lapply(dirs, dir.create, recursive=TRUE, showWarnings=FALSE))
writeLines(capture.output(sessionInfo()), 'PHASE2_R_sessionInfo.txt')
writeLines(c('# Phase 2 Decision Log','','- 2026-08-05: Phase 1 artifacts treated as read-only.','- 2026-08-05: Only complete, readable, checksum-recorded files may be analysis_ready.','- 2026-08-05: GSE226189 uses integer geneCOUNT files and donor age as a continuous variable.','- 2026-08-05: No undocumented passage or batch covariates will be invented.','- 2026-08-05: GSE130973 is underpowered localization, never independent validation.','- 2026-08-05: GSE243204, GSE274955, GSE116968 and PRJCA013220 remain outside core inference.'),'17_phase2_logs/DECISION_LOG.md')

