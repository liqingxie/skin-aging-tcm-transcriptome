options(stringsAsFactors=FALSE,timeout=3600);set.seed(20260805)
dirs<-c('19_phase2_5_input','20_phase2_5_scripts','21_phase2_5_qc','22_phase2_5_results','23_phase2_5_figures','24_phase2_5_reports','25_phase2_5_logs','26_phase3_final_signatures')
invisible(lapply(dirs,dir.create,recursive=TRUE,showWarnings=FALSE))
writeLines(capture.output(sessionInfo()),'PHASE2_5_R_sessionInfo.txt')
writeLines(c('# Phase 2.5 Decision Log','','- 2026-08-05: Phase 1 and Phase 2 artifacts remain read-only.','- 2026-08-05: Representative probes will be selected by median expression across all 48 samples before testing.','- 2026-08-05: Cells will never be treated as biological replicates.','- 2026-08-05: Stability thresholds are fixed exactly as requested and do not imply statistical significance.'),'25_phase2_5_logs/DECISION_LOG.md')

