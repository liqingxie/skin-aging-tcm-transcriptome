options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db)})
f <- '19_phase2_5_input/GSM2265724_feature_extraction.txt.gz'
z <- readLines(gzfile(f), warn=FALSE)
h <- grep('^FEATURES', z)[1]
header <- substring(z[h], nchar('FEATURES')+2)
dat <- z[(h+1):length(z)]; dat <- dat[startsWith(dat,'DATA')]
txt <- paste(c(header, substring(dat,nchar('DATA')+2)),collapse='\n')
ann <- read.delim(textConnection(txt),check.names=FALSE,quote='',comment.char='',fill=TRUE)
ann <- ann[,c('ProbeName','ControlType','GeneName','SystematicName','accessions','chr_coord','Sequence')]
names(ann) <- c('original_probe_id','control_type','platform_gene_symbol','refseq_id','accession_string','chromosomal_location','sequence')
ann$ensembl_id <- sub('[|].*','',sub('.*ens[|]','',ann$accession_string))
ann$ensembl_id[!grepl('ens[|]ENS',ann$accession_string)] <- ''
valid <- ann$platform_gene_symbol %in% keys(org.Hs.eg.db,'SYMBOL')
ann$current_HGNC_symbol <- ifelse(valid,ann$platform_gene_symbol,'')
ann$mapping_method <- ifelse(valid,'official_feature_extraction_symbol_validated_org.Hs.eg.db','official_feature_extraction_unresolved')
ann$mapping_confidence <- ifelse(valid,'high','unresolved')
ann$multi_gene_probe_flag <- grepl('///|;|,',ann$platform_gene_symbol)
ann$representative_probe_flag <- FALSE
ann$mapping_notes <- ifelse(ann$multi_gene_probe_flag,'MULTI_GENE_PROBE','')
saveRDS(ann,'19_phase2_5_input/GPL17077_annotation_parsed.rds')
write.csv(ann,'22_phase2_5_results/GSE85358_PROBE_TO_GENE_MAP.csv',row.names=FALSE)
o <- readRDS('11_phase2_input/GSE85358/GSE85358_prepared.rds'); ids <- rownames(o$expression); m <- match(ids,ann$original_probe_id); mapped <- !is.na(m)
qc <- data.frame(metric=c('expression_total_probes','official_feature_table_rows','official_unique_probe_ids','matched_expression_probes','match_rate','control_probe_count','probes_with_gene_symbol','probes_with_entrez_or_refseq','probes_with_ensembl','probes_without_gene_annotation','one_to_one_probe_gene_mappings','multi_gene_probes','genes_with_multiple_probes','duplicate_probe_ids'),value=c(length(ids),nrow(ann),length(unique(ann$original_probe_id)),sum(mapped),mean(mapped),sum(ann$control_type!=0),sum(ann$platform_gene_symbol!=''),sum(ann$refseq_id!=''),sum(ann$ensembl_id!=''),sum(ann$platform_gene_symbol==''&ann$refseq_id==''&ann$ensembl_id==''),sum(ann$current_HGNC_symbol!=''&!ann$multi_gene_probe_flag),sum(ann$multi_gene_probe_flag),sum(table(ann$current_HGNC_symbol[ann$current_HGNC_symbol!=''])>1),sum(duplicated(ann$original_probe_id))))
write.csv(qc,'21_phase2_5_qc/GPL17077_ANNOTATION_QC.csv',row.names=FALSE)
write.csv(ann[ann$control_type!=0,],'21_phase2_5_qc/GSE85358_CONTROL_PROBE_EXCLUSIONS.csv',row.names=FALSE)
