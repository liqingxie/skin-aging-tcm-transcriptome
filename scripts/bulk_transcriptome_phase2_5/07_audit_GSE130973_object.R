cols<-c('item','value','status');x<-data.frame(item=c('object_class','Seurat_version','assays','metadata_fields','cell_count','feature_count','active_identity','reductions','clusters','donor','age_group','author_cell_type'),value='UNAVAILABLE',status='DOWNLOAD_UNRESOLVED');write.csv(x,'22_phase2_5_results/GSE130973_AUTHOR_METADATA_AUDIT.csv',row.names=FALSE)

