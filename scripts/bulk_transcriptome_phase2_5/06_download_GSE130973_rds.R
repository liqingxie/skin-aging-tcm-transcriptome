# Recovery command is executed externally with curl because it requires robust resume/retry.
# Official URL: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_seurat_analysis_lyko.rds.gz
# Single-stream transfer remained incomplete; eight Range requests were also unreliable.
write.csv(data.frame(dataset_id='GSE130973',target='GSE130973_seurat_analysis_lyko.rds.gz',expected_bytes=462376986,download_status='DOWNLOAD_UNRESOLVED',notes='Official single-stream and eight-range attempts incomplete; partial files are not readable or analysis-ready'),'21_phase2_5_qc/GSE130973_DOWNLOAD_STATUS.csv',row.names=FALSE)

