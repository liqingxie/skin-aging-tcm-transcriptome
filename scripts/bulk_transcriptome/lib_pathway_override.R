gene_sets <- function(){
  files <- c('11_phase2_input/h.all.v2025.1.Hs.symbols.gmt','11_phase2_input/c2.cp.v2025.1.Hs.symbols.gmt','11_phase2_input/c5.go.v2025.1.Hs.symbols.gmt')
  lines <- unlist(lapply(files,readLines,warn=FALSE)); parts <- strsplit(lines,'\t',fixed=TRUE)
  terms <- c('MTORC1','PI3K_AKT_MTOR','AMPK','INSULIN','IGF','AMINO_ACID','RIBOSOM','TRANSLATION','AUTOPHAG','LYSOSOM','TFEB','MITOPHAG','CHAPERONE_MEDIATED','PROTEOST','SENESCEN','DNA_DAMAGE','P53','P21','P16','SASP','INFLAMMATORY','NFKB','OXIDATIVE_STRESS','EXTRACELLULAR_MATRIX','COLLAGEN','BASEMENT_MEMBRANE','ELASTIC','TGF_BETA','WOUND_HEAL','EPIDERM','SKIN_BARRIER','KERATIN')
  hit <- vapply(parts,function(x)any(vapply(terms,function(q)grepl(q,x[1],ignore.case=TRUE),logical(1))),logical(1)); parts<-parts[hit]
  sets<-setNames(lapply(parts,function(x)unique(x[-c(1,2)])),vapply(parts,`[[`,'',1));sets<-sets[lengths(sets)>=10]
  reg<-data.frame(gs_name=names(sets),database='MSigDB',version='2025.1.Hs',download_date='2026-08-05',human_gene_count=lengths(sets));write_csv(reg,'14_phase2_results/PATHWAY_GENE_SET_REGISTRY.csv')
  long<-do.call(rbind,lapply(names(sets),function(n)data.frame(gs_name=n,gene_symbol=sets[[n]])));write_csv(long,'11_phase2_input/PREDEFINED_GENE_SETS_LONG.csv');sets
}
