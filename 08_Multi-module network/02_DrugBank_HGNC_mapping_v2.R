# DrugBank -> HGNC: offline identifier harmonization, no PPI or pharmacological filtering
options(stringsAsFactors=FALSE, error=NULL)
# Disable interactive recover/browser on errors for this one-click script.
base_dir <- 'D:/My Desktop/drug/7.Multi-module network'
if (!requireNamespace('data.table', quietly=TRUE)) install.packages('data.table')
library(data.table)
# Set explicitly if multiple extraction runs exist.
target_file <- NULL
if (is.null(target_file)) {
  ff <- list.files(file.path(base_dir,'01_DrugBank_cleaned'),
    pattern='^04_DrugBank_approved_human_targets\\.csv$',recursive=TRUE,full.names=TRUE)
  if (!length(ff)) stop('Target input not found')
  target_file <- ff[order(file.info(ff)$mtime,decreasing=TRUE)][1]
  if (length(ff)>1L) warning('Multiple inputs found; using newest: ',target_file)
}
hgnc_file <- file.path(base_dir,'hgnc_complete_set.txt')
approved_file <- file.path(dirname(target_file),'02_DrugBank_approved_drugs.csv')
stopifnot(file.exists(target_file),file.exists(hgnc_file))
cat('Target input:',target_file,'\nHGNC:',hgnc_file,'\n')
out_dir <- file.path(base_dir,'02_HGNC_mapping',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
write_tab <- function(x,n) {
  stopifnot(is.data.frame(x))
  fwrite(x,file.path(out_dir,n),na='')
}
read_tab <- function(f,...) fread(f,colClasses='character',na.strings=c('','NA'),...)
db <- read_tab(target_file)
h <- read_tab(hgnc_file,sep='\t')
req <- c('DrugBank_ID','Drug_name','Drug_type','Target_ID','Gene_symbol','UniProt_ID','HGNC_ID','Entrez_ID','Ensembl_ID','Taxonomy_ID','Known_action','Actions','PMIDs','External_IDs')
stopifnot(all(req %in% names(db)),nrow(db)==10420L,uniqueN(db$DrugBank_ID)==1974L,all(db$Taxonomy_ID=='9606'))
stopifnot(all(c('hgnc_id','symbol','status','locus_group','entrez_id','ensembl_gene_id','uniprot_ids','prev_symbol','alias_symbol') %in% names(h)))
h <- h[status=='Approved']
stopifnot(!anyNA(h$hgnc_id),!anyDuplicated(h$hgnc_id),!anyDuplicated(h$symbol),sum(h$locus_group=='protein-coding gene',na.rm=TRUE)==19299L)
# Index ALL approved loci before restricting to protein-coding genes; avoids false fallback.
tokens <- function(x,sep='|') {
  if (!length(x)||all(is.na(x))) return(character())
  x <- trimws(unlist(strsplit(x[!is.na(x)],sep,fixed=TRUE),use.names=FALSE))
  unique(x[nzchar(x)])
}
make_index <- function(field,multi=FALSE) {
  v <- h[[field]]; keep <- which(!is.na(v)&nzchar(trimws(v)))
  keys <- if(multi) lapply(v[keep],tokens) else as.list(trimws(v[keep]))
  split(rep(h$hgnc_id[keep],lengths(keys)),unlist(keys,use.names=FALSE))
}
idx <- list(HGNC=make_index('hgnc_id'),Entrez=make_index('entrez_id'),Ensembl=make_index('ensembl_gene_id'),UniProt=make_index('uniprot_ids',TRUE),Symbol=make_index('symbol'),Previous=make_index('prev_symbol',TRUE),Alias=make_index('alias_symbol',TRUE))
lookup <- function(index,keys) unique(unlist(index[keys],use.names=FALSE))
collapse <- function(x) paste(sort(unique(x[!is.na(x)&nzchar(x)])),collapse='; ')
# Cross-check stable identifiers. Historical symbols can corroborate an otherwise
# resolved identity; an exact approved symbol pointing elsewhere is a conflict.
resolve <- function(hid,ent,ens,uni,sym) {
  keys <- list(HGNC=tokens(hid),Entrez=tokens(ent),Ensembl=sub('\\.[0-9]+$','',tokens(ens)),UniProt=tokens(uni))
  hits <- lapply(names(keys),function(k) lookup(idx[[k]],keys[[k]])); names(hits)<-names(keys)
  # Canonical accession fallback only for explicit UniProt isoform suffix.
  if (!length(hits$UniProt)) hits$UniProt <- lookup(idx$UniProt,sub('-[0-9]+$','',keys$UniProt))
  sh <- lookup(idx$Symbol,tokens(sym)); ph <- lookup(idx$Previous,tokens(sym)); ah <- lookup(idx$Alias,tokens(sym))
  nonempty <- hits[lengths(hits)>0L]; n <- length(nonempty)
  candidate <- if(n) Reduce(intersect,nonempty) else character()
  status <- 'UNMAPPED'; chosen <- NA_character_
  if(n) {
    if(!length(candidate)) status <- 'ID_CONFLICT'
    else if(length(candidate)>1L) status <- 'AMBIGUOUS'
    else if(length(sh)&&!candidate %in% sh) status <- 'ID_CONFLICT'
    else if(!length(sh)&&length(union(ph,ah))&&!candidate %in% union(ph,ah)) status <- 'ID_CONFLICT'
    else {chosen <- candidate; status <- if(n>=2L) 'MULTI_ID_CONCORDANT' else 'SINGLE_ID_UNIQUE'}
  } else {
    # Conservative fallback: exact symbol first, otherwise require unique historical union.
    candidates <- if(length(sh)) sh else union(ph,ah)
    if(length(candidates)>1L) status <- 'AMBIGUOUS'
    if(length(candidates)==1L) {chosen <- candidates; status <- if(length(sh)) 'SYMBOL_EXACT' else if(chosen %in% ph) 'PREVIOUS_SYMBOL_UNIQUE' else 'ALIAS_UNIQUE'}
  }
  j <- match(chosen,h$hgnc_id)
  if(!is.na(j)&&!isTRUE(h$locus_group[j]=='protein-coding gene')) status <- 'NON_PROTEIN_CODING'
  if(!is.na(j)&&status!='NON_PROTEIN_CODING'&&(is.na(h$entrez_id[j])||!grepl('^[0-9]+$',h$entrez_id[j]))) status <- 'NO_VALID_ENTREZ'
  data.table(Mapping_status=status,Resolved_HGNC_ID=chosen,Approved_symbol=h$symbol[j],Mapped_Entrez_ID=h$entrez_id[j],Mapped_Ensembl_ID=h$ensembl_gene_id[j],Mapped_locus_group=h$locus_group[j],HGNC_hits=collapse(hits$HGNC),Entrez_hits=collapse(hits$Entrez),Ensembl_hits=collapse(hits$Ensembl),UniProt_hits=collapse(hits$UniProt),Symbol_hits=collapse(sh),Previous_hits=collapse(ph),Alias_hits=collapse(ah),N_stable_ID_types=n,Unresolved_supplied_IDs=collapse(names(keys)[lengths(keys)>0L & lengths(hits)==0L]))
}
# Map distinct identifier tuples only, then restore every evidence record.
idcols <- c('HGNC_ID','Entrez_ID','Ensembl_ID','UniProt_ID','Gene_symbol')
u <- unique(db[,..idcols]); u[, Mapping_key := .I]
m <- rbindlist(lapply(seq_len(nrow(u)),function(i) resolve(u$HGNC_ID[i],u$Entrez_ID[i],u$Ensembl_ID[i],u$UniProt_ID[i],u$Gene_symbol[i])))
u <- cbind(u,m)
db[, Original_row := .I]
a <- merge(db,u,by=idcols,all.x=TRUE,sort=FALSE); setorder(a,Original_row)
stopifnot(nrow(a)==nrow(db),identical(a$Original_row,seq_len(nrow(db))),!anyNA(a$Mapping_status))
accepted <- c('MULTI_ID_CONCORDANT','SINGLE_ID_UNIQUE','SYMBOL_EXACT','PREVIOUS_SYMBOL_UNIQUE','ALIAS_UNIQUE')
a[, Eligible_mapping := Mapping_status %in% accepted]
stopifnot(is.data.table(a), is.logical(a$Eligible_mapping), !anyNA(a$Eligible_mapping), any(a$Eligible_mapping))
write_tab(a,'01_DrugBank_HGNC_mapping_audit.csv')
write_tab(a[Mapping_status=='ID_CONFLICT'],'02_DrugBank_identifier_conflicts.csv')
write_tab(a[Eligible_mapping == FALSE],'03_DrugBank_unmapped_targets.csv')
# Preserve all evidence in audit. Consolidated pairs summarize, not overwrite evidence.
pairs <- a[Eligible_mapping == TRUE,.(Drug_name=collapse(Drug_name),Drug_type=collapse(Drug_type),Approved_symbol=collapse(Approved_symbol),Entrez_ID=collapse(Mapped_Entrez_ID),Ensembl_ID=collapse(Mapped_Ensembl_ID),Original_Target_IDs=collapse(Target_ID),Original_UniProt_IDs=collapse(UniProt_ID),Original_Gene_symbols=collapse(Gene_symbol),Known_action=collapse(Known_action),Actions=collapse(unlist(lapply(Actions,tokens,sep=';'))),PMIDs=collapse(unlist(lapply(PMIDs,tokens,sep=';'))),Mapping_status=collapse(Mapping_status),N_evidence_records=.N),by=.(DrugBank_ID,HGNC_ID=Resolved_HGNC_ID)]
stopifnot(!anyDuplicated(pairs[,.(DrugBank_ID,HGNC_ID)]),all(grepl('^[0-9]+$',pairs$Entrez_ID)))
stopifnot(is.data.table(pairs), nrow(pairs)>0L, sum(pairs$N_evidence_records)==sum(a$Eligible_mapping))
# Entrez identifiers must not represent multiple distinct HGNC genes in the final network input.
stopifnot(!anyDuplicated(unique(pairs[, .(HGNC_ID, Entrez_ID)])$Entrez_ID))
setorder(pairs,DrugBank_ID,HGNC_ID)
write_tab(pairs,'04_DrugBank_unique_drug_gene_pairs.csv')
sets <- pairs[,.(Drug_name=collapse(Drug_name),Drug_type=collapse(Drug_type),N_unique_targets=.N,Target_HGNC_IDs=paste(HGNC_ID,collapse=';'),Target_symbols=paste(Approved_symbol,collapse=';'),Target_Entrez_IDs=paste(Entrez_ID,collapse=';')),by=DrugBank_ID]
write_tab(sets,'05_DrugBank_drug_target_sets.csv')
mapping_summary <- data.table(Stage=c('Input records','Input drugs','Mapped records','Excluded records','Unique mapped drug-gene pairs','Drugs with mapped targets','Unique mapped HGNC genes'),N=c(nrow(a),uniqueN(a$DrugBank_ID),sum(a$Eligible_mapping),sum(!a$Eligible_mapping),nrow(pairs),nrow(sets),uniqueN(pairs$HGNC_ID)))
write_tab(mapping_summary,'06_DrugBank_mapping_summary.csv')
write_tab(a[,.(Records=.N,Drugs=uniqueN(DrugBank_ID)),by=Mapping_status],'07_Mapping_status_summary.csv')
coverage <- a[,.(N_input_records=.N,N_mapped_records=sum(Eligible_mapping)),by=DrugBank_ID]
coverage <- merge(coverage,sets[,.(DrugBank_ID,N_unique_targets)],by='DrugBank_ID',all.x=TRUE)
if(file.exists(approved_file)) {
  approved <- read_tab(approved_file)
  stopifnot(all(c('DrugBank_ID','Drug_name','Drug_type') %in% names(approved)),!anyDuplicated(approved$DrugBank_ID),all(coverage$DrugBank_ID %in% approved$DrugBank_ID))
  coverage <- merge(approved[,.(DrugBank_ID,Drug_name,Drug_type)],coverage,by='DrugBank_ID',all.x=TRUE)
} else warning('Approved-drug table absent; coverage limited to 1974 input drugs')
for(k in c('N_input_records','N_mapped_records','N_unique_targets')) set(coverage,which(is.na(coverage[[k]])),k,0L)
coverage[, Status := fifelse(N_input_records==0L,'NO_ELIGIBLE_HUMAN_TARGET',fifelse(N_unique_targets==0L,'NO_MAPPED_TARGET','HGNC_MAPPED'))]
write_tab(coverage,'08_Drug_level_coverage.csv')
# Identical target sets are retained for all drugs, with shared set key for later computation.
sets[, Target_set_key := vapply(strsplit(Target_Entrez_IDs,';',fixed=TRUE),function(x) paste(sort(unique(x)),collapse=';'),character(1))]
sets[, Target_set_ID := sprintf('TS%05d',match(Target_set_key,sort(unique(Target_set_key))))]
write_tab(sets[,.(DrugBank_ID,Target_set_ID,N_unique_targets,Target_set_key)],'09_Identical_target_sets.csv')
writeLines(c(paste('Input:',target_file),paste('HGNC:',hgnc_file),paste('MD5:',paste(tools::md5sum(c(target_file,hgnc_file)),collapse='; ')), 'No PPI mapping or pharmacological filtering performed. All known-action categories retained.'),file.path(out_dir,'Mapping_provenance.txt'))
writeLines(capture.output(sessionInfo()),file.path(out_dir,'sessionInfo.txt'))
stopifnot(sum(sets$N_unique_targets)==nrow(pairs), sum(coverage$N_mapped_records)==sum(a$Eligible_mapping), sum(coverage$N_input_records)==nrow(a))
writeLines('SUCCESS: HGNC mapping completed; no PPI mapping performed.',file.path(out_dir,'RUN_COMPLETE.txt'))
print(mapping_summary); print(a[, .N, by=Mapping_status]); cat('\nOutput:',out_dir,'\n')
