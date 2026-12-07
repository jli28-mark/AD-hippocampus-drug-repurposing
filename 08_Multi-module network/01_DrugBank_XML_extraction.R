# DrugBank 5.1: extract drugs and human protein targets (no pharmacological triage)
# Streaming SAX parser: retains only selected fields of one drug at a time.
options(stringsAsFactors=FALSE, timeout=1200)
base_dir <- 'D:/My Desktop/drug/7.Multi-module network'
xml_file <- file.path(base_dir, 'full database.xml')
stopifnot(file.exists(xml_file))
for (p in c('XML','data.table')) {
  if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos='https://cloud.r-project.org')
  stopifnot(requireNamespace(p, quietly=TRUE))
}
library(XML)
library(data.table)
out <- file.path(base_dir,'01_DrugBank_cleaned',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
# Optional HGNC mapping is deliberately deferred to next step.
# XML paths are relative to the drugbank/drug root.
clean <- function(x) trimws(gsub('[[:space:]]+',' ',as.character(x)))
collapse <- function(x) paste(unique(x[!is.na(x) & nzchar(x)]),collapse='; ')
attr1 <- function(a,k) if (k %in% names(a)) as.character(a[[k]]) else ''
newdrug <- function(a) list(DrugBank_ID='', Drug_name='', Drug_type=attr1(a,'type'), Created=attr1(a,'created'), Updated=attr1(a,'updated'), All_IDs=character(), Groups=character(), ATC_code=character(), Indication='')
newtarget <- function(a) list(Target_ID='',Target_name='',Target_organism='',Known_action='',Actions=character(),PMIDs=character(),Reference_IDs=character(),Reference_URLs=character(),Target_position=attr1(a,'position'))
newprotein <- function(a) list(Protein_ID=attr1(a,'id'),Protein_source=attr1(a,'source'),Protein_name='',Gene_symbol='',Protein_organism='',Taxonomy_ID='',External_IDs=character(),UniProt_external=character(),Entrez_ID=character(),HGNC_ID=character(),Ensembl_ID=character())
s <- new.env(parent=emptyenv()); s$stack <- character(); s$buf <- ''; s$active <- ''; s$attrs <- character(); s$drugs <- list(); s$targets <- list(); s$n <- 0L; s$root <- NULL; s$d <- NULL; s$t <- NULL; s$p <- NULL; s$proteins <- list(); s$ext <- NULL
# Capture only the following leaves. Text is collected across SAX callbacks.
dpaths <- c('drugbank-id','name','groups/group','indication')
tpaths <- c('id','name','organism','known-action','actions/action','references/articles/article/pubmed-id','references/articles/article/ref-id','references/links/link/ref-id','references/links/link/url','references/textbooks/textbook/ref-id','references/attachments/attachment/ref-id')
ppaths <- c('name','gene-name','organism','external-identifiers/external-identifier/resource','external-identifiers/external-identifier/identifier')
relative <- function() paste(s$stack[-c(1L,2L)],collapse='/')
# Accept direct polypeptide and optional polypeptides container.
protein_prefix <- function(r) sub('^targets/target/(polypeptides/)?polypeptide/?','',r)
isprotein <- function(r) grepl('^targets/target/(polypeptides/)?polypeptide(/|$)',r)
isprotroot <- function(r) r %in% c('targets/target/polypeptide','targets/target/polypeptides/polypeptide')
add_relationships <- function() {
  ps <- s$proteins
  if (!length(ps)) ps <- list(newprotein(character()))
  for (p in ps) {
    z <- c(s$t,p)
    z$Has_polypeptide <- length(s$proteins)>0L
    z <- lapply(z,function(v) if(is.logical(v)) v else collapse(v))
    s$drug_targets[[length(s$drug_targets)+1L]] <- as.data.table(z)
  }
}
handlers <- list(
 startElement=function(name,attrs,...) {
  name <- sub('^.*:','',name); s$stack <- c(s$stack,name)
  if (length(s$stack)==1L) {stopifnot(name=='drugbank'); s$root <- attrs; return(invisible(NULL))}
  if (length(s$stack)==2L && name=='drug') {s$d <- newdrug(attrs); s$drug_targets <- list(); return(invisible(NULL))}
  if (is.null(s$d)) return(invisible(NULL))
  r <- relative()
  if (r=='targets/target') {s$t <- newtarget(attrs); s$proteins <- list()}
  if (isprotroot(r)) s$p <- newprotein(attrs)
  if (isprotein(r) && endsWith(r,'/external-identifiers/external-identifier')) s$ext <- list(resource='',identifier='')
  if (r=='atc-codes/atc-code') s$d$ATC_code <- c(s$d$ATC_code,attr1(attrs,'code'))
  if (isprotein(r) && protein_prefix(r)=='organism') s$p$Taxonomy_ID <- attr1(attrs,'ncbi-taxonomy-id')
  if (r %in% dpaths || r %in% paste0('targets/target/',tpaths) || (isprotein(r) && protein_prefix(r) %in% ppaths)) {s$active <- r; s$buf <- ''; s$attrs <- attrs}
  invisible(NULL)
 },
 text=function(x,...) {if(nzchar(s$active)) s$buf <- paste0(s$buf,x); invisible(NULL)},
 endElement=function(name,...) {
  r <- relative()
  if (!is.null(s$d) && nzchar(s$active) && identical(r,s$active)) {
   v <- clean(s$buf)
   if (r=='drugbank-id') {s$d$All_IDs <- c(s$d$All_IDs,v); if(tolower(attr1(s$attrs,'primary'))=='true') s$d$DrugBank_ID <- v}
   if (r=='name') s$d$Drug_name <- v
   if (r=='groups/group') s$d$Groups <- c(s$d$Groups,tolower(v))
   if (r=='indication') s$d$Indication <- v
   if (r=='targets/target/id') s$t$Target_ID <- v
   if (r=='targets/target/name') s$t$Target_name <- v
   if (r=='targets/target/organism') s$t$Target_organism <- v
   if (r=='targets/target/known-action') s$t$Known_action <- v
   if (r=='targets/target/actions/action') s$t$Actions <- c(s$t$Actions,v)
   if (startsWith(r,'targets/target/references/')) {
    if(endsWith(r,'/pubmed-id')) s$t$PMIDs <- c(s$t$PMIDs,v)
    if(endsWith(r,'/ref-id')) s$t$Reference_IDs <- c(s$t$Reference_IDs,v)
    if(endsWith(r,'/url')) s$t$Reference_URLs <- c(s$t$Reference_URLs,v)
   }
   if (isprotein(r)) {
    q <- protein_prefix(r)
    if(q=='name') s$p$Protein_name <- v
    if(q=='gene-name') s$p$Gene_symbol <- v
    if(q=='organism') s$p$Protein_organism <- v
    if(endsWith(q,'/resource')) s$ext$resource <- v
    if(endsWith(q,'/identifier')) s$ext$identifier <- v
   }
   s$active <- ''; s$buf <- ''; s$attrs <- character()
  }
  if (isprotein(r) && endsWith(r,'/external-identifiers/external-identifier')) {
   e <- s$ext; k <- tolower(e$resource); v <- e$identifier
   s$p$External_IDs <- c(s$p$External_IDs,paste0(e$resource,'=',v))
   if(grepl('uniprot|swiss.prot',k)) s$p$UniProt_external <- c(s$p$UniProt_external,v)
   if(grepl('entrez|^geneid$|^ncbi gene$|^genecard',k) && !grepl('genecard',k) && grepl('^[0-9]+$',v)) s$p$Entrez_ID <- c(s$p$Entrez_ID,v)
   if(grepl('hgnc|hugo',k) && grepl('^(HGNC:)?[0-9]+$',v)) s$p$HGNC_ID <- c(s$p$HGNC_ID,paste0('HGNC:',sub('^HGNC:','',v)))
   if(grepl('ensembl',k) && grepl('^ENSG[0-9]+(\\.[0-9]+)?$',v)) s$p$Ensembl_ID <- c(s$p$Ensembl_ID,v)
   s$ext <- NULL
  }
  if (isprotroot(r)) {s$proteins[[length(s$proteins)+1L]] <- s$p; s$p <- NULL}
  if (r=='targets/target') {add_relationships(); s$t <- NULL; s$proteins <- list()}
  if(length(s$stack)==2L && s$stack[2L]=='drug') {
   d <- s$d; stopifnot(nzchar(d$DrugBank_ID),grepl('^DB[0-9]+$',d$DrugBank_ID))
   approved <- 'approved' %in% d$Groups; withdrawn <- 'withdrawn' %in% d$Groups
   d <- lapply(d,collapse); d$Approved <- approved; d$Withdrawn <- withdrawn; d$Eligible_drug <- approved && !withdrawn
   s$n <- s$n+1L; s$drugs[[s$n]] <- as.data.table(d)
   if(length(s$drug_targets)) {
    t <- rbindlist(s$drug_targets,fill=TRUE); t[,DrugBank_ID:=d$DrugBank_ID]; s$targets[[length(s$targets)+1L]] <- t
   }
   s$d <- NULL; s$drug_targets <- NULL
   if(s$n %% 500L==0L) message('Drugs parsed: ',s$n)
  }
  s$stack <- head(s$stack,-1L); invisible(NULL)
 }
)
message('Streaming XML: ',xml_file)
XML::xmlEventParse(xml_file,handlers=handlers,useTagName=FALSE,addContext=FALSE,trim=FALSE)
stopifnot(s$n>0L,length(s$stack)==0L,length(s$targets)>0L)
d <- rbindlist(s$drugs,fill=TRUE); t <- rbindlist(s$targets,fill=TRUE)
stopifnot(!anyDuplicated(d$DrugBank_ID),all(t$DrugBank_ID %in% d$DrugBank_ID))
# Taxonomy ID takes precedence; inconsistent species fields are flagged for review.
human_label <- function(x) tolower(trimws(x)) %in% c('human','humans','homo sapiens','human (homo sapiens)','homo sapiens (human)')
t[,Human_status:=fcase(!Has_polypeptide,'No_polypeptide', Taxonomy_ID=='9606' & nzchar(Protein_organism) & !human_label(Protein_organism),'Species_conflict', Taxonomy_ID=='9606','Human_taxonomy',nzchar(Taxonomy_ID),'Nonhuman_taxonomy',human_label(Protein_organism),'Human_protein_label',!nzchar(Protein_organism) & human_label(Target_organism),'Human_target_label',default='Unresolved_or_nonhuman')]
t[,UniProt_ID:=fifelse(grepl('swiss.prot|uniprot|trembl',Protein_source,ignore.case=TRUE),Protein_ID,UniProt_external)]
t[,Has_identifier:=nzchar(Gene_symbol)|nzchar(UniProt_ID)|nzchar(Entrez_ID)|nzchar(HGNC_ID)|nzchar(Ensembl_ID)]
t <- merge(t,d[,.(DrugBank_ID,Drug_name,Drug_type,Groups,Approved,Withdrawn,Eligible_drug)],by='DrugBank_ID',all.x=TRUE,sort=FALSE)
t[,Eligible_target:=Eligible_drug & Human_status %in% c('Human_taxonomy','Human_protein_label','Human_target_label') & Has_identifier]
setcolorder(t,c('DrugBank_ID','Drug_name','Drug_type','Target_ID','Target_name','Gene_symbol','UniProt_ID','Entrez_ID','HGNC_ID','Ensembl_ID'))
a <- d[Eligible_drug==TRUE]; h <- t[Eligible_target==TRUE]
stopifnot(nrow(a)>0L,nrow(h)>0L)
# Retain evidence-level records; final gene-level deduplication occurs after HGNC mapping.
h <- unique(h)
counts <- h[,.(N_target_records=.N,N_distinct_DrugBank_target_ID=uniqueN(Target_ID[nzchar(Target_ID)])),by=DrugBank_ID]
a <- merge(a,counts,by='DrugBank_ID',all.x=TRUE,sort=FALSE)
a[is.na(N_target_records),`:=`(N_target_records=0L,N_distinct_DrugBank_target_ID=0L)]
a[,Extraction_status:=fifelse(N_target_records>0L,'Has_eligible_target','No_eligible_target')]
write <- function(x,n) fwrite(x,file.path(out,n),bom=TRUE,na='')
write(d,'01_DrugBank_all_drugs.csv'); write(a,'02_DrugBank_approved_drugs.csv'); write(t,'03_DrugBank_all_target_relationships.csv'); write(h,'04_DrugBank_approved_human_targets.csv')
summary <- data.table(Metric=c('All_drugs','Approved_including_withdrawn','Approved_nonwithdrawn','All_target_records','Eligible_human_target_records','Approved_drugs_with_eligible_targets','Approved_drugs_without_eligible_targets'),N=c(nrow(d),sum(d$Approved),nrow(a),nrow(t),nrow(h),sum(a$N_target_records>0),sum(a$N_target_records==0)))
write(summary,'05_DrugBank_extraction_summary.csv')
write(t[, .N,by=.(Eligible_drug,Human_status,Has_identifier)],'06_Target_exclusion_audit.csv')
write(a[, .N,by=.(Drug_type,Extraction_status)],'07_Drug_type_summary.csv')
write(h[, .N,by=.(Known_action)],'08_Known_action_summary.csv')
write(t[Eligible_drug==TRUE & Eligible_target==FALSE],'09_Excluded_target_records.csv')
writeLines(c(paste('Input:',xml_file),paste('Size bytes:',file.info(xml_file)$size),paste(names(s$root),s$root,sep=': '),'Target records only; enzymes/carriers/transporters not parsed.','No BBB, ATC, mechanism, PET or clinical filtering.','No HGNC harmonization or PPI mapping yet.','Human labels used only if taxonomy unavailable.'),file.path(out,'Database_provenance.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
print(summary); message('Completed: ',out)
