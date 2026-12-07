# Meta-AD: GO and KEGG over-representation analysis (ORA)
# References: clusterProfiler 4.0 (Wu et al., 2021, doi:10.1016/j.xinn.2021.100141)
# https://github.com/GuangchuangYu/enrichment4GTEx_clusterProfiler
# Adaptation: explicit hypergeometric tests with complete size-eligible BH families,
# HGNC mapping, experiment-specific universe, annotation snapshots and plot-only GO redundancy reduction.
# No GSEA, PPI, Reactome, or modification of the original signature.

options(timeout=1800, stringsAsFactors=FALSE)
base_dir <- 'D:/My Desktop/drug/5.function'
FDR_cut <- 0.05
min_size <- 10L
max_size <- 500L
top_n <- 10L
similarity_cut <- 0.7
# Set TRUE to refresh the frozen GO/KEGG annotation snapshot intentionally.
refresh_annotation <- FALSE
# Set TRUE to use Wang GO semantic similarity for plot-only redundancy reduction.
reduce_GO <- TRUE

inputs <- file.path(base_dir,c('meta_all_genes.csv','signature_candidates.csv','hgnc_complete_set.txt'))
names(inputs) <- c('background','signature','HGNC')
if (!all(file.exists(inputs))) stop('Missing input: ', paste(inputs[!file.exists(inputs)],collapse='; '))
if (file.info(inputs['HGNC'])$size < 1e6) stop('HGNC is not the complete annotation table (check .source.txt confusion).')
root <- file.path(base_dir,'MetaAD109_GO_KEGG')
out <- file.path(root,paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
if(dir.exists(out)) stop('Run directory already exists; rerun after one second.')
for(d in c('01_mapping','02_results','03_figures','04_supplement','05_reproducibility')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
mapdir <- file.path(out,'01_mapping'); resdir <- file.path(out,'02_results'); figdir <- file.path(out,'03_figures'); suppdir <- file.path(out,'04_supplement'); repdir <- file.path(out,'05_reproducibility')
cache <- file.path(root,'annotation_cache'); dir.create(cache,recursive=TRUE,showWarnings=FALSE)

message('[1/7] Packages and input checks')
if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
cran <- c('data.table','ggplot2','patchwork')
bioc <- c('AnnotationDbi','org.Hs.eg.db','GO.db','KEGGREST',if(reduce_GO) 'GOSemSim')
for(p in cran) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
for(p in bioc) if(!requireNamespace(p,quietly=TRUE)) BiocManager::install(p,ask=FALSE,update=FALSE)
stopifnot(all(vapply(c(cran,bioc),requireNamespace,logical(1),quietly=TRUE)))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
write_csv <- function(x,path) data.table::fwrite(x,path,na='NA')
read_tab <- function(path) data.table::fread(path,data.table=FALSE,check.names=FALSE,encoding='UTF-8')
bg <- read_tab(inputs['background']); sig <- read_tab(inputs['signature']); hgnc <- read_tab(inputs['HGNC'])
need <- c('HGNC_ID','gene_symbol','Meta_log2FC')
for(x in list(bg,sig)) stopifnot(all(need %in% names(x)),!anyNA(x$HGNC_ID),all(nzchar(x$HGNC_ID)),!anyDuplicated(x$HGNC_ID),is.numeric(x$Meta_log2FC),all(is.finite(x$Meta_log2FC)))
stopifnot(nrow(bg)==14533L,nrow(sig)==109L,sum(sig$Meta_log2FC>0)==15L,sum(sig$Meta_log2FC<0)==94L)
if('Fit_status' %in% names(bg)) stopifnot(all(bg$Fit_status=='ok'))
if('Meta_SE' %in% names(bg)) stopifnot(all(is.finite(bg$Meta_SE)&bg$Meta_SE>0))
if('Meta_FDR' %in% names(bg)) stopifnot(all(is.finite(bg$Meta_FDR)&bg$Meta_FDR>=0&bg$Meta_FDR<=1))
ix <- match(sig$HGNC_ID,bg$HGNC_ID)
stopifnot(!anyNA(ix),all(abs(sig$Meta_log2FC-bg$Meta_log2FC[ix])<1e-6))
if('Signature_candidate' %in% names(bg)) {
 flag <- toupper(trimws(as.character(bg$Signature_candidate)))
 stopifnot(all(flag %in% c('TRUE','FALSE','1','0','T','F')),setequal(bg$HGNC_ID[flag %in% c('TRUE','1','T')],sig$HGNC_ID))
}
write_csv(data.frame(Input=names(inputs),Path=unname(inputs),MD5=unname(tools::md5sum(inputs))),file.path(repdir,'Input_checksums.csv'))

message('[2/7] HGNC to Entrez mapping and fixed gene sets')
stopifnot(all(c('hgnc_id','symbol','entrez_id','locus_group') %in% names(hgnc)))
h <- unique(data.frame(HGNC_ID=trimws(as.character(hgnc$hgnc_id)),HGNC_symbol=as.character(hgnc$symbol),Entrez=trimws(as.character(hgnc$entrez_id)),Locus=as.character(hgnc$locus_group)))
h <- h[!is.na(h$HGNC_ID)&nzchar(h$HGNC_ID),,drop=FALSE]
# Conservative one-to-one mapping across the full HGNC snapshot, not just the 109 genes.
valid <- h[!is.na(h$Entrez)&grepl('^[1-9][0-9]*$',h$Entrez)&!is.na(h$Locus)&h$Locus=='protein-coding gene',,drop=FALSE]
amb_h <- unique(valid$HGNC_ID[duplicated(valid$HGNC_ID)|duplicated(valid$HGNC_ID,fromLast=TRUE)])
amb_e <- unique(valid$Entrez[duplicated(valid$Entrez)|duplicated(valid$Entrez,fromLast=TRUE)])
amb_h <- union(amb_h,valid$HGNC_ID[valid$Entrez %in% amb_e])
valid <- valid[!valid$HGNC_ID %in% amb_h,,drop=FALSE]
stopifnot(!anyDuplicated(valid$HGNC_ID),!anyDuplicated(valid$Entrez))
map <- bg[,need,drop=FALSE]
j <- match(map$HGNC_ID,valid$HGNC_ID)
map$HGNC_symbol <- valid$HGNC_symbol[j]; map$Entrez <- valid$Entrez[j]
map$Mapping_status <- ifelse(!is.na(map$Entrez),'Mapped',ifelse(map$HGNC_ID %in% amb_h,'Ambiguous_mapping',ifelse(map$HGNC_ID %in% h$HGNC_ID,'No_valid_protein_coding_Entrez','HGNC_ID_absent')))
map$Signature <- map$HGNC_ID %in% sig$HGNC_ID
map$Signature_direction <- ifelse(map$Signature,ifelse(map$Meta_log2FC>0,'UP','DOWN'),NA_character_)
write_csv(map,file.path(mapdir,'Background_HGNC_Entrez_audit.csv'))
write_csv(map[match(sig$HGNC_ID,map$HGNC_ID),],file.path(mapdir,'Meta109_HGNC_Entrez_audit.csv'))
u <- unique(na.omit(map$Entrez)); stopifnot(length(u)>0)
sets_h <- list(All=sig$HGNC_ID,UP=sig$HGNC_ID[sig$Meta_log2FC>0],DOWN=sig$HGNC_ID[sig$Meta_log2FC<0])
sets_e <- lapply(sets_h,function(s) unique(na.omit(map$Entrez[match(s,map$HGNC_ID)])))
stopifnot(all(vapply(sets_e,function(s) all(s %in% u),logical(1))))
print(data.frame(Set=names(sets_e),Input=vapply(sets_h,length,integer(1)),Entrez_mapped=vapply(sets_e,length,integer(1))))
cat('Mapped background:',length(u),'of',nrow(bg),'\n')

message('[3/7] GO and KEGG annotation snapshots')
# Snapshot GOALL (ancestor-propagated annotation) and live KEGG, independently of query genes.
# Freeze the snapshot for subsequent runs, with checksums and source metadata.
ann_file <- file.path(cache,'GO_KEGG_annotation.rds')
if(!file.exists(ann_file)||refresh_annotation) {
 org <- org.Hs.eg.db::org.Hs.eg.db
 go0 <- suppressMessages(AnnotationDbi::select(org,keys=AnnotationDbi::keys(org,keytype='ENTREZID'),keytype='ENTREZID',columns=c('GOALL','ONTOLOGYALL')))
 go0 <- unique(go0[!is.na(go0$GOALL)&!is.na(go0$ONTOLOGYALL)&go0$ONTOLOGYALL %in% c('BP','CC','MF'),c('ENTREZID','GOALL','ONTOLOGYALL')])
 go_terms <- suppressMessages(AnnotationDbi::select(GO.db::GO.db,keys=intersect(unique(go0$GOALL),AnnotationDbi::keys(GO.db::GO.db,keytype='GOID')),keytype='GOID',columns='TERM'))
 go0 <- go0[go0$GOALL %in% go_terms$GOID[!is.na(go_terms$TERM)],,drop=FALSE]
 go <- lapply(c('BP','CC','MF'),function(ont) {
  z <- go0[go0$ONTOLOGYALL==ont,,drop=FALSE]
  unique(data.frame(ID=z$GOALL,Entrez=as.character(z$ENTREZID),Description=go_terms$TERM[match(z$GOALL,go_terms$GOID)]))
 }); names(go) <- c('BP','CC','MF')
 retry <- function(fun) {
  for(i in 1:3) {
   a <- tryCatch(fun(),error=function(e){message(conditionMessage(e));NULL})
   if(!is.null(a)&&length(a)>0) return(a)
   if(i<3) Sys.sleep(3*i)
  }; stop('KEGG REST unavailable; check internet or retry. No empty KEGG result is treated as negative.')
 }
 links <- retry(function() KEGGREST::keggLink('pathway','hsa'))
 labs <- retry(function() KEGGREST::keggList('pathway','hsa'))
 kn <- sub('^path:','',names(labs)); kid <- sub('^path:','',unname(links)); kg <- sub('^hsa:','',names(links))
 stopifnot(all(grepl('^hsa[0-9]{5}$',kid)),all(grepl('^[0-9]+$',kg)))
 kegg <- unique(data.frame(ID=kid,Entrez=kg,Description=sub(' - Homo sapiens \\(human\\)$','',unname(labs[match(kid,kn)]))))
 if(anyNA(kegg$Description)) stop('KEGG pathway names missing; retry annotation download.')
 annotation <- c(go,list(KEGG=kegg))
 provenance <- list(created_UTC=format(Sys.time(),tz='UTC',usetz=TRUE),org_version=as.character(packageVersion('org.Hs.eg.db')),GO_version=as.character(packageVersion('GO.db')),org_metadata=AnnotationDbi::metadata(org),GO_metadata=AnnotationDbi::metadata(GO.db::GO.db),KEGG_source='https://rest.kegg.jp/link/pathway/hsa and https://rest.kegg.jp/list/pathway/hsa')
 saveRDS(list(annotation=annotation,provenance=provenance),ann_file)
}
snap <- readRDS(ann_file); annotation <- snap$annotation
stopifnot(identical(names(annotation),c('BP','CC','MF','KEGG')),all(vapply(annotation,nrow,integer(1))>0))
for(db in names(annotation)) write_csv(annotation[[db]],file.path(repdir,paste0(db,'_TERM2GENE_snapshot.csv')))
writeLines(c(capture.output(str(snap$provenance)),paste('Annotation snapshot MD5:',tools::md5sum(ann_file))),file.path(repdir,'Annotation_provenance.txt'))

message('[4/7] ORA: 12 independent BH families')
# Explicit one-sided hypergeometric ORA, equivalent to one-sided Fisher's exact test.
# Effective universe = Entrez-mapped background annotated to ANY term in this database/ontology,
# before applying size restrictions. BH includes every size-eligible term, even zero overlaps.
# No p-value, overlap-count or significance pre-filter before BH.
run_ora <- function(db,query,set_name) {
 a <- annotation[[db]]; a <- a[a$Entrez %in% u,,drop=FALSE]
 universe <- sort(unique(a$Entrez)); query <- intersect(query,universe)
 N <- length(universe); n <- length(query)
 pathways <- split(a$Entrez,a$ID); pathways <- lapply(pathways,unique)
 sizes <- lengths(pathways); pathways <- pathways[sizes>=min_size & sizes<=max_size]
 ids <- names(pathways); M <- lengths(pathways); hit <- lapply(pathways,intersect,y=query); k <- lengths(hit)
 if(N==0L||length(ids)==0L) stop('No eligible terms in ',db,'; inspect annotation.')
 p <- if(n==0L) rep(1,length(ids)) else phyper(k-1,M,N-M,n,lower.tail=FALSE)
 adj <- p.adjust(p,method='BH')
 gene_string <- function(v,field) paste(map[[field]][match(sort(v),map$Entrez)],collapse='/')
 r <- data.frame(Set=set_name,Database=db,ID=ids,Description=a$Description[match(ids,a$ID)],Count=unname(k),Gene_set_size=unname(M),Query_annotated=n,Background_annotated=N,GeneRatio=paste0(k,'/',n),BgRatio=paste0(M,'/',N),GeneRatio_numeric=if(n>0) k/n else NA_real_,FoldEnrichment=if(n>0) (k/n)/(M/N) else NA_real_,P_value=p,FDR=adj,Entrez_IDs=vapply(hit,function(v) paste(sort(v),collapse='/'),character(1)),HGNC_IDs=vapply(hit,gene_string,character(1),field='HGNC_ID'),Gene_symbols=vapply(hit,gene_string,character(1),field='gene_symbol'),stringsAsFactors=FALSE,row.names=NULL)
 r <- r[order(r$FDR,r$P_value,-r$Count,r$ID),,drop=FALSE]
 r$Significant <- r$FDR<FDR_cut
 label <- paste(set_name,db,sep='_')
 write_csv(r,file.path(resdir,paste0(label,'_all_tested_terms.csv')))
 write_csv(r[r$Significant,,drop=FALSE],file.path(resdir,paste0(label,'_FDR_lt_0.05.csv')))
 write_csv(map[!is.na(map$Entrez)&map$Entrez %in% universe,c('HGNC_ID','gene_symbol','Entrez')],file.path(mapdir,paste0(db,'_effective_background.csv')))
 qmap <- map[match(sets_h[[set_name]],map$HGNC_ID),,drop=FALSE]; qmap$Annotated_in_database <- !is.na(qmap$Entrez)&qmap$Entrez %in% universe
 write_csv(qmap,file.path(mapdir,paste0(label,'_query_annotation_audit.csv')))
 sm <- data.frame(Set=set_name,Database=db,Original_query=length(sets_h[[set_name]]),Entrez_mapped_query=length(sets_e[[set_name]]),Annotated_query=n,Original_background=nrow(bg),Entrez_mapped_background=length(u),Annotated_background=N,Tested_terms=nrow(r),Terms_with_overlap=sum(r$Count>0),Significant_terms=sum(r$Significant))
 list(table=r,summary=sm)
}
ans <- list()
for(s in names(sets_e)) for(db in names(annotation)) {
 label <- paste(s,db,sep='_'); ans[[label]] <- run_ora(db,sets_e[[s]],s); print(ans[[label]]$summary)
}
summary_table <- do.call(rbind,lapply(ans,`[[`,'summary')); rownames(summary_table)<-NULL
all_results <- do.call(rbind,lapply(ans,`[[`,'table')); rownames(all_results)<-NULL
write_csv(summary_table,file.path(suppdir,'Enrichment_summary_12_tests.csv'))
write_csv(all_results,file.path(suppdir,'GO_KEGG_all_tested_terms.csv'))
write_csv(all_results[all_results$Significant,,drop=FALSE],file.path(suppdir,'GO_KEGG_significant_terms.csv'))

message('[5/7] Select significant terms for display only')
# Greedy Wang semantic similarity reduction: retain best FDR term first; skip later
# GO terms with similarity >= 0.7 to any retained term. Full inference never changes.
sem_cache <- list()
choose_display <- function(r,db) {
 z <- r[r$Significant,,drop=FALSE]
 if(!nrow(z)) return(z)
 if(!reduce_GO||db=='KEGG') return(head(z,top_n))
 if(is.null(sem_cache[[db]])) sem_cache[[db]] <<- GOSemSim::godata('org.Hs.eg.db',ont=db,computeIC=FALSE)
 keep <- integer()
 for(i in seq_len(nrow(z))) {
  if(!length(keep)) {keep <- i; next}
  sim <- GOSemSim::mgoSim(z$ID[i],z$ID[keep],semData=sem_cache[[db]],measure='Wang',combine=NULL)
  if(!any(is.finite(sim)&sim>=similarity_cut)) keep <- c(keep,i)
  if(length(keep)>=top_n) break
 }
 z[keep,,drop=FALSE]
}
plot_data <- lapply(ans,function(x) choose_display(x$table,x$summary$Database))
display <- do.call(rbind,plot_data); rownames(display)<-NULL
write_csv(display,file.path(suppdir,'Displayed_significant_terms.csv'))

message('[6/7] Plot GO and KEGG (significant terms only)')
# One common scale across panels for FDR colour and Count size.
# No significant terms: explicit empty panel rather than plotting nominal positives.
maxcount <- max(c(1,display$Count),na.rm=TRUE)
maxscore <- max(c(-log10(FDR_cut),-log10(pmax(display$FDR,.Machine$double.xmin))),na.rm=TRUE)
wrap_label <- function(x,width=48) vapply(x,function(s) paste(strwrap(s,width=width),collapse='\n'),character(1))
plot_panel <- function(z,db,s) {
 ttl <- switch(db,BP='GO: Biological process',CC='GO: Cellular component',MF='GO: Molecular function',KEGG='KEGG pathways')
 if(!nrow(z)) return(ggplot()+annotate('text',x=0,y=0,label='No terms at FDR < 0.05',size=3.6)+xlim(-1,1)+ylim(-1,1)+labs(title=ttl)+theme_void(base_size=11)+theme(plot.title=element_text(face='bold',size=12),plot.margin=margin(8,8,8,8)))
 z$Label <- factor(z$ID,levels=rev(z$ID)); z$Score <- -log10(pmax(z$FDR,.Machine$double.xmin))
 labels <- setNames(wrap_label(z$Description),z$ID)
 ggplot(z,aes(GeneRatio_numeric,Label,size=Count,colour=Score))+
  geom_point(alpha=.92)+scale_y_discrete(labels=labels)+
  scale_size_continuous(name='Gene count',range=c(2.5,7),limits=c(0,maxcount))+
  scale_colour_gradient(low='#91B5D4',high='#B2182B',limits=c(-log10(FDR_cut),maxscore+1e-9),name=expression(-log[10](FDR)))+
  scale_x_continuous(expand=expansion(mult=c(.04,.12)))+
  labs(title=ttl,x='Gene ratio',y=NULL)+theme_bw(base_size=11)+
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),axis.text.y=element_text(colour='black',size=9),plot.title=element_text(face='bold',size=12),legend.title=element_text(size=10),plot.margin=margin(8,10,8,8))
}
save_plot <- function(p,stem,w,h) {
 ggsave(file.path(figdir,paste0(stem,'.pdf')),plot=p,width=w,height=h,units='in',bg='white')
 ggsave(file.path(figdir,paste0(stem,'.png')),plot=p,width=w,height=h,units='in',dpi=600,bg='white')
}
for(s in names(sets_e)) {
 panels <- lapply(names(annotation),function(db) plot_panel(plot_data[[paste(s,db,sep='_')]],db,s)); names(panels)<-names(annotation)
 # Separate files plus combined figure, GO panel A and KEGG panel B.
 for(db in names(panels)) save_plot(panels[[db]],paste0(s,'_',db,'_dotplot'),7.5,max(3.2,2+0.55*nrow(plot_data[[paste(s,db,sep='_')]])))
 go_panel <- patchwork::wrap_plots(panels[c('BP','CC','MF')],ncol=1,heights=vapply(c('BP','CC','MF'),function(db) max(3,1.8+.55*nrow(plot_data[[paste(s,db,sep='_')]])),numeric(1)))
 go_panel <- go_panel+patchwork::plot_annotation(title='A  Gene Ontology')
 kegg_panel <- panels[['KEGG']]+labs(title='B  KEGG pathways')
 combined <- patchwork::wrap_plots(list(go_panel,kegg_panel),ncol=2,widths=c(1,1),guides='collect')
 H <- sum(vapply(c('BP','CC','MF'),function(db) max(3,1.8+.55*nrow(plot_data[[paste(s,db,sep='_')]])),numeric(1)))
 save_plot(combined,paste0(s,'_GO_KEGG_combined'),14,max(9,H))
}

message('[7/7] Reproducibility records')
writeLines(c('ORA of fixed 109 Meta-AD genes (15 UP, 94 DOWN).','Background: 14,533 eligible meta-analysis genes; unique protein-coding HGNC-to-Entrez mapping.','GOALL annotations (ancestor propagation); KEGG human pathways from KEGG REST.','Effective universe: background genes annotated in each database/ontology before size filtering.','Hypergeometric upper-tail test; term size 10-500 within effective universe.','BH separately for each set x ontology/database, including zero-hit size-eligible terms.','FDR < 0.05. No nominal-only terms displayed.','Gene ratio = hits / annotated query genes. Fold enrichment = (hits/query)/(term size/background).','GO Wang similarity reduction >= 0.7 for display only; best FDR retained first.','All input genes, mapping failures and tested terms are audited.','No GSEA, Reactome, PPI or changes to signature.','Reference: https://github.com/GuangchuangYu/enrichment4GTEx_clusterProfiler','Reference: https://doi.org/10.1016/j.xinn.2021.100141','This script implements the ORA model explicitly rather than calling clusterProfiler wrappers; full test-family behavior is controlled.'),file.path(repdir,'Analysis_rules.txt'))
writeLines(capture.output(sessionInfo()),file.path(repdir,'sessionInfo.txt'))
write_csv(data.frame(Package=c(cran,bioc),Version=vapply(c(cran,bioc),function(p) as.character(packageVersion(p)),character(1))),file.path(repdir,'Package_versions.csv'))
print(summary_table,row.names=FALSE)
cat('\nCompleted. Results: ',out,'\n',sep='')
