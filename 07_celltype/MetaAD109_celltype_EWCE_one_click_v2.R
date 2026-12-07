# Meta-AD cell-type specificity | GSE268609 | HA reference
# R / Seurat v5; explicit EWCE-style random gene-set test (not EWCE package).
# Three independent figures; original RDS and signature are never overwritten.
options(stringsAsFactors=FALSE, timeout=1200)
base_dir <- 'D:/My Desktop/drug/6.celltype'
required <- c('hgnc_complete_set.txt','meta_all_genes.csv','signature_candidates.csv')
if (!all(file.exists(file.path(base_dir,required)))) {
  base_dir <- 'D:/My Desktop/drug/5.function'
}
stopifnot(all(file.exists(file.path(base_dir,required))))
seurat_dir <- 'D:/My Desktop/KCC2.singlecell/1.analysis/2Seurat'
rds_file <- file.path(seurat_dir,'GSE268609_seurat_object.rds')
clinical_file <- file.path(seurat_dir,'GSE268609_39sample_clinical_matched.csv')
stopifnot(file.exists(rds_file),file.exists(clinical_file))
out <- file.path(base_dir,'MetaAD_celltype_analysis',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
for (d in c(out,file.path(out,'Tables'),file.path(out,'Figures'))) dir.create(d,recursive=TRUE,showWarnings=FALSE)
Tdir <- file.path(out,'Tables'); Fdir <- file.path(out,'Figures')
for (p in c('SeuratObject','Matrix','data.table','ggplot2')) if (!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
# Seurat is required to deserialize the full original object reliably.
if (!requireNamespace('Seurat',quietly=TRUE)) install.packages('Seurat',repos='https://cloud.r-project.org')
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(ggplot2)})
write_tab <- function(x,n) fwrite(x,file.path(Tdir,n),na='NA')
write_mat <- function(x,n) write_tab(data.frame(HGNC_ID=rownames(x),x,check.names=FALSE),n)
cts <- c('CA_neurons','CA2-4_neurons','mGC','GABA_neurons','Neuroblast','Astrocytes','Microglia','OPCs','mOli','Endothelial','Ependymal')
labels <- setNames(c('CA neurons','CA2–4 neurons','mGC','GABA neurons','Neuroblast','Astrocytes','Microglia','OPCs','mOli','Endothelial','Ependymal'),cts)
expected_cells <- setNames(c(2399,1165,6703,1956,591,6980,3606,2802,12042,527,377),cts)
expected_samples <- setNames(c(9,8,9,9,6,9,9,9,9,6,5),cts)
ha_ids <- c('5','6','7','8','23','27','29','31','36')
vesicle <- c('ATP6V1A','NAPB','NECAP1','PPP3R1','RAB3B','SH3GL2','SLC17A6','SNAP25','SV2B','SYT1','SYT4')
B <- 10000L; threshold <- 5; set.seed(123)
message('[1/7] Validate input tables and original signature')
sig <- fread(file.path(base_dir,'signature_candidates.csv'),data.table=FALSE)
bg <- fread(file.path(base_dir,'meta_all_genes.csv'),data.table=FALSE)
hgnc <- fread(file.path(base_dir,'hgnc_complete_set.txt'),data.table=FALSE)
cl <- fread(clinical_file,data.table=FALSE)
cols <- c('HGNC_ID','gene_symbol','Meta_log2FC')
stopifnot(all(cols %in% names(sig)),all(cols %in% names(bg)),nrow(sig)==109L,nrow(bg)==14533L,
          !anyNA(sig$HGNC_ID),!anyNA(bg$HGNC_ID),!anyDuplicated(sig$HGNC_ID),!anyDuplicated(bg$HGNC_ID),
          !anyDuplicated(sig$gene_symbol),all(is.finite(bg$Meta_log2FC)),all(is.finite(sig$Meta_log2FC)),
          sum(sig$Meta_log2FC>0)==15L,sum(sig$Meta_log2FC<0)==94L,all(sig$HGNC_ID %in% bg$HGNC_ID),
          all(vesicle %in% sig$gene_symbol))
stopifnot(isTRUE(all.equal(sig$Meta_log2FC,bg$Meta_log2FC[match(sig$HGNC_ID,bg$HGNC_ID)],tolerance=1e-7)))
sig$Direction <- ifelse(sig$Meta_log2FC>0,'UP','DOWN')
stopifnot(all(sig$Direction[match(vesicle,sig$gene_symbol)]=='DOWN'))
stopifnot(all(c('hgnc_id','symbol','ensembl_gene_id','locus_group') %in% names(hgnc)),
          all(c('orig.ident','Group_RDS','n_nuclei') %in% names(cl)),nrow(cl)==39L,!anyDuplicated(cl$orig.ident))
cl$orig.ident <- as.character(cl$orig.ident)
stopifnot(setequal(cl$orig.ident[cl$Group_RDS=='HA'],ha_ids))
message('[2/7] Read Seurat object and validate reference cell selection')
obj <- readRDS(rds_file)
stopifnot(inherits(obj,'Seurat'),'RNA' %in% Assays(obj),inherits(obj[['RNA']],'Assay5'))
md <- obj@meta.data
stopifnot(all(c('orig.ident','Group','Cluster') %in% names(md)),identical(rownames(md),colnames(obj)),nrow(md)==153530L)
md$orig.ident <- as.character(md$orig.ident); md$Group <- as.character(md$Group); md$Cluster <- as.character(md$Cluster)
stopifnot(!anyNA(md[,c('orig.ident','Group','Cluster')]),setequal(md$orig.ident,cl$orig.ident))
si <- unique(md[,c('orig.ident','Group')]); stopifnot(nrow(si)==39L,!anyDuplicated(si$orig.ident))
ix <- match(si$orig.ident,cl$orig.ident)
stopifnot(all(si$Group==cl$Group_RDS[ix]),all(as.integer(table(md$orig.ident)[si$orig.ident])==cl$n_nuclei[ix]))
ha <- md[md$Group=='HA',,drop=FALSE]; stopifnot(nrow(ha)==39571L,setequal(ha$orig.ident,ha_ids))
cov <- table(factor(ha$orig.ident,levels=ha_ids),factor(ha$Cluster,levels=sort(unique(md$Cluster))))
valid <- cov>=20L
eligible <- colnames(cov)[colSums(valid)>=5L]
stopifnot(setequal(eligible,cts))
keep <- ha$Cluster %in% cts & cov[cbind(match(ha$orig.ident,rownames(cov)),match(ha$Cluster,colnames(cov)))]>=20L
ref <- ha[keep,,drop=FALSE]
stopifnot(nrow(ref)==39148L,all(as.integer(table(factor(ref$Cluster,levels=cts)))==expected_cells))
ref_cov <- table(factor(ref$orig.ident,levels=ha_ids),factor(ref$Cluster,levels=cts))
stopifnot(all(colSums(ref_cov>0)==expected_samples))
write_tab(data.frame(Sample=rownames(cov),as.matrix(cov),check.names=FALSE),'HA_all_sample_celltype_counts.csv')
write_tab(data.frame(Sample=rownames(ref_cov),as.matrix(ref_cov),check.names=FALSE),'HA_eligible_sample_celltype_counts.csv')
write_tab(data.frame(Celltype=cts,N_nuclei=as.integer(colSums(ref_cov)),N_samples=as.integer(colSums(ref_cov>0))),'Reference_celltype_summary.csv')
stopifnot(identical(grep('^counts($|\\.)',Layers(obj[['RNA']]),value=TRUE),'counts'))
counts <- LayerData(obj[['RNA']],layer='counts')
stopifnot(inherits(counts,'dgCMatrix'),identical(dim(counts),c(36601L,153530L)),!anyDuplicated(rownames(counts)),!anyDuplicated(colnames(counts)),all(rownames(ref) %in% colnames(counts)))
# Release the other large assay/layers; counts remains referenced without dense conversion.
rm(obj,md,ha); invisible(gc())
message('[3/7] Reproduce unique Ensembl-to-HGNC mapping')
# Match the inspection script exactly: remove ambiguous keys and duplicate HGNC mappings.
a <- hgnc[!is.na(hgnc$locus_group)&hgnc$locus_group=='protein-coding gene',c('hgnc_id','symbol','ensembl_gene_id','entrez_id'),drop=FALSE]
a$ensembl_gene_id <- as.character(a$ensembl_gene_id)
a <- unique(a[!is.na(a$ensembl_gene_id)&nzchar(a$ensembl_gene_id),,drop=FALSE])
amb <- duplicated(a$ensembl_gene_id)|duplicated(a$ensembl_gene_id,fromLast=TRUE)
a <- a[!amb,,drop=FALSE]
f <- rownames(counts); clean <- sub('\\.[0-9]+$','',f)
stopifnot(mean(grepl('^ENSG[0-9]+$',clean))>0.8)
i <- match(clean,a$ensembl_gene_id)
mp <- data.frame(RNA_feature=f,HGNC_ID=a$hgnc_id[i])
mp <- mp[!is.na(mp$HGNC_ID)&nzchar(mp$HGNC_ID),,drop=FALSE]
mp <- mp[!(duplicated(mp$HGNC_ID)|duplicated(mp$HGNC_ID,fromLast=TRUE)),,drop=FALSE]
bg$RNA_feature <- mp$RNA_feature[match(bg$HGNC_ID,mp$HGNC_ID)]
stopifnot(sum(!is.na(bg$RNA_feature))==14527L)
write_tab(bg[,c(cols,'RNA_feature')],'Background_mapping_audit.csv')
# If inspection files exist, verify exact mapping against earlier audit, not just totals.
audit <- file.path(base_dir,'00_input_check','13_Background_mapping_audit.csv')
if (file.exists(audit)) {
  old <- fread(audit, data.table=FALSE, na.strings=c('', 'NA'))
  stopifnot(all(c('HGNC_ID','RNA_feature') %in% names(old)),
            !anyNA(old$HGNC_ID), !anyDuplicated(old$HGNC_ID),
            setequal(bg$HGNC_ID, old$HGNC_ID))
  k <- match(bg$HGNC_ID, old$HGNC_ID)
  normalize_feature <- function(x) {
    x <- trimws(as.character(x))
    x[is.na(x) | x %in% c('', 'NA')] <- NA_character_
    x
  }
  current <- normalize_feature(bg$RNA_feature)
  previous <- normalize_feature(old$RNA_feature[k])
  same <- (is.na(current) & is.na(previous)) |
          (!is.na(current) & !is.na(previous) & current == previous)
  diff <- data.frame(HGNC_ID=bg$HGNC_ID[!same],
                     gene_symbol=bg$gene_symbol[!same],
                     Current_RNA_feature=current[!same],
                     Previous_RNA_feature=previous[!same])
  write_tab(diff, 'Background_mapping_differences.csv')
  if (nrow(diff)>0L) {
    print(diff, row.names=FALSE)
    stop('True mapping differences: ', nrow(diff),
         '. See Background_mapping_differences.csv; analysis stopped.')
  }
  message('Mapping audit passed: all 14533 HGNC IDs agree after missing-value normalization.')
}
map <- bg[!is.na(bg$RNA_feature),c(cols,'RNA_feature'),drop=FALSE]
stopifnot(all(sig$HGNC_ID %in% map$HGNC_ID))
features <- map$RNA_feature; ids <- map$HGNC_ID
message('[4/7] Aggregate raw counts by HA sample and cell type (sparse blocks)')
# Denominator: total raw RNA counts across ALL 36,601 genes, not signature/background only.
# Pooled detection is used for filtering. CPM and dot detection are equally weighted over eligible samples.
empty <- function() matrix(0,nrow=length(ids),ncol=length(cts),dimnames=list(ids,cts))
mean_cpm <- pooled_n <- balanced_det <- empty()
lib_records <- list(); k <- 0L
for (ct in cts) {
  samples <- rownames(ref_cov)[ref_cov[,ct]>0]
  for (s in samples) {
    cells <- rownames(ref)[ref$Cluster==ct & ref$orig.ident==s]
    stopifnot(length(cells)>=20L)
    jj <- match(cells,colnames(counts)); stopifnot(!anyNA(jj))
    block <- counts[,jj,drop=FALSE]
    stopifnot(all(is.finite(block@x)),all(block@x>=0),all(abs(block@x-round(block@x))<1e-8))
    lib <- sum(block@x); stopifnot(is.finite(lib),lib>0)
    sub <- block[features,,drop=FALSE]
    n <- as.numeric(Matrix::rowSums(sub>0))
    mean_cpm[,ct] <- mean_cpm[,ct]+as.numeric(Matrix::rowSums(sub))/lib*1e6/length(samples)
    pooled_n[,ct] <- pooled_n[,ct]+n
    balanced_det[,ct] <- balanced_det[,ct]+100*n/length(cells)/length(samples)
    k <- k+1L; lib_records[[k]] <- data.frame(Sample=s,Celltype=ct,N_nuclei=length(cells),Library_total=lib)
    rm(block,sub); invisible(gc(FALSE))
  }
  message('  ',ct,': ',length(samples),' samples')
}
write_tab(rbindlist(lib_records),'Sample_celltype_library_sizes.csv')
rm(counts); invisible(gc())
pooled_det <- sweep(pooled_n,2,expected_cells[cts],'/')*100
stopifnot(all(is.finite(mean_cpm)),all(mean_cpm>=0),all(pooled_det>=0 & pooled_det<=100+1e-8))
expressed <- rowSums(pooled_n)>0
stopifnot(sum(expressed)==14524L,all(sig$HGNC_ID %in% ids[expressed]),all(rowSums(mean_cpm)[expressed]>0))
# Recheck previous global detection counts, if available.
audit2 <- file.path(base_dir,'00_input_check','16_Background_HA_detection.csv')
if(file.exists(audit2)) {
  old <- fread(audit2,data.table=FALSE); i <- match(features,old$RNA_feature)
  stopifnot(!anyNA(i),all(rowSums(pooled_n)==old$Detected_nuclei[i]))
}
max_det <- apply(pooled_det,1,max)
pass <- expressed & max_det>=threshold
qc <- data.frame(HGNC_ID=ids,gene_symbol=map$gene_symbol,RNA_feature=features,Detected_nuclei=rowSums(pooled_n),Max_celltype_detection_percent=max_det,Expressed=expressed,Pass_1pct=expressed & max_det>=1,Pass_5pct=pass,Pass_10pct=expressed & max_det>=10)
write_tab(qc,'Background_detection_filter_audit.csv')
sig_qc <- merge(sig[,c(cols,'Direction')],qc,by=c('HGNC_ID','gene_symbol'),all.x=TRUE,sort=FALSE)
stopifnot(nrow(sig_qc)==109L,all(sig_qc$Expressed))
write_tab(sig_qc,'Meta109_detection_filter_audit.csv')
sets0 <- list(ALL=sig$HGNC_ID,UP=sig$HGNC_ID[sig$Direction=='UP'],DOWN=sig$HGNC_ID[sig$Direction=='DOWN'])
coverage <- do.call(rbind,lapply(c(0,1,5,10),function(t){
  ok <- ids[expressed & max_det>=t]
  data.frame(Threshold_percent=t,Background=length(ok),ALL=sum(sets0$ALL %in% ok),UP=sum(sets0$UP %in% ok),DOWN=sum(sets0$DOWN %in% ok))
}))
write_tab(coverage,'Detection_threshold_summary.csv'); print(coverage)
write_tab(qc[!qc$Pass_5pct,,drop=FALSE],'Background_excluded_at_5pct.csv')
write_tab(sig_qc[!sig_qc$Pass_5pct,,drop=FALSE],'Meta109_excluded_at_5pct.csv')
write_mat(mean_cpm,'Sample_balanced_mean_CPM.csv'); write_mat(pooled_det,'Pooled_detection_percent.csv'); write_mat(balanced_det,'Sample_balanced_detection_percent.csv')
# Specificity computed across ALL 11 cell types; never zero individual cells/types for failing 5%.
S <- sweep(mean_cpm[expressed,,drop=FALSE],1,rowSums(mean_cpm)[expressed],'/')
stopifnot(all(is.finite(S)),max(abs(rowSums(S)-1))<1e-10)
write_mat(S,'Expression_specificity_all_expressed.csv')
U <- ids[pass]; S5 <- S[U,,drop=FALSE]
sets <- lapply(sets0,intersect,y=U)
stopifnot(length(U)>length(sets$ALL),all(lengths(sets)>0L),all(sets$ALL %in% U),length(sets$UP)+length(sets$DOWN)==length(sets$ALL))
message('[5/7] EWCE-style enrichment: 10,000 random lists per gene set')
# Skene & Grant (2016): sum of gene specificity compared with equal-size lists.
# Mean rather than sum is used here; equivalent for a fixed list size.
# Random lists drawn without replacement within each replicate; query genes are in the universe.
# One-sided empirical P with +1 correction. All 33 primary P values form one BH family.
# This is a transparent custom implementation, not a call to EWCE::bootstrap_enrichment_test.
run_test <- function(Smat, hits, matched=FALSE) {
  stopifnot(all(hits %in% rownames(Smat)))
  n <- length(hits); pos <- match(hits,rownames(Smat)); obs <- colMeans(Smat[pos,,drop=FALSE])
  N <- nrow(Smat); null <- matrix(NA_real_,B,ncol(Smat),dimnames=list(NULL,colnames(Smat)))
  if(matched) {
    # Ten equal-frequency expression strata; rank with deterministic tie handling.
    abundance <- rowMeans(mean_cpm[rownames(Smat),,drop=FALSE])
    strata <- pmin(10L,ceiling(rank(abundance,ties.method='first')/N*10))
    pools <- split(seq_len(N),strata); need <- table(strata[pos])
    draw <- function() unlist(lapply(names(need),function(z){p <- pools[[z]]; p[sample.int(length(p),as.integer(need[[z]]))]}),use.names=FALSE)
  } else draw <- function() sample.int(N,n,replace=FALSE)
  for (b in seq_len(B)) null[b,] <- colMeans(Smat[draw(),,drop=FALSE])
  mu <- colMeans(null); sd0 <- apply(null,2,sd)
  p <- (1+colSums(sweep(null,2,obs,'-')>=0))/(B+1)
  data <- data.frame(Celltype=colnames(Smat),N_hits=n,N_background=N,Observed_specificity=as.numeric(obs),Expected_specificity=as.numeric(mu),Fold_enrichment=ifelse(mu>0,obs/mu,NA_real_),Z_score=ifelse(sd0>0,(obs-mu)/sd0,NA_real_),Empirical_P=as.numeric(p))
  list(data=data,null=null)
}
run_family <- function(matched=FALSE) {
  results <- lapply(names(sets),function(nm){x <- run_test(S5,sets[[nm]],matched); x$data$Gene_set <- nm; x})
  tab <- as.data.frame(rbindlist(lapply(results,`[[`,'data')))
  stopifnot(nrow(tab)==33L,all(is.finite(tab$Empirical_P)))
  tab$FDR <- p.adjust(tab$Empirical_P,'BH'); tab$Significant <- tab$FDR<0.05 & tab$Fold_enrichment>1
  names(results) <- names(sets); list(table=tab,null=lapply(results,`[[`,'null'))
}
set.seed(123); primary <- run_family(FALSE)
set.seed(124); sensitivity <- run_family(TRUE)
write_tab(primary$table,'EWCE_primary_33_tests.csv'); write_tab(sensitivity$table,'EWCE_expression_matched_sensitivity_33_tests.csv')
write_tab(primary$table[primary$table$Significant,,drop=FALSE],'EWCE_primary_significant.csv')
write_tab(data.frame(Gene_set=rep(names(sets),lengths(sets)),HGNC_ID=unlist(sets,use.names=FALSE)),'EWCE_effective_query_sets.csv')
saveRDS(list(primary=primary,null_expression_matched=sensitivity,seed_primary=123L,seed_matched=124L),file.path(out,'EWCE_null_distributions.rds'))
print(primary$table[order(primary$table$FDR),],row.names=FALSE)
message('[6/7] Draw exactly three independent figures')
# Font is configurable; use Arial on Windows, otherwise sans.
font <- if (.Platform$OS.type=='windows') 'Arial' else 'sans'
base_theme <- theme_classic(base_size=10,base_family=font)+theme(axis.text=element_text(colour='black'),axis.title=element_text(colour='black'),plot.margin=margin(7,10,9,7),legend.title=element_text(size=9),legend.text=element_text(size=8))
export <- function(p,name,w,h) {
  if(!capabilities('cairo')) stop('Cairo is required for vector PDF export.')
  ggsave(file.path(Fdir,paste0(name,'.pdf')),p,device=grDevices::cairo_pdf,width=w,height=h,units='mm',bg='white',limitsize=FALSE)
  ggsave(file.path(Fdir,paste0(name,'.png')),p,width=w,height=h,units='mm',dpi=600,bg='white',limitsize=FALSE)
}
# A: 109 rows retained; grey rows failed the 5% rule. Ordering fixed by pooled Meta-AD effect.
ord <- order(sig$Meta_log2FC<0,-abs(sig$Meta_log2FC),sig$gene_symbol)
s <- sig[ord,,drop=FALSE]
H <- S[s$HGNC_ID,cts,drop=FALSE]
passed <- s$HGNC_ID %in% U
H[!passed,] <- NA_real_
rownames(H) <- s$gene_symbol
write_tab(data.frame(HGNC_ID=s$HGNC_ID,Gene=s$gene_symbol,Direction=s$Direction,Pass_5pct=passed,H,check.names=FALSE),'Figure_A_specificity_matrix.csv')
h <- as.data.frame(as.table(H),stringsAsFactors=FALSE); names(h) <- c('Gene','Celltype','Specificity')
h$Gene <- factor(h$Gene,levels=rev(s$gene_symbol)); h$Celltype <- factor(h$Celltype,levels=cts)
pA <- ggplot(h,aes(Celltype,Gene,fill=Specificity))+geom_tile(colour='white',linewidth=0.07)+
  geom_hline(yintercept=94.5,linewidth=.5)+
  scale_fill_gradient(low='#FFF8EC',high='#973C16',limits=c(0,1),na.value='#D5D5D5',name='Expression\nspecificity')+
  scale_x_discrete(labels=labels,position='top',expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
  labs(x=NULL,y=NULL,caption=sprintf('15 UP / 94 DOWN; %d/109 pass detection filter. Grey: below 5%% in every cell type.',sum(passed)))+
  base_theme+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(size=5.8),axis.text.x=element_text(angle=55,hjust=0,vjust=0,size=8),legend.position='right',plot.caption=element_text(size=7,hjust=0))
export(pA,'Figure_A_Meta109_celltype_specificity',180,250)
# B: all 33 tests; color = log2 fold enrichment (legend shows fold), size = -log10(FDR).
e <- primary$table
stopifnot(all(is.finite(e$Fold_enrichment)),all(e$Fold_enrichment>0))
e$Celltype <- factor(e$Celltype,levels=rev(cts)); e$Gene_set <- factor(e$Gene_set,levels=c('ALL','UP','DOWN'))
e$Log2_FE <- log2(e$Fold_enrichment); e$NegLogFDR <- -log10(e$FDR)
lim <- max(1,abs(e$Log2_FE)); set_labs <- setNames(sprintf('%s\n(n = %d)',names(sets),lengths(sets)),names(sets))
pB <- ggplot(e,aes(Gene_set,Celltype))+geom_point(aes(size=NegLogFDR,colour=Log2_FE))+
  geom_text(data=e[e$Significant,,drop=FALSE],label='*',size=3,colour='black',vjust=-1.1)+
  scale_colour_gradient2(low='#2166AC',mid='#F5F5F5',high='#B2182B',midpoint=0,limits=c(-lim,lim),name='Fold enrichment',breaks=c(-1,0,1),labels=c('0.5','1','2'))+
  scale_size_continuous(range=c(2,7),name=expression(-log[10](FDR)))+
  scale_x_discrete(labels=set_labs,position='top')+scale_y_discrete(labels=labels)+
  labs(x=NULL,y=NULL,caption='* FDR < 0.05, one-sided enrichment; BH across all 33 tests.')+
  base_theme+theme(panel.grid.major=element_line(colour='#E9E9E9',linewidth=.3),axis.ticks=element_blank(),axis.line=element_blank(),plot.caption=element_text(size=8,hjust=0))
export(pB,'Figure_B_EWCE_ALL_UP_DOWN',150,125)
# C: all 11 genes, irrespective of filtering; sample-balanced CPM and sample-balanced detection.
vid <- sig$HGNC_ID[match(vesicle,sig$gene_symbol)]
v <- expand.grid(Gene=vesicle,Celltype=cts,stringsAsFactors=FALSE)
ri <- match(sig$HGNC_ID[match(v$Gene,sig$gene_symbol)],rownames(mean_cpm)); ci <- match(v$Celltype,cts)
v$Mean_CPM <- mean_cpm[cbind(ri,ci)]; v$Detection_percent <- balanced_det[cbind(ri,ci)]
v$Pooled_detection_percent <- pooled_det[cbind(ri,ci)]; v$Pass_5pct <- sig$HGNC_ID[match(v$Gene,sig$gene_symbol)] %in% U
write_tab(v,'Figure_C_vesicle11_dotplot_values.csv')
v$Gene <- factor(v$Gene,levels=vesicle); v$Celltype <- factor(v$Celltype,levels=rev(cts))
pC <- ggplot(v,aes(Gene,Celltype))+geom_point(aes(size=Detection_percent,colour=log1p(Mean_CPM)))+
  scale_size_area(max_size=6,limits=c(0,100),breaks=c(0,25,50,75,100),name='Detected nuclei (%)')+
  scale_colour_gradient(low='#E0EAF3',high='#184D80',name='log(1 + CPM)')+
  scale_y_discrete(labels=labels)+labs(x=NULL,y=NULL)+base_theme+
  theme(axis.text.x=element_text(angle=55,hjust=1,vjust=1,size=8),axis.line=element_blank(),axis.ticks=element_blank(),panel.grid.major=element_line(colour='#EEEEEE',linewidth=.3))
export(pC,'Figure_C_vesicle11_dotplot',180,125)
message('[7/7] Save reproducibility records')
writeLines(c('Reference: GSE268609; HA only; 9 sample identifiers; 11 original cell types; 39148 nuclei.',
 'Inclusion: >=20 nuclei per sample-cell-type; >=5 eligible HA samples per cell type.',
 'Original signature: 109 (15 UP,94 DOWN); original meta background: 14533; 14527 mapped; 14524 detected before filter.',
 'Primary expression filter: pooled detection >=5% in at least one eligible cell type; identical for queries and background.',
 'Sensitivity coverage: any detection, >=1%, >=5%, >=10%; no alternative threshold is selected by enrichment results.',
 'Expression: raw counts summed per sample-cell-type; CPM denominator all RNA features; equal mean across eligible samples.',
 'Specificity: linear mean CPM divided by sum across 11 cell types.',
 'Primary enrichment: custom EWCE-style mean specificity, 10000 equal-size random sets, without replacement within each draw, from filtered universe including hits; seed 123.',
 'One-sided empirical P=(1+number of null scores >= observed)/(10001); BH across 33 tests.',
 'Sensitivity: same 5% filter, random sets matched in ten equal-frequency mean-expression strata, seed 124; separate BH across 33 tests.',
 'Heatmap keeps 109 rows; excluded rows grey. DotPlot keeps all 11 genes; size is equal-sample mean detection and color is natural log(1+mean CPM).',
 'No direct EWCE package function invoked. No disease differential expression, no cell proportion analysis, no gene reselection.',
 'Cell-type specificity does not identify the causal cellular source of bulk AD differences.'),file.path(out,'Analysis_rules.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_tab(data.frame(File=required,MD5=unname(tools::md5sum(file.path(base_dir,required)))),'Meta_input_checksums.csv')
cat('\nCompleted. Output:',out,'\n'); print(coverage); cat('\nPrimary significant tests:\n'); print(primary$table[primary$table$Significant,,drop=FALSE]); cat('\nThree independent figures exported.\n')
