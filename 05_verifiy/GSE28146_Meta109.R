# GSE28146: fixed Meta-AD signature cross-cohort assessment
# Primary: all AD stages vs Control; sensitivity: Moderate/Severe vs Control.
# Run with source() in RStudio. No GSEA; no reselection of signature.
options(timeout=1800, stringsAsFactors=FALSE)
base_dir <- 'D:/My Desktop/drug/4.verifiy'
root <- file.path(base_dir,'GSE28146_analysis')
stopifnot(dir.exists(base_dir))
dir.create(root,recursive=TRUE,showWarnings=FALSE)
out <- file.path(root, paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(dir.create(out))
dirs <- setNames(file.path(out,c('01_data','02_QC','03_DE','04_Meta109_comparison')),c('data','qc','de','cmp'))
for(d in dirs) dir.create(d)
write_csv <- function(x,d,n) data.table::fwrite(x,file.path(d,n),na='NA')
clinical_file <- file.path(base_dir,'GSE28146.xlsx')
matrix_file <- file.path(base_dir,'GSE28146_series_matrix.txt')
signature_file <- file.path(base_dir,'signature_candidates.csv')
stopifnot(all(file.exists(c(clinical_file,matrix_file,signature_file))))
if(!requireNamespace('BiocManager',quietly=TRUE)) install.packages('BiocManager',repos='https://cloud.r-project.org')
pkgs <- c('readxl','data.table','limma','AnnotationDbi','hgu133plus2.db','ggplot2')
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) BiocManager::install(missing,ask=FALSE,update=FALSE)
stopifnot(all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)))
suppressPackageStartupMessages({library(limma);library(ggplot2)})
message('[1/8] Validate clinical and signature files')
clinical <- as.data.frame(readxl::read_excel(clinical_file,sheet='Sheet1'))
stopifnot(ncol(clinical)==7L,nrow(clinical)==30L)
names(clinical) <- c('Sample_title','GSM','Tissue','Organism','Sex','Age','Stage')
clinical$GSM <- trimws(clinical$GSM)
clinical$Sex <- factor(trimws(sub('^sex:\\s*','',clinical$Sex,ignore.case=TRUE)),levels=c('Female','Male'))
clinical$Age <- as.numeric(sub('^age:\\s*([0-9]+) years old$','\\1',trimws(clinical$Age),ignore.case=TRUE))
clinical$Stage <- trimws(sub('^disease status:\\s*','',clinical$Stage,ignore.case=TRUE))
stopifnot(!anyNA(clinical[,c('GSM','Sex','Age','Stage')]),!anyDuplicated(clinical$GSM),setequal(clinical$GSM,paste0('GSM',697308:697337)),all(clinical$Stage %in% c('Control','Incipient','Moderate','Severe')))
stopifnot(identical(as.integer(table(factor(clinical$Stage,levels=c('Control','Incipient','Moderate','Severe')))),c(8L,7L,8L,7L)))
clinical$Group <- factor(ifelse(clinical$Stage=='Control','Control','AD'),levels=c('Control','AD'))
meta <- data.table::fread(signature_file,data.table=FALSE)
cols <- c('GSE278723_log2FC','GSE173955_log2FC','GSE48350_log2FC','GSE5281_log2FC','Meta_log2FC')
stopifnot(all(c('HGNC_ID','gene_symbol',cols) %in% names(meta)),nrow(meta)==109L,!anyDuplicated(meta$HGNC_ID),!anyDuplicated(meta$gene_symbol),all(is.finite(as.matrix(meta[,cols]))),sum(meta$Meta_log2FC>0)==15L,sum(meta$Meta_log2FC<0)==94L,all(abs(meta$Meta_log2FC)>=0.58))
file.copy(signature_file,file.path(dirs['data'],'original_Meta109_signature.csv'))
message('[2/8] Read author-processed MAS5 matrix')
lines <- readLines(matrix_file,warn=FALSE)
start <- grep('^!series_matrix_table_begin',lines); end <- grep('^!series_matrix_table_end',lines)
if(length(start)||length(end)) {stopifnot(length(start)==1L,length(end)==1L,start<end);lines <- lines[seq.int(start+1L,end-1L)]}
lines <- lines[nzchar(trimws(lines))]
tab <- data.table::fread(text=paste(lines,collapse='\n'),sep='\t',header=TRUE,data.table=FALSE,check.names=FALSE)
stopifnot(names(tab)[1]=='ID_REF',ncol(tab)==31L,!anyDuplicated(tab$ID_REF),!anyDuplicated(names(tab)),setequal(names(tab)[-1],clinical$GSM))
expr <- as.matrix(tab[,-1]); storage.mode(expr) <- 'double'; rownames(expr) <- tab$ID_REF
clinical <- clinical[match(colnames(expr),clinical$GSM),,drop=FALSE]; rownames(clinical) <- clinical$GSM
stopifnot(identical(colnames(expr),clinical$GSM))
write_csv(clinical,dirs['data'],'Clinical_metadata.csv')
print(table(clinical$Stage,clinical$Sex))
write_csv(data.frame(Probes=nrow(expr),Samples=ncol(expr),Nonfinite=sum(!is.finite(expr)),Zero=sum(expr==0,na.rm=TRUE),Negative=sum(expr<0,na.rm=TRUE),Min=min(expr,na.rm=TRUE),Median=median(expr,na.rm=TRUE),Max=max(expr,na.rm=TRUE)),dirs['qc'],'Input_expression_summary.csv')
if(any(!is.finite(expr))||any(expr<=0)) stop('Nonpositive or nonfinite MAS5 values detected. Inspect Input_expression_summary.csv before choosing a transformation.')
if(stats::quantile(expr,.99)<50) stop('Unexpected expression scale for unlogged MAS5. Inspect input before log2 transformation.')
logexpr <- log2(expr)
message('[3/8] Locate HGNC annotation')
hgnc_file <- file.path(base_dir,'hgnc_complete_set.txt')
required <- c('hgnc_id','symbol','entrez_id','locus_group')
valid <- function(p) file.exists(p)&&isTRUE(file.info(p)$size>1e6)&&all(required %in% tryCatch(names(data.table::fread(p,nrows=0)),error=function(e) character()))
origin <- 'Existing local file; original snapshot not independently verified'
if(!valid(hgnc_file)) {
 old <- file.path(dirname(base_dir),'3.Signature_integration')
 candidates <- if(dir.exists(old)) list.files(old,pattern='^hgnc_complete_set\\.(txt|tsv|csv)$',recursive=TRUE,full.names=TRUE,ignore.case=TRUE) else character()
 candidates <- candidates[vapply(candidates,valid,logical(1))]
 if(length(candidates)) {if(length(unique(tools::md5sum(candidates)))>1L) stop('Multiple HGNC versions found; copy the original to base_dir/hgnc_complete_set.txt');hgnc_file <- candidates[1];origin <- 'Previous integration directory'}
}
if(!valid(hgnc_file)) {
 hgnc_file <- file.path(base_dir,'hgnc_complete_set.txt')
 url <- 'https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt'
 tmp <- tempfile(); download.file(url,tmp,mode='wb');stopifnot(valid(tmp),file.copy(tmp,hgnc_file,overwrite=TRUE));unlink(tmp)
 origin <- 'New HGNC download; may differ from October 2026 snapshot'
 writeLines(c(origin,url,format(Sys.time(),tz='UTC',usetz=TRUE)),paste0(hgnc_file,'.download_info.txt'))
}
hgnc <- data.table::fread(hgnc_file,data.table=FALSE,colClasses=c(entrez_id='character'))
write_csv(data.frame(File=hgnc_file,Origin=origin,MD5=unname(tools::md5sum(hgnc_file))),dirs['data'],'HGNC_provenance.csv')
file.copy(hgnc_file,file.path(dirs['data'],'HGNC_snapshot.txt'))
write_csv(data.frame(HGNC_ID=meta$HGNC_ID,Original_symbol=meta$gene_symbol,Current_symbol=hgnc$symbol[match(meta$HGNC_ID,hgnc$hgnc_id)]),dirs['data'],'Meta109_HGNC_audit.csv')
message('[4/8] GPL570 annotation and gene-level averaging')
# Conservative mapping: uniquely assigned Entrez ID only; no symbol rescue.
# Reject ambiguous assignments BEFORE protein-coding restriction.
probes <- rownames(logexpr)
db <- hgu133plus2.db::hgu133plus2.db
keys <- intersect(probes[!grepl('^AFFX',probes,ignore.case=TRUE)],AnnotationDbi::keys(db,keytype='PROBEID'))
a <- AnnotationDbi::select(db,keys=keys,keytype='PROBEID',columns=c('ENTREZID','SYMBOL'))
write_csv(a,dirs['data'],'Probe_annotation_raw.csv')
pairs <- unique(a[!is.na(a$ENTREZID)&nzchar(a$ENTREZID),c('PROBEID','ENTREZID')])
amb <- unique(pairs$PROBEID[duplicated(pairs$PROBEID)])
pairs <- pairs[!pairs$PROBEID %in% amb,,drop=FALSE]
h <- unique(hgnc[!is.na(hgnc$entrez_id)&nzchar(hgnc$entrez_id)&!is.na(hgnc$hgnc_id)&nzchar(hgnc$hgnc_id),required])
amb_entrez <- unique(h$entrez_id[duplicated(h$entrez_id)])
amb_hgnc <- unique(h$hgnc_id[duplicated(h$hgnc_id)])
h <- h[!h$entrez_id %in% amb_entrez & !h$hgnc_id %in% amb_hgnc,,drop=FALSE]
j <- match(probes,pairs$PROBEID); k <- match(pairs$ENTREZID[j],h$entrez_id)
audit <- data.frame(Probe=probes,Entrez=pairs$ENTREZID[j],HGNC_ID=h$hgnc_id[k],Symbol=h$symbol[k],Locus_group=h$locus_group[k])
audit$Status <- ifelse(grepl('^AFFX',probes,ignore.case=TRUE),'Control probe',ifelse(probes %in% amb,'Ambiguous probe',ifelse(is.na(audit$Entrez),'No Entrez mapping',ifelse(is.na(audit$HGNC_ID),'No unique HGNC mapping',ifelse(is.na(audit$Locus_group)|audit$Locus_group!='protein-coding gene','Not protein coding','Retained')))))
write_csv(audit,dirs['data'],'Probe_mapping_audit.csv')
keep <- audit$Status=='Retained';stopifnot(any(keep))
gene_expr <- limma::avereps(logexpr[keep,,drop=FALSE],ID=audit$HGNC_ID[keep])
stopifnot(!anyDuplicated(rownames(gene_expr)),all(is.finite(gene_expr)),identical(colnames(gene_expr),clinical$GSM))
write_csv(data.frame(HGNC_ID=rownames(gene_expr),gene_symbol=h$symbol[match(rownames(gene_expr),h$hgnc_id)],gene_expr,check.names=FALSE),dirs['data'],'Gene_log2_expression.csv')
write_csv(as.data.frame(table(audit$Status)),dirs['data'],'Annotation_summary.csv')
saveRDS(gene_expr,file.path(dirs['data'],'Gene_log2_expression.rds'))
message('[5/8] QC (no automatic sample removal)')
pdf(file.path(dirs['qc'],'Expression_boxplots.pdf'),width=11,height=6)
boxplot(logexpr,las=2,cex.axis=.65,main='Author MAS5, log2 scale',ylab='log2 intensity');boxplot(gene_expr,las=2,cex.axis=.65,main='Gene-level expression',ylab='log2 intensity');dev.off()
pca <- prcomp(t(gene_expr),center=TRUE,scale.=FALSE);pv <- 100*pca$sdev^2/sum(pca$sdev^2)
pd <- data.frame(GSM=clinical$GSM,Stage=clinical$Stage,PC1=pca$x[,1],PC2=pca$x[,2])
write_csv(pd,dirs['qc'],'PCA_coordinates.csv')
p <- ggplot(pd,aes(PC1,PC2,colour=Stage))+geom_point(size=3)+theme_classic()+labs(x=sprintf('PC1 (%.1f%%)',pv[1]),y=sprintf('PC2 (%.1f%%)',pv[2]))
ggsave(file.path(dirs['qc'],'PCA.pdf'),p,width=6,height=5)
write.csv(cor(gene_expr,method='spearman'),file.path(dirs['qc'],'Sample_correlations.csv'))
message('[6/8] limma differential expression')
run_de <- function(use,label){
 cl <- droplevels(clinical[use,,drop=FALSE]); x <- gene_expr[,cl$GSM,drop=FALSE];cl$Age_centered <- cl$Age-mean(cl$Age)
 design <- model.matrix(~Group+Age_centered+Sex,data=cl)
 stopifnot(qr(design)$rank==ncol(design),'GroupAD' %in% colnames(design),identical(rownames(design),colnames(x)))
 write.csv(design,file.path(dirs['de'],paste0(label,'_design.csv')))
 fit <- eBayes(lmFit(x,design));r <- topTable(fit,coef='GroupAD',number=Inf,sort.by='none',adjust.method='BH')
 ids <- rownames(r); i <- match(ids,rownames(fit$coefficients));stopifnot(!anyNA(i))
 res <- data.frame(HGNC_ID=ids,gene_symbol=h$symbol[match(ids,h$hgnc_id)],log2FC=r$logFC,SE=fit$sigma[i]*fit$stdev.unscaled[i,'GroupAD'],Moderated_SE=sqrt(fit$s2.post[i])*fit$stdev.unscaled[i,'GroupAD'],AveExpr=r$AveExpr,t=r$t,P_value=r$P.Value,FDR=r$adj.P.Val)
 res$DEG <- is.finite(res$FDR)&res$FDR<.05&abs(res$log2FC)>=.58
 write_csv(res,dirs['de'],paste0(label,'_all_genes.csv'));write_csv(res[res$DEG,,drop=FALSE],dirs['de'],paste0(label,'_DEGs.csv'))
 s <- data.frame(Model=label,AD=sum(cl$Group=='AD'),Control=sum(cl$Group=='Control'),Residual_DF=nrow(design)-qr(design)$rank,Tested=nrow(res),FDR_significant=sum(res$FDR<.05,na.rm=TRUE),DEGs=sum(res$DEG),UP=sum(res$DEG&res$log2FC>0),DOWN=sum(res$DEG&res$log2FC<0))
 list(results=res,summary=s,fit=fit,design=design)
}
main <- run_de(rep(TRUE,nrow(clinical)),'Primary_all_stages');sens <- run_de(clinical$Stage!='Incipient','Sensitivity_moderate_severe')
de_summary <- rbind(main$summary,sens$summary);write_csv(de_summary,dirs['de'],'Differential_expression_summary.csv');print(de_summary)
saveRDS(list(primary=main,sensitivity=sens),file.path(dirs['de'],'Limma_models.rds'))
message('[7/8] Compare fixed 109 genes')
comp <- meta
for(item in c('Primary','Sensitivity')){
 r <- if(item=='Primary') main$results else sens$results
 j <- match(meta$HGNC_ID,r$HGNC_ID)
 prefix <- if(item=='Primary') 'GSE28146_' else 'GSE28146_sensitivity_'
 for(v in c('log2FC','SE','P_value','FDR')) comp[[paste0(prefix,v)]] <- r[[v]][j]
}
comp$Evaluable <- is.finite(comp$GSE28146_log2FC)
comp$Concordance <- ifelse(!comp$Evaluable,'Not evaluable',ifelse(comp$GSE28146_log2FC==0,'Zero effect',ifelse(sign(comp$Meta_log2FC)==sign(comp$GSE28146_log2FC),'Concordant','Discordant')))
comp$Evaluation_status <- ifelse(comp$Evaluable,'Evaluable',ifelse(comp$HGNC_ID %in% rownames(gene_expr),'Effect not estimable','No retained probe mapped to HGNC ID'))
comp$Significant_opposite <- comp$Concordance=='Discordant' & is.finite(comp$GSE28146_FDR)&comp$GSE28146_FDR<.05
write_csv(comp,dirs['cmp'],'Meta109_GSE28146_comparison.csv');write_csv(comp[!comp$Evaluable,,drop=FALSE],dirs['cmp'],'Meta109_not_evaluable.csv')
summary_one <- function(z,col,fdr,label,subset){
 ok <- is.finite(z[[col]]); x <- z$Meta_log2FC[ok]; y <- z[[col]][ok];n <- length(x);same <- sign(x)==sign(y);opp <- sign(x)==-sign(y); sig <- is.finite(z[[fdr]][ok])&z[[fdr]][ok]<.05
 cancor <- n>=3 && length(unique(x))>1 && length(unique(y))>1
 data.frame(Model=label,Subset=subset,Original_N=nrow(z),Evaluable_N=n,Coverage_percent=100*n/nrow(z),Concordant_N=sum(same),Discordant_N=sum(opp),Zero_effect_N=sum(y==0),Concordance_percent=if(n) 100*mean(same) else NA_real_,Spearman_rho=if(cancor) cor(x,y,method='spearman') else NA_real_,Pearson_r=if(cancor) cor(x,y) else NA_real_,Spearman_nominal_P=if(cancor) cor.test(x,y,method='spearman',exact=FALSE)$p.value else NA_real_,External_FDR_significant=sum(sig),Significant_opposite=sum(sig&opp),Median_abs_meta=if(n) median(abs(x)) else NA_real_,Median_abs_external=if(n) median(abs(y)) else NA_real_)
}
subsets <- list(All=comp,UP=comp[comp$Meta_log2FC>0,],DOWN=comp[comp$Meta_log2FC<0,])
ss <- do.call(rbind,lapply(names(subsets),function(s) rbind(summary_one(subsets[[s]],'GSE28146_log2FC','GSE28146_FDR','Primary',s),summary_one(subsets[[s]],'GSE28146_sensitivity_log2FC','GSE28146_sensitivity_FDR','Sensitivity',s))))
write_csv(ss,dirs['cmp'],'Concordance_summary.csv');print(ss)
# Record a simple direction-only baseline and balanced concordance.
base <- ss[ss$Model=='Primary',];a0 <- base[base$Subset=='All',];u0 <- base[base$Subset=='UP',];d0 <- base[base$Subset=='DOWN',]
write_csv(data.frame(All_down_baseline_percent=100*d0$Evaluable_N/a0$Evaluable_N,Balanced_concordance_percent=mean(c(u0$Concordance_percent,d0$Concordance_percent))),dirs['cmp'],'Direction_balance_summary.csv')
message('[8/8] Figures A and B')
valid_plot <- comp[comp$Evaluable,,drop=FALSE]
stopifnot(nrow(valid_plot)>0)
lim <- max(abs(c(valid_plot$Meta_log2FC,valid_plot$GSE28146_log2FC)))*1.06
pA <- ggplot(valid_plot,aes(Meta_log2FC,GSE28146_log2FC,colour=Concordance))+geom_hline(yintercept=0,linetype='dashed',colour='grey55')+geom_vline(xintercept=0,linetype='dashed',colour='grey55')+geom_abline(slope=1,intercept=0,linetype='dotted',colour='grey65')+geom_point(size=2.3,alpha=.8)+scale_colour_manual(values=c(Concordant='#3B7EA1',Discordant='#D55E00','Zero effect'='#999999'))+coord_fixed(xlim=c(-lim,lim),ylim=c(-lim,lim))+labs(x=expression('Meta-AD pooled '*log[2]*'FC'),y=expression('GSE28146 '*log[2]*'FC'),subtitle=sprintf('Spearman rho = %.3f | Concordance = %.1f%% | n = %d/109',a0$Spearman_rho,a0$Concordance_percent,a0$Evaluable_N),colour=NULL,tag='A')+theme_classic(base_size=12)+theme(legend.position='top',plot.subtitle=element_text(size=10),plot.tag=element_text(face='bold',size=16))
ord <- order(comp$Meta_log2FC<0,-abs(comp$Meta_log2FC));mat <- as.matrix(comp[ord,c(cols,'GSE28146_log2FC')]);rownames(mat)<-comp$gene_symbol[ord];colnames(mat)<-c('GSE278723','GSE173955','GSE48350','GSE5281','Meta-AD','GSE28146')
write.csv(mat,file.path(dirs['cmp'],'Figure_B_effect_size_matrix.csv'))
hm <- as.data.frame(as.table(mat));names(hm)<-c('Gene','Dataset','log2FC');hm$Gene<-factor(hm$Gene,levels=rev(rownames(mat)));hm$Dataset<-factor(hm$Dataset,levels=colnames(mat));hl<-max(abs(mat),na.rm=TRUE)
pB <- ggplot(hm,aes(Dataset,Gene,fill=log2FC))+geom_tile(colour='white',linewidth=.12)+scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0,limits=c(-hl,hl),na.value='#D9D9D9',name=expression(log[2]*'FC'))+geom_vline(xintercept=c(4.5,5.5),linewidth=.6)+geom_hline(yintercept=94.5,linewidth=.6)+scale_x_discrete(position='top',expand=c(0,0))+scale_y_discrete(expand=c(0,0))+labs(x=NULL,y=NULL,tag='B',caption='15 upregulated and 94 downregulated Meta-AD genes. Grey: not evaluable.')+theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=0,vjust=0,colour='black'),axis.text.y=element_text(size=6,colour='black'),plot.tag=element_text(face='bold',size=16),legend.position='right',plot.caption=element_text(size=8,hjust=0))
for(ext in c('pdf','png')) {ggsave(file.path(dirs['cmp'],paste0('Figure_A_effect_size_scatter.',ext)),pA,width=6.5,height=6.5,dpi=600,bg='white');ggsave(file.path(dirs['cmp'],paste0('Figure_B_cross_study_heatmap.',ext)),pB,width=7,height=14,dpi=600,bg='white')}
write_csv(data.frame(Package=pkgs,Version=vapply(pkgs,function(p) as.character(packageVersion(p)),character(1))),out,'Package_versions.csv')
write_csv(data.frame(File=c(clinical_file,matrix_file,signature_file,hgnc_file),MD5=unname(tools::md5sum(c(clinical_file,matrix_file,signature_file,hgnc_file)))),out,'Input_checksums.csv')
writeLines(c('Author MAS5/global scaling; log2 transformed; no additional normalization.','Unique probe-to-Entrez-to-HGNC protein-coding mapping, then mean log2 expression across probes. No symbol fallback.','Primary: all three AD stages vs Control; sensitivity: Moderate/Severe vs Control. Both adjusted for age and sex.','BH across all tested gene-level protein-coding features. DEG: FDR < 0.05 and abs(log2FC) >= 0.58.','No significance or effect threshold applied to external signature comparison. All 109 genes retained in heatmap.','Correlation P values nominal; intergene dependence not modeled.','GSE67333 previously assessed; retain its results to avoid selective reporting. Donor independence of GSE28146 not established.',paste('HGNC:',origin)),file.path(out,'Analysis_rules.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
print(pA);print(pB);message('Finished: ',out)
