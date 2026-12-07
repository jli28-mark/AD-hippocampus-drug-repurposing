# =====================================================================
# Meta-AD multi-module drug proximity | main analysis only
# R implementation adapted from ChengF-Lab/TBI-AD/network_proximity/
# proximity/network_proximity.py (DrugTarget.Screen, DegreePreserveSampling,
# Proximity, Z_Score). No pharmacological filtering.
# =====================================================================
main <- function() {
  options(stringsAsFactors=FALSE, error=NULL)
  base_dir <- 'D:/My Desktop/drug/7.Multi-module network'
  mapping_dir <- NULL # optional: specify completed 02_HGNC_mapping/run_... directory
  n_perm <- 10000L; random_seed <- 123L; min_bin_size <- 100L
  z_cut <- -1.5; p_cut <- 0.05; block_size <- 128L
  seed_sheet <- 1
  pkgs <- c('data.table','readxl','cellranger','igraph','Rcpp')
  for(p in pkgs) if(!requireNamespace(p,quietly=TRUE)) install.packages(p,repos='https://cloud.r-project.org')
  suppressPackageStartupMessages(library(data.table))
  stopifnot(all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)),n_perm>=2L)
  read_tab <- function(f,...) fread(f,colClasses='character',na.strings=c('','NA'),...)
  clean <- function(x) {x <- trimws(as.character(x)); x[x==''] <- NA_character_; x}
  valid_id <- function(x) !is.na(x) & grepl('^[1-9][0-9]*$',x)
  collapse <- function(x) paste(sort(unique(x[!is.na(x)&nzchar(x)])),collapse=';')
  ppi_file <- file.path(base_dir,'HumanInteractome.txt')
  seed_file <- file.path(base_dir,'Table S13_AD SEEDS.xlsx')
  meta_file <- file.path(base_dir,'signature_candidates.csv')
  hgnc_file <- file.path(base_dir,'hgnc_complete_set.txt')
  if(is.null(mapping_dir)) {
    root <- file.path(base_dir,'02_HGNC_mapping')
    dirs <- list.dirs(root,recursive=FALSE,full.names=TRUE)
    dirs <- dirs[file.exists(file.path(dirs,'RUN_COMPLETE.txt')) & file.exists(file.path(dirs,'04_DrugBank_unique_drug_gene_pairs.csv')) & file.exists(file.path(dirs,'08_Drug_level_coverage.csv'))]
    if(!length(dirs)) stop('No completed HGNC mapping run found. Set mapping_dir explicitly to the completed run.')
    mapping_dir <- sort(dirs,decreasing=TRUE)[1L]
  }
  pair_file <- file.path(mapping_dir,'04_DrugBank_unique_drug_gene_pairs.csv')
  coverage_file <- file.path(mapping_dir,'08_Drug_level_coverage.csv')
  inputs <- c(ppi_file,seed_file,meta_file,hgnc_file,pair_file,coverage_file,file.path(mapping_dir,'RUN_COMPLETE.txt'))
  if(any(!file.exists(inputs))) stop('Missing inputs:\n',paste(inputs[!file.exists(inputs)],collapse='\n'))
  out_dir <- file.path(base_dir,'03_Multi_module_network_proximity',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out_dir)) stop('Output directory already exists; run again.')
  dir.create(out_dir,recursive=TRUE)
  save_tab <- function(x,f) fwrite(x,file.path(out_dir,f),na='')
  log_msg <- function(...) {s <- paste0(format(Sys.time(),'%H:%M:%S'),' | ',paste0(...,collapse='')); cat(s,'\n'); cat(s,'\n',file=file.path(out_dir,'run_log.txt'),append=TRUE)}
  log_msg('Mapping input: ',mapping_dir)
  log_msg('Output: ',out_dir)
  writeLines(c('Main analysis; no pharmacological filtering.','Source: https://github.com/ChengF-Lab/TBI-AD/blob/main/network_proximity/proximity/network_proximity.py',paste('Permutations:',n_perm),paste('Seed:',random_seed),paste('Minimum degree-bin size:',min_bin_size),'Network: undirected unweighted largest connected component. Seed Entrez IDs retained as published. Null simulations independently sample each set without replacement within bins; overlap between the two random sets is allowed. Null draws reused for identical bin-count profiles.','Z uses sample SD; P_TBI_AD uses strict <; P_emp uses <= and plus-one correction. BH per module on unique mapped target sets; pooled BH additionally reported.','Input MD5:',paste(names(tools::md5sum(inputs)),tools::md5sum(inputs),sep=' = ')),file.path(out_dir,'Analysis_provenance.txt'))

  # 1. Input drug and HGNC QC. Preserve drug-level denominator from Step 02.
  pairs <- read_tab(pair_file); coverage <- read_tab(coverage_file); h <- read_tab(hgnc_file,sep='\t')
  stopifnot(all(c('DrugBank_ID','Drug_name','Drug_type','HGNC_ID','Approved_symbol','Entrez_ID') %in% names(pairs)),all(c('DrugBank_ID','N_input_records','N_unique_targets','Status') %in% names(coverage)),all(c('hgnc_id','symbol','entrez_id','status','locus_group') %in% names(h)))
  pairs[, Entrez_ID := clean(Entrez_ID)]
  stopifnot(nrow(pairs)==10013L,uniqueN(pairs$DrugBank_ID)==1970L,uniqueN(pairs$HGNC_ID)==2303L,all(valid_id(pairs$Entrez_ID)),!anyDuplicated(pairs[, .(DrugBank_ID,Entrez_ID)]),!anyDuplicated(coverage$DrugBank_ID),all(pairs$DrugBank_ID %in% coverage$DrugBank_ID))
  h <- h[status=='Approved']; h[, entrez_id := clean(entrez_id)]
  stopifnot(!anyDuplicated(h$hgnc_id),sum(h$locus_group=='protein-coding gene',na.rm=TRUE)==19299L)
  hh <- match(pairs$HGNC_ID,h$hgnc_id)
  stopifnot(!anyNA(hh),all(h$entrez_id[hh]==pairs$Entrez_ID),all(h$locus_group[hh]=='protein-coding gene'))
  # 2. PPI: preserve Entrez nodes, do NOT restrict the network to HGNC or transcriptome genes.
  ppi <- read_tab(ppi_file,sep='\t',header=TRUE)
  stopifnot(ncol(ppi)>=2L,identical(sub('^#','',names(ppi)[1:2]),c('Protein A','Protein B')))
  ep <- data.table(A=clean(ppi[[1L]]),B=clean(ppi[[2L]]))
  bad <- ep[!valid_id(A)|!valid_id(B)]
  save_tab(bad,'01_PPI_invalid_edges.csv')
  if(nrow(bad)) stop('Invalid PPI endpoint(s); see 01_PPI_invalid_edges.csv. No silent removal.')
  all_nodes <- sort(unique(c(ep$A,ep$B)))
  self_count <- sum(ep$A==ep$B)
  edge <- ep[A!=B,.(A=pmin(A,B),B=pmax(A,B))]; edge <- unique(edge)
  g_all <- igraph::graph_from_data_frame(edge,directed=FALSE,vertices=data.frame(name=all_nodes))
  cc <- igraph::components(g_all)
  largest <- which(cc$csize==max(cc$csize)); stopifnot(length(largest)==1L)
  g <- igraph::induced_subgraph(g_all,which(cc$membership==largest))
  nodes <- as.character(igraph::V(g)$name); n <- length(nodes)
  stopifnot(n>1L,igraph::is_connected(g),igraph::is_simple(g))
  deg <- as.integer(igraph::degree(g))
  save_tab(data.table(Metric=c('Input edge records','Input nodes','Self loops','Duplicate non-self edges','Unique non-self edges','Connected components','LCC nodes','LCC edges','Nodes outside LCC'),N=c(nrow(ep),length(all_nodes),self_count,nrow(ep)-self_count-nrow(edge),nrow(edge),cc$no,n,igraph::ecount(g),length(all_nodes)-n)),'02_PPI_summary.csv')
  log_msg('LCC: ',n,' nodes; ',igraph::ecount(g),' edges')
  # 3. Disease modules: exact HGNC ID for Meta-AD, original Entrez for published seeds.
  meta <- read_tab(meta_file)
  stopifnot(all(c('HGNC_ID','gene_symbol','Meta_log2FC')%in%names(meta)),nrow(meta)==109L,!anyDuplicated(meta$HGNC_ID),sum(as.numeric(meta$Meta_log2FC)>0)==15L,sum(as.numeric(meta$Meta_log2FC)<0)==94L)
  mi <- match(clean(meta$HGNC_ID),h$hgnc_id)
  meta_audit <- data.table(Module='Meta_AD',Source_row=seq_len(nrow(meta))+1L,Original_symbol=meta$gene_symbol,Original_HGNC_ID=meta$HGNC_ID,Entrez_ID=h$entrez_id[mi],Meta_log2FC=as.numeric(meta$Meta_log2FC))
  if(anyNA(mi)||any(!valid_id(meta_audit$Entrez_ID))||any(h$locus_group[mi]!='protein-coding gene')||anyDuplicated(meta_audit$Entrez_ID)) {
    save_tab(meta_audit,'03_Meta_AD_identifier_error.csv'); stop('Meta-AD HGNC identity could not be resolved uniquely; inspect audit.')
  }
  # Explicit range keeps column positions even when separator columns are entirely blank.
  sx <- readxl::read_excel(seed_file,sheet=seed_sheet,range=cellranger::cell_limits(c(1L,1L),c(NA_integer_,22L)),col_names=FALSE,col_types='text',.name_repair='minimal')
  stopifnot(ncol(sx)==22L,nrow(sx)>=3L)
  read_seed <- function(module,scol,icol,expected) {
    head_sym <- tolower(clean(sx[[scol]][2L])); head_id <- tolower(clean(sx[[icol]][2L]))
    if(is.na(head_sym)||is.na(head_id)||!grepl('symbol',head_sym)||!grepl('entrez',head_id)) stop('Seed header mismatch for ',module,' at row 2. Inspect Excel layout.')
    sy <- clean(sx[[scol]][-c(1L,2L)]); id <- clean(sx[[icol]][-c(1L,2L)])
    keep <- !is.na(sy)|!is.na(id)
    a <- data.table(Module=module,Source_row=which(keep)+2L,Original_symbol=sy[keep],Original_HGNC_ID=NA_character_,Entrez_ID=id[keep],Meta_log2FC=NA_real_)
    save_tab(a,paste0('03_seed_source_',module,'.csv'))
    if(any(!valid_id(a$Entrez_ID))||uniqueN(a$Entrez_ID)!=expected) stop('Unexpected seed ID/count for ',module,': ',uniqueN(a$Entrez_ID),' unique IDs; expected ',expected,'. Inspect exported seed source.')
    a
  }
  disease <- rbindlist(list(meta_audit,read_seed('AD',1L,2L,144L),read_seed('Amyloid',8L,9L,54L),read_seed('Tau',21L,22L,27L)))
  # Annotate without rewriting original seed Entrez IDs. Ambiguous HGNC annotation is retained as a flag.
  hlookup <- split(h$symbol[valid_id(h$entrez_id)],h$entrez_id[valid_id(h$entrez_id)])
  disease[, Current_HGNC_symbols := vapply(Entrez_ID,function(x) collapse(hlookup[[x]]),character(1))]
  disease[, In_PPI := Entrez_ID %in% all_nodes]
  disease[, In_LCC := Entrez_ID %in% nodes]
  disease[, Mapping_status := fifelse(In_LCC,'MAPPED',fifelse(In_PPI,'OUTSIDE_LCC','ABSENT_FROM_PPI'))]
  save_tab(disease,'04_Disease_gene_mapping_audit.csv')
  mods <- c('Meta_AD','AD','Amyloid','Tau')
  module_ids <- setNames(lapply(mods,function(m) sort(unique(disease[Module==m & In_LCC==TRUE,Entrez_ID]))),mods)
  module_idx <- lapply(module_ids,function(x) match(x,nodes))
  stopifnot(all(lengths(module_idx)>0L),all(vapply(module_idx,function(x) !anyNA(x),logical(1))))
  module_summary <- disease[,.(Original_records=.N,Original_unique_genes=uniqueN(Entrez_ID),Mapped_genes=uniqueN(Entrez_ID[In_LCC]),Outside_LCC=uniqueN(Entrez_ID[In_PPI & !In_LCC]),Absent_from_PPI=uniqueN(Entrez_ID[!In_PPI])),by=Module]
  module_summary[, Mapping_percent := 100*Mapped_genes/Original_unique_genes]
  save_tab(module_summary,'05_Disease_module_summary.csv'); print(module_summary)
  overlap <- rbindlist(lapply(mods,function(a) rbindlist(lapply(mods,function(b) data.table(Module_A=a,Module_B=b,Shared_genes=length(intersect(module_ids[[a]],module_ids[[b]])),Jaccard=length(intersect(module_ids[[a]],module_ids[[b]]))/length(union(module_ids[[a]],module_ids[[b]])))))))
  save_tab(overlap,'06_Module_overlap_LCC.csv')
  # 4. Drug targets mapped to LCC and collapse identical sets ONLY for computation.
  pairs[, In_PPI := Entrez_ID %in% all_nodes]; pairs[, In_LCC := Entrez_ID %in% nodes]
  pairs[, PPI_mapping_status := fifelse(In_LCC,'MAPPED',fifelse(In_PPI,'OUTSIDE_LCC','ABSENT_FROM_PPI'))]
  save_tab(pairs,'07_Drug_target_PPI_mapping_audit.csv')
  mapped_pairs <- pairs[In_LCC==TRUE]; save_tab(mapped_pairs,'08_Drug_targets_LCC.csv')
  stopifnot(nrow(mapped_pairs)>0L)
  ds <- mapped_pairs[,.(Target_set_key=paste(sort(unique(Entrez_ID)),collapse=';'),N_LCC_targets=uniqueN(Entrez_ID)),by=DrugBank_ID]
  keys <- sort(unique(ds$Target_set_key)); ds[, Network_set_ID := sprintf('NS%05d',match(Target_set_key,keys))]
  target_sets <- setNames(lapply(strsplit(keys,';',fixed=TRUE),function(x) match(x,nodes)),sprintf('NS%05d',seq_along(keys)))
  stopifnot(all(lengths(target_sets)>0L),all(vapply(target_sets,function(x) !anyNA(x)&&!anyDuplicated(x),logical(1))))
  save_tab(ds,'09_Drug_network_target_sets.csv')
  cov <- copy(coverage); cov[, HGNC_status := Status]; cov[, Status := NULL]
  if(!'Drug_name'%in%names(cov)||!'Drug_type'%in%names(cov)) {
    missing_meta <- setdiff(c('Drug_name','Drug_type'),names(cov))
    cov <- merge(cov,unique(pairs[,c('DrugBank_ID',missing_meta),with=FALSE]),by='DrugBank_ID',all.x=TRUE)
  }
  cov <- merge(cov,ds,by='DrugBank_ID',all.x=TRUE)
  cov[is.na(N_LCC_targets),N_LCC_targets:=0L]; cov[, N_HGNC_targets:=as.integer(N_unique_targets)]
  stopifnot(!anyNA(cov$N_HGNC_targets),all(cov$N_LCC_targets<=cov$N_HGNC_targets),sum(cov$N_HGNC_targets)==nrow(pairs),sum(cov$N_LCC_targets)==nrow(mapped_pairs))
  cov[, PPI_coverage_percent := fifelse(N_HGNC_targets>0L,100*N_LCC_targets/N_HGNC_targets,NA_real_)]
  cov[, Network_status:=fifelse(N_LCC_targets>0L,'MAPPED',fifelse(N_HGNC_targets>0L,'NO_LCC_TARGET',HGNC_status))]
  save_tab(cov,'10_Drug_level_PPI_coverage.csv')
  log_msg('LCC drug coverage: ',nrow(ds),' drugs; ',length(keys),' distinct sets')
  # 5. TBI-AD DRUG mode degree binning: keep equal-degree nodes together.
  by_deg <- split(seq_len(n),deg); dd <- sort(unique(deg))
  bins <- list(); cur <- integer()
  for(d in dd) {
    cur <- c(cur,by_deg[[as.character(d)]])
    if(length(cur)>=min_bin_size) {bins[[length(bins)+1L]] <- as.integer(cur); cur <- integer()}
  }
  if(length(cur)) {
    if(length(bins)) bins[[length(bins)]] <- c(bins[[length(bins)]],cur) else bins <- list(cur)
  }
  bin_idx <- integer(n)
  for(i in seq_along(bins)) bin_idx[bins[[i]]] <- i
  stopifnot(sum(lengths(bins))==n,all(bin_idx>0L),!anyDuplicated(unlist(bins,use.names=FALSE)),all(vapply(by_deg,function(x) length(unique(bin_idx[x]))==1L,logical(1))))
  save_tab(data.table(Entrez_ID=nodes,Degree=deg,Degree_bin=bin_idx),'11_PPI_degree_bins_nodes.csv')
  save_tab(rbindlist(lapply(seq_along(bins),function(i) data.table(Degree_bin=i,N_nodes=length(bins[[i]]),Min_degree=min(deg[bins[[i]]]),Max_degree=max(deg[bins[[i]]])))),'12_Degree_bin_summary.csv')
  profile <- function(x) tabulate(bin_idx[x],nbins=length(bins))
  mod_prof <- lapply(module_idx,profile); drug_prof <- lapply(target_sets,profile)
  profile_key <- function(x) paste(x,collapse=',')
  prof_keys <- vapply(drug_prof,profile_key,character(1)); upkeys <- sort(unique(prof_keys))
  profile_groups <- split(seq_along(prof_keys),factor(prof_keys,levels=upkeys))
  # 6. Compile an efficient native kernel. Windows requires Rtools matching installed R.
  cpp <- '
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace Rcpp;
// [[Rcpp::export]]
IntegerMatrix draw_sets(List bins, IntegerVector counts, int B) {
  int nb=bins.size(), m=0;
  if(counts.size()!=nb || B<1) stop("Invalid sampling input");
  std::vector<std::vector<int> > pool(nb), swaps(nb);
  for(int b=0;b<nb;++b){
    IntegerVector ids=bins[b];
    pool[b]=as<std::vector<int> >(ids);
    if(counts[b]<0 || counts[b]>(int)pool[b].size()) stop("Bin count exceeds size");
    swaps[b].resize(counts[b]); m+=counts[b];
  }
  IntegerMatrix out(m,B);
  for(int r=0;r<B;++r){
    if(r%1000==0) checkUserInterrupt();
    int k=0;
    for(int b=0;b<nb;++b){
      int q=counts[b], sz=pool[b].size();
      for(int j=0;j<q;++j){
        int v=j+(int)std::floor(R::runif(0.0,1.0)*(sz-j));
        if(v>=sz) v=sz-1;
        swaps[b][j]=v; std::swap(pool[b][j],pool[b][v]);
        out(k++,r)=pool[b][j];
      }
      for(int j=q-1;j>=0;--j) std::swap(pool[b][j],pool[b][swaps[b][j]]);
    }
  }
  return out;
}
static double closest(const Rbyte* D,int n,const int* a,int na,const int* b,int nb,std::vector<int>& mins){
  std::fill(mins.begin(),mins.end(),255); double sum=0;
  for(int j=0;j<nb;++j){
    const Rbyte* col=D+(size_t)(b[j]-1)*(size_t)n;
    int bm=255;
    for(int i=0;i<na;++i){int v=col[a[i]-1]; if(v<bm) bm=v; if(v<mins[i]) mins[i]=v;}
    sum+=bm;
  }
  for(int i=0;i<na;++i) sum+=mins[i];
  return sum/(na+nb);
}
// [[Rcpp::export]]
double proximity_observed(RawVector d,int n,IntegerVector a,IntegerVector b){
  if(a.size()==0 || b.size()==0) stop("Empty set");
  std::vector<int> mins(a.size()); return closest(RAW(d),n,a.begin(),a.size(),b.begin(),b.size(),mins);
}
// [[Rcpp::export]]
NumericVector proximity_null(RawVector d,int n,IntegerMatrix a,IntegerMatrix b){
  int na=a.nrow(),nb=b.nrow(),B=a.ncol();
  if(na<1 || nb<1 || b.ncol()!=B) stop("Invalid sample matrix");
  NumericVector out(B); std::vector<int> mins(na);
  const int* pa=a.begin(); const int* pb=b.begin(); const Rbyte* D=RAW(d);
  for(int r=0;r<B;++r){if(r%1000==0) checkUserInterrupt();out[r]=closest(D,n,pa+(size_t)r*na,na,pb+(size_t)r*nb,nb,mins);}
  return out;
}
'
  cpp_file <- file.path(out_dir,'proximity_kernel.cpp'); writeLines(cpp,cpp_file)
  kernel <- new.env(parent=globalenv())
  tryCatch(Rcpp::sourceCpp(file=cpp_file,env=kernel,rebuild=TRUE,showOutput=FALSE),error=function(e) stop('Rcpp compilation failed. Install Rtools matching your R version and restart RStudio. Original error: ',conditionMessage(e)))
  # Deterministic unit tests of distance, ties, sampling, and bin counts.
  toy <- as.raw(c(0,1,2,1,0,1,2,1,0))
  stopifnot(isTRUE(all.equal(kernel$proximity_observed(toy,3L,c(1L,3L),2L),1)),isTRUE(all.equal(kernel$proximity_observed(toy,3L,1L,c(1L,3L)),2/3)),isTRUE(all.equal(kernel$proximity_observed(toy,3L,1L,1L),0)))
  set.seed(random_seed); test_draw <- kernel$draw_sets(list(1:3,4:7),c(2L,1L),50L)
  stopifnot(all(apply(test_draw,2,function(x) !anyDuplicated(x)&&sum(x<=3L)==2L&&sum(x>=4L)==1L)))
  # 7. Exact shortest paths, cached as one-byte integers (LCC has finite distances).
  # igraph distance rows are sources; transpose before assigning source columns.
  # Cache has ordered node IDs and a hash of exact PPI input, graph policy and node order.
  cache_dir <- file.path(base_dir,'03_Multi_module_network_proximity','distance_cache'); dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  cache_key <- paste0(unname(tools::md5sum(ppi_file)),'_LCC_undirected_unweighted_v1')
  cache_path <- file.path(cache_dir,paste0(cache_key,'.rds'))
  total <- as.double(n)*n
  if(total>=.Machine$integer.max) stop('Network exceeds supported raw-vector length; adapt kernel storage.')
  D <- NULL
  if(file.exists(cache_path)) {
    cache <- readRDS(cache_path)
    if(identical(cache$nodes,nodes)&&is.raw(cache$D)&&length(cache$D)==total&&identical(cache$key,cache_key)) {D<-cache$D;log_msg('Loaded matching distance cache')}
    rm(cache)
  }
  if(is.null(D)) {
    log_msg('Computing exact shortest paths; raw distance storage ',round(total/1024^2,1),' MiB')
    D <- raw(total)
    for(first in seq.int(1L,n,by=block_size)) {
      last <- min(n,first+block_size-1L); ids <- seq.int(first,last)
      dblock <- igraph::distances(g,v=ids,to=seq_len(n),mode='all',weights=NA,algorithm='unweighted')
      stopifnot(all(is.finite(dblock)),min(dblock)>=0,max(dblock)<255,all(dblock[cbind(seq_along(ids),ids)]==0))
      loc <- seq.int((first-1)*as.double(n)+1,last*as.double(n)); D[loc] <- as.raw(t(dblock))
      if(first==1L||last==n||((first-1L)%/%block_size)%%20L==0L) log_msg('Distance rows: ',last,' / ',n)
    }
    tmp <- paste0(cache_path,'.tmp'); saveRDS(list(key=cache_key,nodes=nodes,D=D),tmp,compress=FALSE)
    if(file.exists(cache_path)) unlink(cache_path)
    stopifnot(file.rename(tmp,cache_path))
  }
  # Cross-check arbitrary distances against igraph and all diagonal entries.
  stopifnot(all(D[seq.int(1,total,by=n+1)]==as.raw(0)))
  set.seed(random_seed); probe <- sample.int(n,min(n,12L)); reference <- igraph::distances(g,v=probe,to=probe,weights=NA,algorithm='unweighted')
  recovered <- matrix(as.integer(D[as.vector(outer(probe,(probe-1)*as.double(n),'+'))]),nrow=length(probe))
  stopifnot(isTRUE(all.equal(unname(reference),recovered,check.attributes=FALSE)))
  # 8. Exact observed distance and null distribution. Shared profile reuse avoids
  # redundant Monte Carlo calculations; each set is sampled independently of the other.
  set.seed(random_seed)
  mod_draws <- lapply(mod_prof,function(p) kernel$draw_sets(bins,as.integer(p),n_perm))
  results <- vector('list',length(target_sets)*length(mods)); pos <- 0L
  null_dir <- file.path(out_dir,'null_profiles'); dir.create(null_dir)
  for(ii in seq_along(profile_groups)) {
    idxs <- profile_groups[[ii]]; p <- drug_prof[[idxs[1L]]]
    tdraw <- kernel$draw_sets(bins,as.integer(p),n_perm)
    nulls <- setNames(lapply(mods,function(m) kernel$proximity_null(D,n,mod_draws[[m]],tdraw)),mods)
    stopifnot(all(vapply(nulls,function(x) length(x)==n_perm&&all(is.finite(x)),logical(1))))
    null_id <- sprintf('DP%05d',ii)
    saveRDS(list(Profile_ID=null_id,Target_bin_counts=p,Module_bin_counts=mod_prof,Null_distances=nulls),file.path(null_dir,paste0(null_id,'.rds')),compress=FALSE)
    for(m in mods) {
      b <- nulls[[m]]; mu <- mean(b); sdv <- sd(b)
      for(j in idxs) {
        a <- module_idx[[m]]; t <- target_sets[[j]]
        obs <- kernel$proximity_observed(D,n,a,t)
        z <- if(is.finite(sdv)&&sdv>0) (obs-mu)/sdv else NA_real_
        pos <- pos+1L
        results[[pos]] <- data.table(Network_set_ID=names(target_sets)[j],Profile_ID=null_id,Module=m,N_module_genes=length(a),N_targets=length(t),N_shared_genes=length(intersect(a,t)),Distance=obs,Null_mean=mu,Null_SD=sdv,Z=z,P_TBI_AD=mean(b<obs),P_emp=(1+sum(b<=obs))/(n_perm+1),N_permutations=n_perm,Test_status=if(is.finite(z)) 'EVALUATED' else 'ZERO_NULL_SD')
      }
    }
    if(ii==1L||ii%%10L==0L||ii==length(profile_groups)) log_msg('Completed degree profiles ',ii,' / ',length(profile_groups))
  }
  tests <- rbindlist(results[seq_len(pos)])
  stopifnot(nrow(tests)==length(target_sets)*4L,!anyDuplicated(tests[,.(Network_set_ID,Module)]),all(tests$P_emp>=1/(n_perm+1)&tests$P_emp<=1))
  tests[, FDR_module := NA_real_]; tests[Test_status=='EVALUATED',FDR_module:=p.adjust(P_emp,method='BH'),by=Module]
  tests[, FDR_all := NA_real_]; tests[Test_status=='EVALUATED',FDR_all:=p.adjust(P_emp,method='BH')]
  tests[, Pass := Test_status=='EVALUATED' & !is.na(Z) & Z<z_cut & P_emp<p_cut]
  tests[, FDR_significant := Test_status=='EVALUATED' & !is.na(FDR_module) & FDR_module<0.05]
  setorder(tests,Module,Z,Network_set_ID); save_tab(tests,'13_Network_proximity_unique_sets_long.csv')
  # 9. Backfill all drugs, including those without usable network targets.
  drug_long <- merge(cov,tests,by='Network_set_ID',allow.cartesian=TRUE,all=FALSE)
  save_tab(drug_long,'14_Network_proximity_drugs_long.csv')
  wide <- dcast(tests,Network_set_ID~Module,value.var=c('Distance','Z','P_TBI_AD','P_emp','FDR_module','FDR_all','Pass','Test_status','N_shared_genes'))
  final <- merge(cov,wide,by='Network_set_ID',all.x=TRUE,sort=FALSE)
  final[, N_reference_modules_supported:=as.integer(Pass_AD)+as.integer(Pass_Amyloid)+as.integer(Pass_Tau)]
  final[, All_four_evaluable:=!is.na(Test_status_Meta_AD)&Test_status_Meta_AD=='EVALUATED' & !is.na(Test_status_AD)&Test_status_AD=='EVALUATED' & !is.na(Test_status_Amyloid)&Test_status_Amyloid=='EVALUATED' & !is.na(Test_status_Tau)&Test_status_Tau=='EVALUATED']
  final[, Tier:=NA_integer_]
  final[All_four_evaluable==TRUE & Pass_Meta_AD==TRUE,Tier:=4L-N_reference_modules_supported]
  final[, Ranking_status:=fifelse(N_LCC_targets==0L,Network_status,fifelse(All_four_evaluable==FALSE,'INCOMPLETE_TESTS',fifelse(Pass_Meta_AD==TRUE,'META_AD_SUPPORTED','META_AD_NOT_SUPPORTED')))]
  final[, Priority_rank:=NA_integer_]
  # Equal tier and equal Meta-AD Z receive equal rank; no arbitrary drug-name tie-break for score.
  ranked <- final[!is.na(Tier)][order(Tier,Z_Meta_AD,DrugBank_ID)]
  if(nrow(ranked)) {
    rank_key <- unique(ranked[,.(Tier,Z_Meta_AD)])
    rank_key[, Priority_rank_new:=seq_len(.N)]
    ranked <- merge(ranked,rank_key,by=c('Tier','Z_Meta_AD'),sort=FALSE)
    final[ranked,on='DrugBank_ID',Priority_rank:=i.Priority_rank_new]
  }
  setorder(final,Priority_rank,DrugBank_ID,na.last=TRUE)
  stopifnot(nrow(final)==nrow(cov),!anyDuplicated(final$DrugBank_ID))
  save_tab(final,'15_All_drugs_four_module_results.csv')
  save_tab(final[!is.na(Tier)],'16_All_Meta_AD_supported_drugs.csv')
  save_tab(final[!is.na(Tier)&Tier<=2L],'17_Tier1_Tier2_priority_drugs.csv')
  save_tab(final[Ranking_status!='META_AD_SUPPORTED'],'18_Other_drugs_and_not_evaluable.csv')
  count_summary <- data.table(Metric=c('Approved drug records in coverage input','HGNC-mapped drugs','HGNC drug-gene pairs','HGNC unique genes','LCC drug-gene pairs','LCC unique target genes','LCC-mapped drugs','Distinct LCC target sets','Distinct target degree profiles','Drug-set module tests','Evaluated drug-set module tests','Drugs evaluable in all four modules','Meta-AD supported drugs (complete tests)','Tier 1 drugs','Tier 2 drugs','Tier 3 drugs','Tier 4 drugs'),N=c(nrow(cov),uniqueN(pairs$DrugBank_ID),nrow(pairs),uniqueN(pairs$Entrez_ID),nrow(mapped_pairs),uniqueN(mapped_pairs$Entrez_ID),nrow(ds),length(keys),length(profile_groups),nrow(tests),sum(tests$Test_status=='EVALUATED'),sum(final$All_four_evaluable),sum(!is.na(final$Tier)),sum(final$Tier==1L,na.rm=TRUE),sum(final$Tier==2L,na.rm=TRUE),sum(final$Tier==3L,na.rm=TRUE),sum(final$Tier==4L,na.rm=TRUE)))
  save_tab(count_summary,'19_Network_analysis_summary.csv')
  module_tests <- tests[,.(Distinct_sets=.N,Evaluated_sets=sum(Test_status=='EVALUATED'),Z_threshold_sets=sum(Z<z_cut,na.rm=TRUE),Exploratory_pass_sets=sum(Pass),FDR_significant_sets=sum(FDR_significant)),by=Module]
  drug_counts <- drug_long[,.(Mapped_drugs=.N,Evaluated_drugs=sum(Test_status=='EVALUATED'),Exploratory_pass_drugs=sum(Pass),FDR_significant_drugs=sum(FDR_significant)),by=Module]
  save_tab(merge(module_tests,drug_counts,by='Module'),'20_Per_module_test_summary.csv')
  # 10. Plot only actual eligible candidates: separate PDF and 600 dpi PNG.
  # Optional base-R plot; tables remain authoritative; plot unique-set representatives.
  plot_data <- final[!is.na(Tier)][order(Priority_rank,DrugBank_ID)]
  if(nrow(plot_data)) {
    plot_data <- head(plot_data[!duplicated(Network_set_ID)],20L)
    plot_data[, Label:=paste0(Drug_name,' (',DrugBank_ID,')')]
    zmat <- as.matrix(plot_data[,c('Z_Meta_AD','Z_AD','Z_Amyloid','Z_Tau'),with=FALSE]); colnames(zmat)<-c('Meta-AD','AD','Amyloid','Tau')
    save_tab(plot_data,'21_Top20_unique_network_sets_plot_data.csv')
    draw_heatmap <- function(){
      op <- par(mar=c(5,15,3,5)); on.exit(par(op),add=TRUE)
      lim <- max(1.5,abs(zmat),na.rm=TRUE); pal <- colorRampPalette(c('#2166AC','#F7F7F7','#B2182B'))(101)
      nr <- nrow(zmat); plot.new(); plot.window(xlim=c(.5,4.5),ylim=c(.5,nr+.5),xaxs='i',yaxs='i')
      for(i in seq_len(nr)) for(j in 1:4){v<-zmat[i,j]; k<-max(1,min(101,round((v+lim)/(2*lim)*100)+1)); y<-nr-i+1; rect(j-.5,y-.5,j+.5,y+.5,col=pal[k],border='white'); text(j,y,sprintf('%.2f',v),cex=.75,col=if(abs(v)>lim*.65)'white' else 'black')}
      axis(1,1:4,colnames(zmat),tick=FALSE,las=2); axis(2,nr:1,plot_data$Label,las=2,tick=FALSE,cex.axis=.65); mtext('Network proximity Z-score',3,line=1); box()
    }
    ht <- max(4,2+0.28*nrow(plot_data))
    tryCatch({grDevices::pdf(file.path(out_dir,'Figure_network_top20_Z.pdf'),width=8,height=ht,useDingbats=FALSE); tryCatch(draw_heatmap(),finally=dev.off()); grDevices::png(file.path(out_dir,'Figure_network_top20_Z.png'),width=8,height=ht,units='in',res=600); tryCatch(draw_heatmap(),finally=dev.off())},error=function(e) log_msg('Optional plot error: ',conditionMessage(e)))
  }
  writeLines(capture.output(sessionInfo()),file.path(out_dir,'sessionInfo.txt'))
  print(count_summary); print(module_summary)
  writeLines('SUCCESS: main four-module network proximity completed; no pharmacological screening performed.',file.path(out_dir,'RUN_COMPLETE.txt'))
  log_msg('COMPLETE: ',out_dir)
  invisible(final)
}
main()
