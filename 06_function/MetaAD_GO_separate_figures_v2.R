# Redraw existing significant GO terms; no enrichment re-analysis.
# Revised layout: taller export and compact, shared right-hand legends.
options(stringsAsFactors = FALSE)
base_dir <- 'D:/My Desktop/drug/5.function'
input_file <- file.path(base_dir, 'GO_KEGG_significant_terms.csv')
if (!file.exists(input_file)) {
  candidates <- list.files(file.path(base_dir, 'MetaAD109_GO_KEGG'),
    pattern = '^GO_KEGG_significant_terms\\.csv$', recursive = TRUE, full.names = TRUE)
  if (!length(candidates)) stop('GO_KEGG_significant_terms.csv not found.')
  input_file <- candidates[which.max(file.info(candidates)$mtime)]
}
out_dir <- file.path(base_dir, 'GO_final_separate_figures')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (p in c('ggplot2', 'data.table')) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = 'https://cloud.r-project.org')
}
library(ggplot2)
library(data.table)
message('Input: ', input_file)
dat <- fread(input_file, data.table = FALSE)
stopifnot(all(c('Set','Database','ID','Description','Count','FoldEnrichment','FDR') %in% names(dat)))
stopifnot(all(is.finite(dat$FDR)), all(dat$FDR > 0 & dat$FDR <= 1))
dat <- subset(dat, Set %in% c('All','DOWN') & Database %in% c('BP','CC') & FDR < 0.05)
stopifnot(nrow(dat) > 0, !anyDuplicated(dat[c('Set','Database','ID')]),
          all(is.finite(dat$FoldEnrichment) & dat$FoldEnrichment > 0),
          all(is.finite(dat$Count) & dat$Count > 0 & dat$Count == floor(dat$Count)))
dat$logFDR <- -log10(dat$FDR)
# Same scale in all panels. Expand only if future data exceed current limits.
x_max <- max(16, ceiling(max(dat$FoldEnrichment) / 4) * 4)
c_limits <- c(1.3, max(3.2, ceiling(max(dat$logFDR)*10)/10))
s_limits <- c(1, max(11, max(dat$Count)))
font_family <- 'Arial'
if (!capabilities('cairo')) stop('Cairo support required for vector PDF export.')
# Align rows between All and DOWN for each ontology using a shared term order.
# Missing rows in All CC remain blank (not significant); no point is imputed.
term_order <- lapply(c('BP','CC'), function(db) {
  d <- dat[dat$Database == db, , drop = FALSE]
  a <- aggregate(FDR ~ ID + Description, data=d, FUN=min)
  a <- a[order(a$FDR, a$ID), , drop=FALSE]
  rev(a$ID)
})
names(term_order) <- c('BP','CC')
# If independent tightly cropped panels are preferred, set FALSE.
align_terms <- TRUE
make_plot <- function(group, db) {
  d <- dat[dat$Set == group & dat$Database == db, , drop=FALSE]
  if (!nrow(d)) stop('No significant terms: ', group, ' ', db)
  lev <- if (align_terms) term_order[[db]] else rev(d$ID[order(d$FDR, d$ID)])
  d$Term <- factor(d$ID, levels=lev)
  lookup <- unique(dat[dat$Database == db, c('ID','Description')])
  labels <- setNames(lookup$Description, lookup$ID)
  group_title <- if (group == 'All') 'All Meta-AD genes (n = 109)' else 'Downregulated genes (n = 94)'
  db_title <- if (db == 'BP') 'Biological process' else 'Cellular component'
  ggplot(d, aes(x=FoldEnrichment, y=Term)) +
    geom_point(aes(size=Count, colour=logFDR)) +
    scale_y_discrete(drop=FALSE, labels=function(x) unname(labels[x])) +
    scale_x_continuous(limits=c(0,x_max), breaks=seq(0,x_max,4), expand=expansion(mult=c(0,0.04))) +
    scale_size_continuous(name='Gene count', limits=s_limits, breaks=c(4,6,8,10,11), range=c(2.1,5.5)) +
    scale_colour_gradient(low='#9AB9D2', high='#B2182B', limits=c_limits,
      breaks=c(1.5,2,2.5,3), name=expression(-log[10](FDR))) +
    guides(size=guide_legend(order=1, override.aes=list(colour='grey30')),
      colour=guide_colourbar(order=2, barheight=grid::unit(22,'mm'),
        barwidth=grid::unit(4,'mm'))) +
    labs(title=db_title, subtitle=group_title, x='Fold enrichment', y=NULL) +
    theme_classic(base_size=9, base_family=font_family) +
    theme(axis.text=element_text(colour='black'), axis.text.y=element_text(size=8),
      axis.title.x=element_text(size=9,margin=margin(t=6,unit='pt')), plot.title=element_text(size=11,face='bold'),
      plot.subtitle=element_text(size=9,colour='grey25'),
      panel.grid.major.x=element_line(colour='grey90',linewidth=0.25),
      axis.line.y=element_blank(), axis.ticks.y=element_blank(),
      legend.title=element_text(size=8), legend.text=element_text(size=8),
      legend.key.height=grid::unit(6,'mm'), legend.key.width=grid::unit(7,'mm'),
      legend.position='right', legend.box='vertical',
      legend.spacing.y=grid::unit(2,'mm'),
      legend.margin=margin(1,1,1,1,unit='mm'),
      legend.box.margin=margin(1,1,1,2,unit='mm'),
      plot.margin=margin(5,6,8,5,unit='mm'), plot.background=element_rect(fill='white',colour=NA))
}
for (group in c('All','DOWN')) for (db in c('BP','CC')) {
  p <- make_plot(group, db)
  stem <- paste(group,'GO',db,sep='_')
  h <- if (db == 'BP') 95 else if (group == 'All') 120 else 125
  ggsave(file.path(out_dir,paste0(stem,'.pdf')), p, device=grDevices::cairo_pdf,
    width=170,height=h,units='mm',bg='white')
  ggsave(file.path(out_dir,paste0(stem,'.png')), p, device='png',type='cairo',
    width=170,height=h,units='mm',dpi=600,bg='white')
}
fwrite(dat,file.path(out_dir,'Plotted_GO_terms.csv'))
writeLines(c(paste('Input:',normalizePath(input_file,winslash='/')),
  paste('Input MD5:',tools::md5sum(input_file)),
  'Only significant BP/CC terms from All and DOWN are plotted; no statistics recalculated.',
  paste('Shared term rows:',align_terms),
  'Empty rows denote terms not significant in the corresponding group.',
  'Export dimensions (mm): BP 170 x 95; All CC 170 x 120; DOWN CC 170 x 125.',
  'All panels use identical fold-enrichment, count and FDR scales.',
  paste('Font:',font_family)),file.path(out_dir,'Plot_notes.txt'))
print(with(dat,table(Set,Database)))
message('Completed: ',out_dir)
