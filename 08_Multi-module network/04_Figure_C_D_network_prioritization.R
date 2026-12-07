# ======================================================================
# Figure C and D: Multi-module drug prioritization
# Input: completed 03_Multi_module_network_proximity.R results
# No network recalculation, no drug exclusion, no pharmacological filter.
# Output: separate vector PDF and 600-dpi PNG, plus exact plot data.
# Dependencies: base R (grid, grDevices, utils); no additional R packages.
# ======================================================================

main <- function() {
  options(stringsAsFactors = FALSE, error = NULL)
  base_dir <- "D:/My Desktop/drug/7.Multi-module network"
  network_dir <- file.path(base_dir, "03_Multi_module_network_proximity")

  # Optional: specify the exact completed run directory here instead of NULL.
  run_dir <- NULL
  if (is.null(run_dir)) {
    runs <- list.dirs(network_dir, recursive = FALSE, full.names = TRUE)
    runs <- runs[grepl("^run_", basename(runs)) &
                   file.exists(file.path(runs, "RUN_COMPLETE.txt")) &
                   file.exists(file.path(runs, "17_Tier1_Tier2_priority_drugs.csv")) &
                   file.exists(file.path(runs, "19_Network_analysis_summary.csv"))]
    if (!length(runs)) stop("No completed network run found in: ", network_dir)
    run_dir <- sort(runs, decreasing = TRUE)[1L]
  }
  stopifnot(dir.exists(run_dir), file.exists(file.path(run_dir, "RUN_COMPLETE.txt")))
  f_drugs <- file.path(run_dir, "17_Tier1_Tier2_priority_drugs.csv")
  f_counts <- file.path(run_dir, "19_Network_analysis_summary.csv")
  f_modules <- file.path(run_dir, "20_Per_module_test_summary.csv")
  stopifnot(all(file.exists(c(f_drugs, f_counts, f_modules))))

  out_dir <- file.path(run_dir, "Figures_CD")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cat("Input run: ", run_dir, "\nOutput: ", out_dir, "\n", sep = "")
  dr <- read.csv(f_drugs, check.names = FALSE, na.strings = c("", "NA"),
                 colClasses = "character", fileEncoding = "UTF-8-BOM")
  ct <- read.csv(f_counts, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  mt <- read.csv(f_modules, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  stopifnot(all(c("Metric", "N") %in% names(ct)), !anyDuplicated(ct$Metric))
  count <- function(key) {
    idx <- which(ct$Metric == key)
    if (length(idx) != 1L) stop("Missing/duplicate summary metric: ", key)
    n <- as.numeric(ct$N[idx])
    stopifnot(is.finite(n), n >= 0, n == floor(n))
    n
  }
  n_all <- count("Drugs evaluable in all four modules")
  n_meta <- count("Meta-AD supported drugs (complete tests)")
  n_t1 <- count("Tier 1 drugs")
  n_t2 <- count("Tier 2 drugs")
  n_t3 <- count("Tier 3 drugs")
  n_t4 <- count("Tier 4 drugs")
  n_keep <- n_t1 + n_t2
  n_sets <- count("Distinct LCC target sets")
  stopifnot(n_all >= n_meta, n_meta == sum(n_t1, n_t2, n_t3, n_t4))

  mod <- c("Meta_AD", "AD", "Amyloid", "Tau")
  mod_lab <- c("Meta-AD", "AD", "Amyloid", "Tauopathy")
  z_col <- paste0("Z_", mod)
  p_col <- paste0("P_emp_", mod)
  pass_col <- paste0("Pass_", mod)
  fdr_col <- paste0("FDR_module_", mod)
  needed <- c("DrugBank_ID", "Drug_name", "Network_set_ID", "Priority_rank",
              "Tier", z_col, p_col, pass_col, fdr_col)
  if (!all(needed %in% names(dr))) stop("Missing columns: ", paste(setdiff(needed, names(dr)), collapse=", "))
  stopifnot(!anyDuplicated(dr$DrugBank_ID), nrow(dr) == n_keep,
            all(!is.na(dr$Drug_name) & nzchar(dr$Drug_name)),
            all(!is.na(dr$Network_set_ID) & nzchar(dr$Network_set_ID)))
  for (k in c("Tier", "Priority_rank", z_col, p_col, fdr_col)) dr[[k]] <- as.numeric(dr[[k]])
  for (k in pass_col) {
    val <- toupper(trimws(dr[[k]]))
    stopifnot(all(val %in% c("TRUE", "FALSE")))
    dr[[k]] <- val == "TRUE"
  }
  stopifnot(all(dr$Tier %in% c(1, 2)), sum(dr$Tier == 1) == n_t1,
            sum(dr$Tier == 2) == n_t2, all(is.finite(dr$Priority_rank)))
  # Retain ALL drug names, even when multiple drugs share identical target sets.
  # Preserve original statistical ranking; tie order by DrugBank identifier only.
  dr <- dr[order(dr$Tier, dr$Z_Meta_AD, dr$DrugBank_ID), , drop = FALSE]
  rownames(dr) <- NULL
  zz <- as.matrix(dr[, z_col, drop=FALSE])
  pp <- as.matrix(dr[, p_col, drop=FALSE])
  ff <- as.matrix(dr[, fdr_col, drop=FALSE])
  pass <- as.matrix(dr[, pass_col, drop=FALSE])
  stopifnot(all(is.finite(zz)), all(is.finite(pp)), all(is.finite(ff)),
            all(pp >= 0 & pp <= 1), all(ff >= 0 & ff <= 1),
            all(pass == (zz < -1.5 & pp < 0.05)), all(pass[,1]),
            all(rowSums(pass) == 5 - dr$Tier))
  stopifnot(all(c("Module", "Evaluated_drugs", "Exploratory_pass_drugs", "FDR_significant_drugs") %in% names(mt)))
  stopifnot(!anyDuplicated(mt$Module), all(mod %in% mt$Module))
  mm <- mt[match(mod, mt$Module), , drop=FALSE]
  stopifnot(all(mm$Evaluated_drugs == n_all), mm$Exploratory_pass_drugs[1] == n_meta)

  # --------------------------------------------------------------------
  # Appearance. Base grid graphics; use standard sans-serif typography.
  # Set show_panel_letters to FALSE if adding letters in Illustrator.
  # --------------------------------------------------------------------
  show_panel_letters <- TRUE
  font_family <- "sans"
  ink <- "#20262D"
  muted <- "#536270"
  line_col <- "#788896"
  blue <- "#315C80"
  pale <- "#F2F6F9"
  tier1_col <- "#315C80"
  tier2_col <- "#7795AC"
  fmt <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
  U <- function(x) grid::unit(x, "npc")
  txt <- function(label, x, y, size=9, bold=FALSE, col=ink, just="centre", rot=0) {
    grid::grid.text(label, x=U(x), y=U(y), just=just, rot=rot,
      gp=grid::gpar(fontfamily=font_family, fontsize=size,
                    fontface=if (bold) "bold" else "plain", col=col, lineheight=1.1))
  }
  rect <- function(x, y, w, h, fill="white", border=line_col, lwd=0.8) {
    grid::grid.rect(x=U(x), y=U(y), width=U(w), height=U(h),
                    gp=grid::gpar(fill=fill, col=border, lwd=lwd))
  }
  seg <- function(x0, y0, x1, y1, arrow=FALSE, col=line_col, lwd=0.9) {
    arr <- if (arrow) grid::arrow(type="closed", length=grid::unit(2.0,"mm")) else NULL
    grid::grid.lines(x=U(c(x0,x1)), y=U(c(y0,y1)), arrow=arr,
                     gp=grid::gpar(col=col, fill=col, lwd=lwd, lineend="butt"))
  }
  panel_letter <- function(letter) {
    if (show_panel_letters) txt(letter, .018, .987, size=13, bold=TRUE, just=c("left","top"))
  }
  export <- function(name, draw, width, height) {
    grDevices::pdf(file.path(out_dir,paste0(name,".pdf")), width=width,
                   height=height, family="Helvetica", useDingbats=FALSE,
                   bg="white", onefile=FALSE)
    tryCatch(draw(), finally=grDevices::dev.off())
    png_args <- list(filename=file.path(out_dir,paste0(name,".png")),
                     width=width, height=height, units="in", res=600,
                     bg="white")
    if (capabilities("cairo")) png_args$type <- "cairo"
    do.call(grDevices::png, png_args)
    tryCatch(draw(), finally=grDevices::dev.off())
  }

  # --------------------------------------------------------------------
  # Panel C. Flowchart (drug counts, not counts of unique target sets).
  # Side branches show all drugs not taken forward, without hiding them.
  # --------------------------------------------------------------------
  node <- function(x,y,w,h,top,bottom,fill="white",border=line_col,
                   title_col=ink, sub_col=muted, title_size=14, sub_size=8.5) {
    rect(x,y,w,h,fill,border,1)
    txt(top,x,y+h*.17,size=title_size,bold=TRUE,col=title_col)
    txt(bottom,x,y-h*.20,size=sub_size,col=sub_col)
  }
  draw_C <- function() {
    grid::grid.newpage()
    panel_letter("C")
    txt("Multi-module drug prioritization", .50,.966,size=11,bold=TRUE)

    node(.34,.845,.56,.14,fmt(n_all),"Network-evaluable drugs",pale,blue)
    txt(paste0(fmt(n_sets)," distinct network target sets"),.34,.752,size=7.8,col=muted)
    seg(.34,.726,.34,.630,TRUE)
    txt("Meta-AD screen",.36,.701,size=8.1,bold=TRUE,just="left")
    txt("Z < -1.5; empirical P < 0.05",.36,.671,size=7.8,col=muted,just="left")

    # Off-ramp: drugs not passing the Meta-AD screen.
    seg(.34,.728,.81,.728)
    seg(.81,.728,.81,.631,TRUE)
    node(.81,.582,.31,.095,fmt(n_all-n_meta),"Not supported by\nMeta-AD", "#F8F9FA", "#BCC6CE",
         title_col=muted,sub_col=muted,title_size=11,sub_size=7.2)
    node(.34,.557,.56,.135,fmt(n_meta),"Meta-AD-supported drugs",pale,blue)

    # Branch to four tiers, of which tiers 1 and 2 proceed.
    seg(.34,.4895,.34,.433)
    seg(.15,.433,.825,.433)
    txt("Reference modules: AD, amyloid, tauopathy",.36,.461,size=8,col=muted,just="left")
    xs <- c(.15,.375,.60,.825)
    ns <- c(n_t1,n_t2,n_t3,n_t4)
    for (i in seq_along(xs)) {
      seg(xs[i],.433,xs[i],.377,TRUE)
      fill <- if (i <= 2L) pale else "#F8F9FA"
      bc <- if (i <= 2L) blue else "#BCC6CE"
      rect(xs[i],.303,.206,.148,fill,bc,0.9)
      txt(paste0("Tier ",i),xs[i],.344,size=8.2,bold=TRUE,col=if(i<=2) blue else muted)
      txt(fmt(ns[i]),xs[i],.306,size=15,bold=TRUE,col=if(i<=2) ink else muted)
      txt(paste0(5-i,"/4 modules"),xs[i],.261,size=7.4,col=muted)
    }
    # Converge ONLY tiers 1 and 2 on final shortlist.
    seg(.15,.229,.15,.180)
    seg(.375,.229,.375,.180)
    seg(.15,.180,.375,.180)
    seg(.2625,.180,.2625,.132,TRUE)
    node(.2625,.078,.43,.105,fmt(n_keep),"Network-prioritized candidates",
         blue,blue,title_col="white",sub_col="white",title_size=15,sub_size=7.6)
    txt("Tiers 3-4 retained in\nfull results only",.715,.178,size=7.9,col=muted)
    txt("Exploratory thresholds; before pharmacological assessment",.99,.013,size=6.9,col=muted,just=c("right","bottom"))
  }

  # --------------------------------------------------------------------
  # Panel D. Heatmap of ALL Tier 1-2 drugs, sorted without clustering.
  # The star is the joint Z and empirical P threshold, NOT FDR.
  # Numeric labels show Z; colours use a symmetric scale around zero.
  # --------------------------------------------------------------------
  lim <- max(4, ceiling(max(abs(zz))))
  breaks <- seq(-lim,lim,length.out=257)
  pal <- grDevices::colorRampPalette(c("#24578A", "#F7F9FB", "#B74F52"))(256)
  colour <- function(z) pal[pmax(1L,pmin(256L,findInterval(z,breaks,all.inside=TRUE)))]
  text_colour <- function(fill) {
    rgb <- grDevices::col2rgb(fill)/255
    # Linearised sRGB contrast, ensuring labels remain readable.
    rgb <- ifelse(rgb <= .04045,rgb/12.92,((rgb+.055)/1.055)^2.4)
    lum <- sum(rgb * c(.2126,.7152,.0722))
    if (lum < .179) "#FFFFFF" else ink
  }
  draw_D <- function() {
    grid::grid.newpage()
    panel_letter("D")
    nr <- nrow(dr)
    top <- .908; bottom <- .115
    gap <- .010
    rh <- (top-bottom-gap)/nr
    yy <- top - (seq_len(nr)-.5)*rh - ifelse(dr$Tier==2,gap,0)
    x_left <- .435; cw <- .129
    xx <- x_left + (seq_len(4)-.5)*cw
    txt("Four-module network proximity",.50,.976,size=11,bold=TRUE)
    txt(paste0(fmt(nr)," drugs; ",fmt(length(unique(dr$Network_set_ID)))," distinct network target sets"),
        .50,.950,size=8,col=muted)
    for (j in seq_len(4)) txt(mod_lab[j],xx[j],.928,size=8.6,bold=(j==1))
    txt("Drug",.418,.928,size=8.6,bold=TRUE,just="right")
    # Thin tier strips and centred labels, no row clustering.
    for (k in c(1,2)) {
      idx <- which(dr$Tier==k)
      if (!length(idx)) next
      cy <- mean(range(yy[idx])); h <- length(idx)*rh
      rect(.075,cy,.012,h-.001,if(k==1) tier1_col else tier2_col,NA,0)
      txt(paste0("Tier ",k," (n = ",length(idx),")"),.037,cy,
          size=8.4,bold=TRUE,col=if(k==1) tier1_col else muted,rot=90)
    }
    for(i in seq_len(nr)) {
      txt(dr$Drug_name[i],.418,yy[i],size=8.0,just="right")
      for(j in seq_len(4)) {
        f <- colour(zz[i,j]); tc <- text_colour(f)
        rect(xx[j],yy[i],cw-.002,rh-.0009,f,"white",.35)
        txt(paste0(sprintf("%.2f",zz[i,j]),if(pass[i,j]) "*" else ""),
            xx[j],yy[i],size=8.0,col=tc)
      }
    }
    # A thin border highlights the primary module without modifying any Z.
    for(k in c(1,2)) {
      idx <- which(dr$Tier==k)
      if(length(idx)) rect(xx[1],mean(range(yy[idx])),cw,length(idx)*rh,NA,blue,.8)
    }
    # Compact diverging colour scale and explicit significance definition.
    lx <- .435; lw <- .516; ly <- .078; lh <- .012
    for(i in seq_along(pal)) rect(lx+(i-.5)*lw/length(pal),ly,
                                 lw/length(pal)+.0001,lh,pal[i],NA,0)
    txt("Network proximity Z-score",lx+lw/2,.095,size=8,bold=TRUE)
    ticks <- seq(-lim,lim,length.out=5)
    for(v in ticks) {
      x <- lx+(v+lim)/(2*lim)*lw
      seg(x,ly-lh/2,x,ly-lh/2-.003,col=muted,lwd=.55)
      txt(format(v,trim=TRUE),x,.059,size=7.3,col=muted)
    }
    txt("* Z < -1.5 and empirical P < 0.05 (exploratory; not FDR significance)",
        .99,.034,size=7.5,col=muted,just="right")
    if (all(ff >= .05)) txt("No displayed drug-module test met module-wise FDR < 0.05.",
        .99,.016,size=7.5,col=muted,just="right")
  }

  # Source data: include complete original values, exact flags, FDR and ties.
  write.csv(data.frame(Stage=c("Network-evaluable drugs","Distinct network target sets",
    "Meta-AD supported","Meta-AD not supported","Tier 1","Tier 2","Tier 3","Tier 4","Tier 1 + Tier 2"),
    N=c(n_all,n_sets,n_meta,n_all-n_meta,n_t1,n_t2,n_t3,n_t4,n_keep)),
    file.path(out_dir,"Panel_C_plot_data.csv"),row.names=FALSE)
  plot_cols <- unique(c("DrugBank_ID","Drug_name","Drug_type","Network_set_ID",
                        "Priority_rank","Tier","N_LCC_targets",z_col,p_col,fdr_col,pass_col))
  plot_cols <- intersect(plot_cols,names(dr))
  write.csv(dr[,plot_cols,drop=FALSE],file.path(out_dir,"Panel_D_plot_data.csv"),row.names=FALSE)
  export("Panel_C_drug_prioritization",draw_C,width=5.8,height=4.8)
  export("Panel_D_four_module_Z_heatmap",draw_D,width=6.3,height=max(8.7,2.0+.20*nrow(dr)))
  writeLines(c(paste("Input:",run_dir),
               paste("Input MD5:",paste(tools::md5sum(c(f_drugs,f_counts,f_modules)),collapse="; ")),
               "All Tier 1/2 drugs retained; no pharmacological filtering.",
               "Panel D stars indicate Z < -1.5 AND empirical P < 0.05, not BH-FDR.",
               "PDF: vector; PNG: 600 dpi; panels exported separately.",
               capture.output(sessionInfo())),file.path(out_dir,"Figure_provenance.txt"))
  cat("\nFigures complete.\n",out_dir,"\n",sep="")
  invisible(dr)
}
main()
