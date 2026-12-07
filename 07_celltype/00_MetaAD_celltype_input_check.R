
# ==============================================================================
# Meta-AD cell-type specificity analysis
# Step 00: Input data inspection
#
# Dataset: GSE268609
# Reference group: HA
# Signature: 109 genes (15 UP and 94 DOWN)
# Background: 14,533 meta-analysis genes
#
# Inspection only:
# No EWCE enrichment
# No differential expression
# No clustering
# No modification of original RDS
# ==============================================================================


# ==============================================================================
# 0. Configuration
# ==============================================================================

options(stringsAsFactors = FALSE)
options(timeout = 1200)

candidate_dirs <- c(
  "D:/My Desktop/drug/6.celltype",
  "D:/My Desktop/drug/5.function"
)

required_files <- c(
  "hgnc_complete_set.txt",
  "meta_all_genes.csv",
  "signature_candidates.csv"
)

valid_dirs <- candidate_dirs[
  vapply(
    candidate_dirs,
    function(d) {
      all(file.exists(file.path(d, required_files)))
    },
    logical(1)
  )
]

if (length(valid_dirs) == 0L) {
  stop(
    "Cannot locate the three Meta-AD input files. ",
    "Please specify base_dir manually."
  )
}

base_dir <- valid_dirs[1]

seurat_dir <- paste0(
  "D:/My Desktop/KCC2.singlecell/",
  "1.analysis/2Seurat"
)

rds_file <- file.path(
  seurat_dir,
  "GSE268609_seurat_object.rds"
)

clinical_file <- file.path(
  seurat_dir,
  "GSE268609_39sample_clinical_matched.csv"
)

signature_file <- file.path(
  base_dir,
  "signature_candidates.csv"
)

meta_file <- file.path(
  base_dir,
  "meta_all_genes.csv"
)

hgnc_file <- file.path(
  base_dir,
  "hgnc_complete_set.txt"
)

out_dir <- file.path(
  base_dir,
  "00_input_check"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(rds_file),
  file.exists(clinical_file),
  file.exists(signature_file),
  file.exists(meta_file),
  file.exists(hgnc_file)
)

cat("\n===== WORKING DIRECTORY =====\n")
print(base_dir)

cat("\n===== INPUT FILES =====\n")

input_files <- c(
  rds_file,
  clinical_file,
  signature_file,
  meta_file,
  hgnc_file
)

file_summary <- data.frame(
  File = basename(input_files),
  Path = input_files,
  Size_MB = file.info(input_files)$size / 1024^2
)

print(file_summary, row.names = FALSE)

write.csv(
  file_summary,
  file.path(out_dir, "00_Input_files.csv"),
  row.names = FALSE
)


# ==============================================================================
# 1. Packages
# ==============================================================================

packages <- c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "data.table"
)

for (p in packages) {
  
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}

suppressPackageStartupMessages({
  
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  
})

cat("\n===== PACKAGE VERSIONS =====\n")

package_versions <- data.frame(
  Package = packages,
  Version = vapply(
    packages,
    function(p) {
      as.character(packageVersion(p))
    },
    character(1)
  )
)

print(package_versions)


# ==============================================================================
# 2. Meta-analysis inputs
# ==============================================================================

cat("\n===== META-AD INPUTS =====\n")

signature <- fread(
  signature_file,
  data.table = FALSE
)

meta_all <- fread(
  meta_file,
  data.table = FALSE
)

hgnc <- fread(
  hgnc_file,
  data.table = FALSE
)

cat("\nSignature dimensions:\n")
print(dim(signature))

cat("\nSignature columns:\n")
print(colnames(signature))

cat("\nMeta-analysis dimensions:\n")
print(dim(meta_all))

cat("\nMeta-analysis columns:\n")
print(colnames(meta_all))

cat("\nHGNC dimensions:\n")
print(dim(hgnc))

cat("\nHGNC columns:\n")
print(colnames(hgnc))

required_meta_cols <- c(
  "HGNC_ID",
  "gene_symbol",
  "Meta_log2FC"
)

stopifnot(
  all(required_meta_cols %in% names(signature)),
  all(required_meta_cols %in% names(meta_all)),
  nrow(signature) == 109L,
  nrow(meta_all) == 14533L,
  !anyNA(signature$HGNC_ID),
  !anyNA(meta_all$HGNC_ID),
  !anyDuplicated(signature$HGNC_ID),
  !anyDuplicated(meta_all$HGNC_ID),
  all(signature$HGNC_ID %in% meta_all$HGNC_ID),
  all(is.finite(signature$Meta_log2FC))
)

signature$Direction <- ifelse(
  signature$Meta_log2FC > 0,
  "UP",
  "DOWN"
)

stopifnot(
  sum(signature$Meta_log2FC > 0) == 15L,
  sum(signature$Meta_log2FC < 0) == 94L
)

# Check agreement with complete meta-analysis table

meta_idx <- match(
  signature$HGNC_ID,
  meta_all$HGNC_ID
)

stopifnot(
  isTRUE(all.equal(
    signature$Meta_log2FC,
    meta_all$Meta_log2FC[meta_idx],
    tolerance = 1e-7
  ))
)

cat("\nSignature direction:\n")
print(table(signature$Direction))

stopifnot(
  all(c(
    "hgnc_id",
    "symbol",
    "ensembl_gene_id",
    "entrez_id",
    "locus_group"
  ) %in% names(hgnc))
)

input_summary <- data.frame(
  Dataset = c(
    "Signature",
    "UP",
    "DOWN",
    "Meta_background",
    "HGNC"
  ),
  N = c(
    nrow(signature),
    sum(signature$Direction == "UP"),
    sum(signature$Direction == "DOWN"),
    nrow(meta_all),
    nrow(hgnc)
  )
)

fwrite(
  input_summary,
  file.path(out_dir, "01_Meta_input_summary.csv")
)


# ==============================================================================
# 3. Read clinical metadata
# ==============================================================================

cat("\n===== CLINICAL METADATA =====\n")

clinical <- fread(
  clinical_file,
  data.table = FALSE
)

print(dim(clinical))
print(colnames(clinical))

stopifnot(
  all(c(
    "orig.ident",
    "Group_RDS",
    "n_nuclei",
    "Age",
    "Sex"
  ) %in% names(clinical)),
  nrow(clinical) == 39L,
  !anyDuplicated(clinical$orig.ident)
)

clinical$orig.ident <- as.character(
  clinical$orig.ident
)

cat("\nClinical group counts:\n")
print(table(clinical$Group_RDS))

cat("\nClinical missing values:\n")
print(colSums(is.na(clinical)))

cat("\nHA samples:\n")

clinical_HA <- clinical[
  clinical$Group_RDS == "HA",
  ,
  drop = FALSE
]

print(
  clinical_HA[, c(
    "orig.ident",
    "Age",
    "Sex",
    "n_nuclei"
  )],
  row.names = FALSE
)

stopifnot(nrow(clinical_HA) == 9L)

fwrite(
  clinical_HA,
  file.path(out_dir, "02_HA_clinical_metadata.csv")
)


# ==============================================================================
# 4. Read original Seurat object
# ==============================================================================

cat("\n===== READ SEURAT OBJECT =====\n")

obj <- readRDS(rds_file)

stopifnot(inherits(obj, "Seurat"))

print(obj)

cat("\nObject class:\n")
print(class(obj))

cat("\nSeurat object version:\n")
print(obj@version)

cat("\nObject dimensions:\n")
print(dim(obj))

cat("\nObject size in GB:\n")
print(
  as.numeric(object.size(obj)) / 1024^3
)

cat("\nAvailable assays:\n")
print(Assays(obj))

cat("\nDefault assay:\n")
print(DefaultAssay(obj))

cat("\nAvailable reductions:\n")
print(Reductions(obj))

cat("\nMetadata columns:\n")
print(colnames(obj@meta.data))

stopifnot("RNA" %in% Assays(obj))

rna <- obj[["RNA"]]

cat("\nRNA assay class:\n")
print(class(rna))

cat("\nRNA assay dimensions:\n")
print(dim(rna))

# Check Seurat v4 / v5 assay structure

if (inherits(rna, "Assay5")) {
  
  layer_names <- SeuratObject::Layers(rna)
  
} else {
  
  layer_names <- intersect(
    c("counts", "data", "scale.data"),
    slotNames(rna)
  )
}

cat("\nRNA layers / slots:\n")
print(layer_names)

object_summary <- c(
  paste("Object class:", paste(class(obj), collapse = ", ")),
  paste("Object version:", obj@version),
  paste("Object features:", nrow(obj)),
  paste("Object cells:", ncol(obj)),
  paste("Assays:", paste(Assays(obj), collapse = ", ")),
  paste("RNA class:", paste(class(rna), collapse = ", ")),
  paste("RNA features:", nrow(rna)),
  paste("RNA cells:", ncol(rna)),
  paste("RNA layers:", paste(layer_names, collapse = ", ")),
  paste(
    "Metadata columns:",
    paste(colnames(obj@meta.data), collapse = ", ")
  )
)

writeLines(
  object_summary,
  file.path(out_dir, "03_Seurat_object_summary.txt")
)


# ==============================================================================
# 5. Inspect RNA expression layers
#
# Do not convert the complete sparse matrix into a dense matrix.
# ==============================================================================

cat("\n===== RNA EXPRESSION LAYERS =====\n")

inspect_layer <- function(layer) {
  
  if (inherits(rna, "Assay5")) {
    
    m <- SeuratObject::LayerData(
      rna,
      layer = layer
    )
    
  } else {
    
    m <- methods::slot(rna, layer)
  }
  
  data.frame(
    Layer = layer,
    Class = paste(class(m), collapse = ";"),
    N_features = nrow(m),
    N_cells = ncol(m),
    Sparse_matrix = inherits(m, "sparseMatrix"),
    Size_MB = as.numeric(object.size(m)) / 1024^2
  )
}

layer_summary <- do.call(
  rbind,
  lapply(layer_names, inspect_layer)
)

print(layer_summary, row.names = FALSE)

fwrite(
  layer_summary,
  file.path(out_dir, "04_RNA_layer_summary.csv")
)

# Inspect RNA gene IDs

rna_features <- rownames(rna)

stopifnot(
  !is.null(rna_features),
  !anyDuplicated(rna_features)
)

cat("\nFirst 30 RNA feature IDs:\n")
print(head(rna_features, 30))

ensembl_fraction <- mean(
  grepl(
    "^ENSG[0-9]+(\\.[0-9]+)?$",
    rna_features
  )
)

entrez_fraction <- mean(
  grepl("^[0-9]+$", rna_features)
)

symbol_fraction <- mean(
  rna_features %in% hgnc$symbol
)

id_summary <- data.frame(
  ID_type = c(
    "Ensembl",
    "Entrez",
    "HGNC_approved_symbol"
  ),
  Fraction = c(
    ensembl_fraction,
    entrez_fraction,
    symbol_fraction
  )
)

print(id_summary)

fwrite(
  id_summary,
  file.path(out_dir, "05_Gene_ID_type_summary.csv")
)


# ==============================================================================
# 6. Check RDS sample metadata
# ==============================================================================

cat("\n===== RDS SAMPLE METADATA =====\n")

md <- obj@meta.data

stopifnot(
  all(c(
    "orig.ident",
    "Group",
    "Cluster"
  ) %in% names(md)),
  identical(
    rownames(md),
    colnames(obj)
  )
)

md$orig.ident <- as.character(md$orig.ident)
md$Group <- as.character(md$Group)
md$Cluster <- as.character(md$Cluster)

stopifnot(
  !anyNA(md$orig.ident),
  !anyNA(md$Group),
  !anyNA(md$Cluster),
  all(nzchar(md$orig.ident)),
  all(nzchar(md$Group)),
  all(nzchar(md$Cluster))
)

cat("\nRDS sample IDs:\n")
print(sort(unique(md$orig.ident)))

cat("\nRDS group cell counts:\n")
print(table(md$Group))

cat("\nRDS cell types:\n")
print(sort(table(md$Cluster), decreasing = TRUE))

sample_info <- unique(
  md[, c("orig.ident", "Group")]
)

stopifnot(
  !anyDuplicated(sample_info$orig.ident),
  nrow(sample_info) == 39L
)

sample_info$N_cells_RDS <- as.integer(
  table(md$orig.ident)[sample_info$orig.ident]
)

i <- match(
  sample_info$orig.ident,
  clinical$orig.ident
)

sample_info$Group_clinical <-
  clinical$Group_RDS[i]

sample_info$N_cells_clinical <-
  clinical$n_nuclei[i]

sample_info$Age <- clinical$Age[i]
sample_info$Sex <- clinical$Sex[i]

sample_info$Group_match <-
  sample_info$Group ==
  sample_info$Group_clinical

sample_info$Cell_count_match <-
  sample_info$N_cells_RDS ==
  sample_info$N_cells_clinical

sample_info <- sample_info[
  order(as.numeric(sample_info$orig.ident)),
  ,
  drop = FALSE
]

cat("\nRDS versus clinical sample matching:\n")
print(sample_info, row.names = FALSE)

fwrite(
  sample_info,
  file.path(out_dir, "06_Sample_matching_audit.csv")
)

cat("\nGroup matching:\n")
print(table(
  sample_info$Group_match,
  useNA = "always"
))

cat("\nCell count matching:\n")
print(table(
  sample_info$Cell_count_match,
  useNA = "always"
))

stopifnot(
  setequal(
    md$orig.ident,
    clinical$orig.ident
  ),
  all(sample_info$Group_match)
)


# ==============================================================================
# 7. Cell-type coverage: all samples and HA reference
# ==============================================================================

cat("\n===== CELL-TYPE COVERAGE =====\n")

all_celltype_summary <- as.data.frame(
  table(md$Cluster)
)

names(all_celltype_summary) <- c(
  "Celltype",
  "N_cells"
)

all_celltype_summary$Percent <-
  100 * all_celltype_summary$N_cells /
  sum(all_celltype_summary$N_cells)

print(all_celltype_summary, row.names = FALSE)

fwrite(
  all_celltype_summary,
  file.path(out_dir, "07_All_celltype_summary.csv")
)

# All 39 sample-by-cell-type counts

all_coverage <- table(
  md$orig.ident,
  md$Cluster
)

write.csv(
  as.data.frame.matrix(all_coverage),
  file.path(out_dir, "08_All_sample_celltype_counts.csv")
)

# HA reference

ha_ids <- clinical_HA$orig.ident

md_HA <- md[
  md$orig.ident %in% ha_ids &
    md$Group == "HA",
  ,
  drop = FALSE
]

cat("\nHA reference nuclei:\n")
print(nrow(md_HA))

cat("\nHA reference samples:\n")
print(length(unique(md_HA$orig.ident)))

stopifnot(
  setequal(
    unique(md_HA$orig.ident),
    ha_ids
  )
)

# Include all original cell types, even when absent from HA

ha_coverage <- table(
  factor(
    md_HA$orig.ident,
    levels = ha_ids
  ),
  factor(
    md_HA$Cluster,
    levels = sort(unique(md$Cluster))
  )
)

cat("\nHA sample-by-cell-type coverage:\n")
print(ha_coverage)

write.csv(
  as.data.frame.matrix(ha_coverage),
  file.path(out_dir, "09_HA_sample_celltype_counts.csv")
)

# Predefined minimum:
# >= 20 nuclei per sample-cell-type
# >= 5 eligible HA samples per cell type

min_cells <- 20L
min_samples <- 5L

celltype_summary <- data.frame(
  Celltype = colnames(ha_coverage),
  N_HA_cells = colSums(ha_coverage),
  N_HA_samples_present = colSums(ha_coverage > 0),
  N_HA_samples_ge20 = colSums(
    ha_coverage >= min_cells
  ),
  Median_cells_per_HA_sample = apply(
    ha_coverage,
    2,
    median
  ),
  Min_cells_per_HA_sample = apply(
    ha_coverage,
    2,
    min
  ),
  Max_cells_per_HA_sample = apply(
    ha_coverage,
    2,
    max
  )
)

celltype_summary$Eligible <-
  celltype_summary$N_HA_samples_ge20 >= min_samples

celltype_summary$Eligible_reference_cells <-
  colSums(
    ha_coverage * (ha_coverage >= min_cells)
  )

celltype_summary$Eligible_reference_cells[
  !celltype_summary$Eligible
] <- 0L

cat("\n===== HA CELL-TYPE ELIGIBILITY =====\n")

print(celltype_summary, row.names = FALSE)

fwrite(
  celltype_summary,
  file.path(out_dir, "10_HA_celltype_eligibility.csv")
)

cat("\nEligible cell types:\n")

print(
  celltype_summary$Celltype[
    celltype_summary$Eligible
  ]
)

cat("\nNon-eligible cell types:\n")

print(
  celltype_summary$Celltype[
    !celltype_summary$Eligible
  ]
)


# ==============================================================================
# 8. RNA feature-to-HGNC mapping
#
# Based on the actual RNA feature identifiers.
# No ambiguous mappings are accepted.
# ==============================================================================

cat("\n===== RNA FEATURE MAPPING =====\n")

anno <- hgnc[
  !is.na(hgnc$locus_group) &
    hgnc$locus_group == "protein-coding gene",
  c(
    "hgnc_id",
    "symbol",
    "ensembl_gene_id",
    "entrez_id"
  ),
  drop = FALSE
]

anno$hgnc_id <- as.character(anno$hgnc_id)
anno$symbol <- as.character(anno$symbol)
anno$ensembl_gene_id <- as.character(
  anno$ensembl_gene_id
)
anno$entrez_id <- as.character(anno$entrez_id)

feature_map <- data.frame(
  RNA_feature = rna_features,
  Clean_feature = rna_features,
  HGNC_ID = NA_character_,
  gene_symbol = NA_character_,
  Mapping_status = "Unmapped"
)

if (ensembl_fraction > 0.8) {
  
  id_type <- "Ensembl"
  
  feature_map$Clean_feature <- sub(
    "\\.[0-9]+$",
    "",
    rna_features
  )
  
  key_col <- "ensembl_gene_id"
  
} else if (symbol_fraction > 0.5) {
  
  id_type <- "Symbol"
  key_col <- "symbol"
  
} else if (entrez_fraction > 0.8) {
  
  id_type <- "Entrez"
  key_col <- "entrez_id"
  
} else {
  
  stop(
    "RNA feature identifier type is unclear. ",
    "Inspect 05_Gene_ID_type_summary.csv before proceeding."
  )
}

cat("\nDetected RNA identifier type:\n")
print(id_type)

anno <- unique(
  anno[
    !is.na(anno[[key_col]]) &
      nzchar(anno[[key_col]]),
    ,
    drop = FALSE
  ]
)

ambiguous <- duplicated(anno[[key_col]]) |
  duplicated(
    anno[[key_col]],
    fromLast = TRUE
  )

ambiguous_keys <- unique(
  anno[[key_col]][ambiguous]
)

anno <- anno[
  !ambiguous,
  ,
  drop = FALSE
]

i <- match(
  feature_map$Clean_feature,
  anno[[key_col]]
)

feature_map$HGNC_ID <- anno$hgnc_id[i]
feature_map$gene_symbol <- anno$symbol[i]

feature_map$Mapping_status[
  !is.na(feature_map$HGNC_ID)
] <- "Mapped"

feature_map$Mapping_status[
  feature_map$Clean_feature %in% ambiguous_keys
] <- "Ambiguous annotation"

# Multiple RNA features mapped to the same HGNC ID

mapped_idx <- which(
  feature_map$Mapping_status == "Mapped"
)

mapped_ids <- feature_map$HGNC_ID[mapped_idx]

duplicate_ids <- unique(
  mapped_ids[
    duplicated(mapped_ids) |
      duplicated(mapped_ids, fromLast = TRUE)
  ]
)

feature_map$Mapping_status[
  feature_map$HGNC_ID %in% duplicate_ids
] <- "Multiple RNA features per HGNC"

cat("\nRNA mapping summary:\n")
print(table(feature_map$Mapping_status))

fwrite(
  feature_map,
  file.path(out_dir, "11_RNA_HGNC_mapping_audit.csv")
)

unique_map <- feature_map[
  feature_map$Mapping_status == "Mapped",
  ,
  drop = FALSE
]

stopifnot(
  !anyDuplicated(unique_map$HGNC_ID),
  !anyDuplicated(unique_map$RNA_feature)
)


# ==============================================================================
# 9. Meta-AD and background gene mapping
# ==============================================================================

cat("\n===== META-AD GENE COVERAGE =====\n")

make_mapping_audit <- function(dat) {
  
  out <- dat[, c(
    "HGNC_ID",
    "gene_symbol",
    "Meta_log2FC"
  )]
  
  i <- match(
    out$HGNC_ID,
    unique_map$HGNC_ID
  )
  
  out$RNA_feature <- unique_map$RNA_feature[i]
  
  out$Mapped <- !is.na(
    out$RNA_feature
  )
  
  out$Direction <- ifelse(
    out$Meta_log2FC > 0,
    "UP",
    "DOWN"
  )
  
  out
}

signature_audit <- make_mapping_audit(
  signature
)

background_audit <- make_mapping_audit(
  meta_all
)

cat("\nSignature mapping:\n")

print(table(
  signature_audit$Direction,
  signature_audit$Mapped
))

cat("\nBackground mapping:\n")

print(table(background_audit$Mapped))

fwrite(
  signature_audit,
  file.path(out_dir, "12_Meta109_mapping_audit.csv")
)

fwrite(
  background_audit,
  file.path(out_dir, "13_Background_mapping_audit.csv")
)

cat("\nUnmapped signature genes:\n")

print(
  signature_audit[
    !signature_audit$Mapped,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)


# ==============================================================================
# 10. Inspect the 11 synaptic vesicle-related genes
# ==============================================================================

cat("\n===== SYNAPTIC VESICLE GENES =====\n")

vesicle_genes <- c(
  "ATP6V1A",
  "NAPB",
  "NECAP1",
  "PPP3R1",
  "RAB3B",
  "SH3GL2",
  "SLC17A6",
  "SNAP25",
  "SV2B",
  "SYT1",
  "SYT4"
)

j <- match(
  vesicle_genes,
  signature_audit$gene_symbol
)

vesicle_audit <- data.frame(
  Gene = vesicle_genes,
  HGNC_ID = signature_audit$HGNC_ID[j],
  Meta_log2FC = signature_audit$Meta_log2FC[j],
  RNA_feature = signature_audit$RNA_feature[j],
  In_signature = !is.na(j),
  Mapped = !is.na(signature_audit$RNA_feature[j])
)

print(vesicle_audit, row.names = FALSE)

fwrite(
  vesicle_audit,
  file.path(out_dir, "14_Vesicle11_mapping_audit.csv")
)


# ==============================================================================
# 11. Inspect raw counts and actual HA gene detection
#
# Only proceed when there is one complete counts layer.
# Split Seurat v5 layers are reported rather than silently joined.
# ==============================================================================

cat("\n===== RAW COUNTS INSPECTION =====\n")

count_layers <- grep(
  "^counts($|\\.)",
  layer_names,
  value = TRUE
)

cat("\nDetected count layers:\n")
print(count_layers)

can_check_counts <- length(count_layers) == 1L

if (can_check_counts) {
  
  if (inherits(rna, "Assay5")) {
    
    counts <- SeuratObject::LayerData(
      rna,
      layer = count_layers[1]
    )
    
  } else {
    
    counts <- methods::slot(rna, "counts")
  }
  
  can_check_counts <-
    nrow(counts) > 0L &&
    ncol(counts) > 0L &&
    all(rownames(md_HA) %in% colnames(counts)) &&
    all(rna_features %in% rownames(counts))
}

if (!can_check_counts) {
  
  cat(
    "\nCounts are missing, incomplete or split across layers.",
    "\nExpression detection check is deferred.",
    "\nSee 04_RNA_layer_summary.csv.\n"
  )
  
} else {
  
  cat("\nCounts matrix class:\n")
  print(class(counts))
  
  cat("\nCounts dimensions:\n")
  print(dim(counts))
  
  cat("\nFirst gene IDs:\n")
  print(head(rownames(counts), 10))
  
  cat("\nFirst cell IDs:\n")
  print(head(colnames(counts), 5))
  
  # Sample matrix values without dense conversion
  
  if (inherits(counts, "sparseMatrix")) {
    
    if ("x" %in% slotNames(counts)) {
      
      nonzero_values <- counts@x
      
      cat("\nNonzero count value range:\n")
      
      if (length(nonzero_values) > 0L) {
        
        print(range(nonzero_values))
        
        cat(
          "Negative values:",
          sum(nonzero_values < 0),
          "\n"
        )
        
        cat(
          "Non-integer values:",
          sum(
            abs(
              nonzero_values -
                round(nonzero_values)
            ) > 1e-8
          ),
          "\n"
        )
      }
    }
  }
  
  small_counts <- as.matrix(
    counts[
      seq_len(min(10L, nrow(counts))),
      seq_len(min(5L, ncol(counts))),
      drop = FALSE
    ]
  )
  
  cat("\nSmall expression matrix preview:\n")
  print(small_counts)
  
  # Eligible HA sample-cell-type combinations
  
  eligible_celltypes <- celltype_summary$Celltype[
    celltype_summary$Eligible
  ]
  
  ha_dt <- as.data.table(md_HA)
  
  ha_dt[, Cell_barcode := rownames(md_HA)]
  
  ha_dt[, N_cells_sample_celltype := .N,
        by = .(orig.ident, Cluster)]
  
  ha_dt[, Eligible_combination :=
          Cluster %in% eligible_celltypes &
          N_cells_sample_celltype >= min_cells]
  
  ref_md <- ha_dt[
    Eligible_combination == TRUE
  ]
  
  cat("\nEligible reference cells:\n")
  print(nrow(ref_md))
  
  ref_summary <- data.frame(
    HA_total_nuclei = nrow(md_HA),
    Eligible_reference_nuclei = nrow(ref_md),
    Eligible_celltypes = length(eligible_celltypes)
  )
  
  fwrite(
    ref_summary,
    file.path(out_dir, "15_Reference_coverage_summary.csv")
  )
  
  if (nrow(ref_md) > 0L) {
    
    mapped_features <- background_audit$RNA_feature[
      background_audit$Mapped
    ]
    
    stopifnot(
      all(mapped_features %in% rownames(counts))
    )
    
    # Only calculate detection in eligible reference nuclei.
    # Maintain sparse matrix format.
    
    detected_n <- Matrix::rowSums(
      counts[
        mapped_features,
        ref_md$Cell_barcode,
        drop = FALSE
      ] > 0
    )
    
    detection_table <- data.frame(
      RNA_feature = mapped_features,
      Detected_nuclei = as.numeric(detected_n),
      Total_reference_nuclei = nrow(ref_md),
      Detection_percent =
        100 * as.numeric(detected_n) / nrow(ref_md)
    )
    
    fwrite(
      detection_table,
      file.path(out_dir, "16_Background_HA_detection.csv")
    )
    
    # Attach detection information to signature
    
    k <- match(
      signature_audit$RNA_feature,
      detection_table$RNA_feature
    )
    
    signature_audit$Detected_nuclei <-
      detection_table$Detected_nuclei[k]
    
    signature_audit$Detection_percent <-
      detection_table$Detection_percent[k]
    
    signature_audit$Detected_in_HA <-
      signature_audit$Mapped &
      !is.na(signature_audit$Detected_nuclei) &
      signature_audit$Detected_nuclei > 0
    
    cat("\nSignature gene detection in HA:\n")
    
    print(table(
      signature_audit$Direction,
      signature_audit$Detected_in_HA
    ))
    
    fwrite(
      signature_audit,
      file.path(
        out_dir,
        "17_Meta109_HA_detection.csv"
      )
    )
    
    # Detection of 11 vesicle genes
    
    k <- match(
      vesicle_audit$RNA_feature,
      detection_table$RNA_feature
    )
    
    vesicle_audit$Detected_nuclei <-
      detection_table$Detected_nuclei[k]
    
    vesicle_audit$Detection_percent <-
      detection_table$Detection_percent[k]
    
    cat("\n11 vesicle genes in HA reference:\n")
    
    print(vesicle_audit, row.names = FALSE)
    
    fwrite(
      vesicle_audit,
      file.path(
        out_dir,
        "18_Vesicle11_HA_detection.csv"
      )
    )
    
    # Per-cell-type gene detection
    # These are descriptive checks, not EWCE results.
    
    check_features <- signature_audit$RNA_feature[
      signature_audit$Mapped
    ]
    
    detection_by_celltype <- lapply(
      eligible_celltypes,
      function(ct) {
        
        cells <- ref_md$Cell_barcode[
          ref_md$Cluster == ct
        ]
        
        n_detected <- Matrix::rowSums(
          counts[
            check_features,
            cells,
            drop = FALSE
          ] > 0
        )
        
        data.frame(
          RNA_feature = check_features,
          Celltype = ct,
          N_cells = length(cells),
          Detected_nuclei = as.numeric(n_detected),
          Detection_percent =
            100 * as.numeric(n_detected) /
            length(cells)
        )
      }
    )
    
    detection_by_celltype <- rbindlist(
      detection_by_celltype
    )
    
    detection_by_celltype$gene_symbol <-
      signature_audit$gene_symbol[
        match(
          detection_by_celltype$RNA_feature,
          signature_audit$RNA_feature
        )
      ]
    
    fwrite(
      detection_by_celltype,
      file.path(
        out_dir,
        "19_Meta109_detection_by_celltype.csv"
      )
    )
  }
}


# ==============================================================================
# 12. Check EWCE package availability and function interfaces
#
# Do not install EWCE or run enrichment in this inspection step.
# ==============================================================================

cat("\n===== EWCE PACKAGE CHECK =====\n")

if (requireNamespace("EWCE", quietly = TRUE)) {
  
  cat("\nEWCE version:\n")
  print(packageVersion("EWCE"))
  
  functions_to_check <- c(
    "generate_celltype_data",
    "bootstrap_enrichment_test",
    "ewce_plot"
  )
  
  ewce_info <- capture.output({
    
    cat(
      "EWCE version:",
      as.character(packageVersion("EWCE")),
      "\n"
    )
    
    for (fn in functions_to_check) {
      
      cat("\nFunction:", fn, "\n")
      
      if (fn %in% getNamespaceExports("EWCE")) {
        
        print(
          formals(
            getExportedValue("EWCE", fn)
          )
        )
        
      } else {
        
        cat("Not exported in this version.\n")
      }
    }
  })
  
  cat(paste(ewce_info, collapse = "\n"))
  
  writeLines(
    ewce_info,
    file.path(out_dir, "20_EWCE_function_interfaces.txt")
  )
  
} else {
  
  cat("\nEWCE is not installed yet.\n")
  
  writeLines(
    "EWCE is not installed. Installation deferred.",
    file.path(out_dir, "20_EWCE_function_interfaces.txt")
  )
}


# ==============================================================================
# 13. Reproducibility
# ==============================================================================

fwrite(
  package_versions,
  file.path(out_dir, "Package_versions.csv")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)


# ==============================================================================
# 14. Final report
# ==============================================================================

cat("\n")
cat("============================================================\n")
cat("          META-AD INPUT INSPECTION COMPLETED                \n")
cat("============================================================\n")

cat("\n[1] Seurat object dimensions:\n")
print(dim(obj))

cat("\n[2] RNA assay dimensions:\n")
print(dim(rna))

cat("\n[3] RNA assay layers:\n")
print(layer_summary, row.names = FALSE)

cat("\n[4] Sample groups:\n")
print(table(sample_info$Group))

cat("\n[5] HA cell-type eligibility:\n")
print(celltype_summary, row.names = FALSE)

cat("\n[6] Meta109 mapping:\n")
print(table(
  signature_audit$Direction,
  signature_audit$Mapped
))

cat("\n[7] Background gene mapping:\n")
print(table(background_audit$Mapped))

cat("\n[8] Eleven vesicle genes:\n")
print(vesicle_audit, row.names = FALSE)

cat("\n[9] Unmapped Meta-AD genes:\n")
print(
  signature_audit[
    !signature_audit$Mapped,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\n[10] Counts inspection completed:\n")
print(can_check_counts)

cat("\nAll inspection results saved to:\n")
cat(out_dir, "\n")

cat("\nNo EWCE enrichment performed.\n")
cat("Original Seurat object not modified.\n")
cat("Original 109-gene signature retained.\n")
cat("============================================================\n")
