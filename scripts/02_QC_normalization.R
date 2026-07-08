# Script: 02_QC_normalization.R
# Purpose: Quality control and normalization of scRNA-seq data
# Date: 2026-06-26
# Input:  data/raw/{GSE_ID}/ (count matrices from GEO)
# Output: data/processed/{GSE_ID}_seurat_QC.rds

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

set.seed(42)

# ============================================================
# Configuration
# ============================================================
RAW_DIR   <- "../data/raw"
PROC_DIR  <- "../data/processed"
FIG_DIR   <- "../results/figures"
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR,  recursive = TRUE, showWarnings = FALSE)

# QC thresholds (adjust after inspecting violin plots)
QC_PARAMS <- list(
  min_features  = 200,     # minimum genes per cell
  max_features  = 6000,    # maximum genes (remove doublets)
  max_mt_pct    = 20,      # maximum mitochondrial %
  min_counts    = 500,     # minimum UMI counts
  max_counts    = 40000    # maximum UMI counts
)

# ============================================================
# Helper: Load 10X data from a directory
# ============================================================
load_10x <- function(data_dir, sample_name) {
  counts <- Read10X(data.dir = data_dir)
  seurat <- CreateSeuratObject(
    counts       = counts,
    project      = sample_name,
    min.cells    = 3,
    min.features = 200
  )
  seurat$sample <- sample_name
  return(seurat)
}

# ============================================================
# Helper: Run QC on a Seurat object
# ============================================================
run_qc <- function(seurat_obj, sample_name) {
  # Compute mitochondrial percentage
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

  # Compute ribosomal percentage (optional, useful for placenta)
  seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, pattern = "^RP[SL]")

  # Pre-QC violin plot
  p_pre <- VlnPlot(seurat_obj,
                   features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                   ncol = 3, pt.size = 0) +
    ggtitle(paste0(sample_name, " - Before QC"))
  ggsave(file.path(FIG_DIR, paste0(sample_name, "_pre_QC.pdf")),
         p_pre, width = 12, height = 5)

  # Filter cells
  n_before <- ncol(seurat_obj)
  seurat_obj <- subset(seurat_obj,
    subset = nFeature_RNA > QC_PARAMS$min_features &
             nFeature_RNA < QC_PARAMS$max_features &
             nCount_RNA   > QC_PARAMS$min_counts &
             nCount_RNA   < QC_PARAMS$max_counts &
             percent.mt   < QC_PARAMS$max_mt_pct
  )
  n_after <- ncol(seurat_obj)

  cat(sprintf("[%s] Cells: %d -> %d (removed %d = %.1f%%)\n",
              sample_name, n_before, n_after,
              n_before - n_after,
              (n_before - n_after) / n_before * 100))

  # Post-QC violin plot
  p_post <- VlnPlot(seurat_obj,
                    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                    ncol = 3, pt.size = 0) +
    ggtitle(paste0(sample_name, " - After QC"))
  ggsave(file.path(FIG_DIR, paste0(sample_name, "_post_QC.pdf")),
         p_post, width = 12, height = 5)

  return(seurat_obj)
}

# ============================================================
# Helper: Normalize and find variable features
# ============================================================
normalize_seurat <- function(seurat_obj, n_features = 2000) {
  seurat_obj <- NormalizeData(seurat_obj,
                               normalization.method = "LogNormalize",
                               scale.factor = 10000)
  seurat_obj <- FindVariableFeatures(seurat_obj,
                                      selection.method = "vst",
                                      nfeatures = n_features)
  return(seurat_obj)
}

# ============================================================
# Main: Process each dataset
# NOTE: Adjust paths after inspecting downloaded GEO files
# ============================================================

# Example for GSE173193 (update paths to match actual downloaded structure)
# Typical GEO 10X structure: {GSE_ID}/{GSM_ID}_barcodes.tsv.gz, etc.

datasets_config <- list(
  list(
    gse       = "GSE173193",
    samples   = list(
      "PE_sample1"      = file.path(RAW_DIR, "GSE173193/PE1/"),
      "PE_sample2"      = file.path(RAW_DIR, "GSE173193/PE2/"),
      "Control_sample1" = file.path(RAW_DIR, "GSE173193/Control1/"),
      "Control_sample2" = file.path(RAW_DIR, "GSE173193/Control2/")
    ),
    condition = c("PE", "PE", "Control", "Control")
  )
  # Add more datasets as they are downloaded and inspected
)

all_seurat_objects <- list()

for (ds in datasets_config) {
  gse_id <- ds$gse
  cat("\n==============================\n")
  cat("Processing:", gse_id, "\n")
  cat("==============================\n")

  seurat_list <- list()
  sample_names <- names(ds$samples)

  for (i in seq_along(ds$samples)) {
    sname <- sample_names[i]
    spath <- ds$samples[[i]]

    if (!dir.exists(spath)) {
      cat(sprintf("WARNING: Directory not found: %s (skipping)\n", spath))
      next
    }

    cat(sprintf("Loading sample: %s\n", sname))
    so <- load_10x(spath, sname)
    so$condition <- ds$condition[i]
    so$dataset   <- gse_id
    so <- run_qc(so, sname)
    so <- normalize_seurat(so)
    seurat_list[[sname]] <- so
  }

  if (length(seurat_list) == 0) {
    cat("No valid samples found for", gse_id, "- skipping merge\n")
    next
  }

  # Merge all samples from this dataset
  if (length(seurat_list) == 1) {
    merged <- seurat_list[[1]]
  } else {
    merged <- merge(seurat_list[[1]],
                    y = seurat_list[-1],
                    add.cell.ids = names(seurat_list),
                    project = gse_id)
  }

  # Save processed object
  out_file <- file.path(PROC_DIR, paste0(gse_id, "_seurat_QC.rds"))
  saveRDS(merged, out_file)
  cat(sprintf("Saved: %s\n", out_file))

  all_seurat_objects[[gse_id]] <- merged
}

cat("\n=== QC complete. Next: Run 03_clustering_annotation.R ===\n")
