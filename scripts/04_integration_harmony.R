# Script: 04_integration_harmony.R
# Purpose: Integrate multiple PE datasets using Harmony for batch correction
# Date: 2026-06-26
# Input:  data/processed/{GSE_ID}_seurat_annotated.rds (multiple datasets)
# Output: data/processed/integrated_PE_seurat.rds

library(Seurat)
library(harmony)
library(ggplot2)
library(dplyr)

set.seed(42)

PROC_DIR <- "../data/processed"
FIG_DIR  <- "../results/figures"

# ============================================================
# Load and merge datasets
# ============================================================
datasets_to_integrate <- c("GSE173193", "GSE174368")

seurat_list <- list()
for (gse_id in datasets_to_integrate) {
  f <- file.path(PROC_DIR, paste0(gse_id, "_seurat_annotated.rds"))
  if (file.exists(f)) {
    cat(sprintf("Loading: %s\n", gse_id))
    so <- readRDS(f)
    so$dataset <- gse_id
    seurat_list[[gse_id]] <- so
  } else {
    cat(sprintf("Not found, skipping: %s\n", gse_id))
  }
}

if (length(seurat_list) < 2) {
  stop("Need at least 2 datasets for integration. Check that files exist.")
}

# Find common variable features across datasets
# Use SelectIntegrationFeatures to get features present in all datasets
all_features <- lapply(seurat_list, VariableFeatures)
common_var_features <- Reduce(intersect, all_features)
cat(sprintf("Common variable features: %d\n", length(common_var_features)))

# Merge all datasets
merged <- merge(seurat_list[[1]],
                y = seurat_list[-1],
                project = "PE_integrated")

# Re-run normalization and variable feature selection on merged object
merged <- NormalizeData(merged)
merged <- FindVariableFeatures(merged, nfeatures = 3000)
merged <- ScaleData(merged, vars.to.regress = c("percent.mt", "nCount_RNA"))
merged <- RunPCA(merged, npcs = 50, verbose = FALSE)

# UMAP before Harmony (to show batch effect)
merged <- RunUMAP(merged, dims = 1:30, reduction.name = "umap.pca",
                  verbose = FALSE)
p_before <- DimPlot(merged, reduction = "umap.pca",
                    group.by = "dataset", pt.size = 0.1) +
  ggtitle("Before Harmony - colored by dataset")
ggsave(file.path(FIG_DIR, "integration_before_harmony.pdf"),
       p_before, width = 10, height = 8)

# Run Harmony batch correction
# Correct for both dataset and sample batch effects
merged <- RunHarmony(merged,
                     group.by.vars = c("dataset", "sample"),
                     reduction = "pca",
                     reduction.save = "harmony",
                     lambda = c(1, 1),
                     verbose = TRUE)

# UMAP after Harmony
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:30,
                  reduction.name = "umap.harmony", verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:30,
                         verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.5, verbose = FALSE)

# Visualization
p_after_dataset   <- DimPlot(merged, reduction = "umap.harmony",
                              group.by = "dataset",   pt.size = 0.1) +
  ggtitle("After Harmony - dataset")
p_after_condition <- DimPlot(merged, reduction = "umap.harmony",
                              group.by = "condition", pt.size = 0.1) +
  ggtitle("After Harmony - condition (PE vs Control)")
p_after_cluster   <- DimPlot(merged, reduction = "umap.harmony",
                              group.by = "seurat_clusters", label = TRUE, pt.size = 0.1) +
  ggtitle("After Harmony - clusters")

p_grid <- (p_before | p_after_dataset) / (p_after_condition | p_after_cluster)
ggsave(file.path(FIG_DIR, "integration_harmony_comparison.pdf"),
       p_grid, width = 16, height = 14)

# Cell type composition per condition
composition <- as.data.frame(table(merged$cell_type, merged$condition))
colnames(composition) <- c("CellType", "Condition", "Count")
composition <- composition %>%
  group_by(Condition) %>%
  mutate(Proportion = Count / sum(Count))

p_comp <- ggplot(composition, aes(x = Condition, y = Proportion,
                                    fill = CellType)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "Cell type composition: PE vs Control",
       y = "Proportion", x = "Condition")
ggsave(file.path(FIG_DIR, "cell_composition_PE_vs_Control.pdf"),
       p_comp, width = 8, height = 8)

# Save integrated object
out_file <- file.path(PROC_DIR, "integrated_PE_seurat.rds")
saveRDS(merged, out_file)
cat(sprintf("\nIntegrated object saved: %s\n", out_file))
cat(sprintf("Total cells: %d\n", ncol(merged)))
cat(sprintf("Datasets: %s\n", paste(datasets_to_integrate, collapse = ", ")))

cat("\n=== Integration complete. Next: 05_DEG_pathway.R ===\n")
