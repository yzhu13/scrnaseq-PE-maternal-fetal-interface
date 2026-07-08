# Script: 04_manual_annotation.R
# Purpose: Assign cell type labels to clusters based on canonical MFI markers
# Input:   C:/geo_work/processed/{ID}_seurat_clustered.rds
#          C:/geo_work/processed/{ID}_avg_expr_clusters.csv
#          C:/geo_work/processed/{ID}_cluster_markers.csv
# Output:  C:/geo_work/processed/{ID}_seurat_annotated.rds
#          C:/geo_work/figures/{ID}_UMAP_annotated.png

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(patchwork)
})

OUT_DIR <- "C:/geo_work/processed"
FIG_DIR <- "C:/geo_work/figures"

annotate_study <- function(study_id, cluster_to_celltype) {
  cat(sprintf("\n=== Annotating %s ===\n", study_id))
  rds_path <- file.path(OUT_DIR, paste0(study_id, "_seurat_clustered.rds"))
  if (!file.exists(rds_path)) stop(paste("File not found:", rds_path))

  so <- readRDS(rds_path)
  so <- JoinLayers(so)

  # Assign cell type labels
  so$cell_type <- plyr::mapvalues(
    as.character(so$seurat_clusters),
    from = as.character(cluster_to_celltype$cluster),
    to   = cluster_to_celltype$cell_type
  )
  cat("Cell type distribution:\n")
  print(sort(table(so$cell_type), decreasing=TRUE))

  # UMAP by cell type
  ct_colors <- c(
    EVT     = "#E63946", CTB     = "#F4A261", STB     = "#E9C46A",
    dNK     = "#2A9D8F", dM      = "#457B9D", HBC     = "#1D3557",
    dS      = "#8338EC", T_cell  = "#06D6A0", Endo    = "#118AB2",
    Eryth   = "#EF476F", Stromal = "#FFB703", PMSCs   = "#FB8500",
    Unknown = "#CCCCCC"
  )
  used_types <- unique(so$cell_type)
  plot_colors <- ct_colors[names(ct_colors) %in% used_types]
  missing <- used_types[!used_types %in% names(ct_colors)]
  if (length(missing) > 0) {
    extra <- setNames(rainbow(length(missing)), missing)
    plot_colors <- c(plot_colors, extra)
  }

  p1 <- DimPlot(so, group.by="cell_type", label=TRUE, repel=TRUE,
                cols=plot_colors, pt.size=0.2) +
        ggtitle(paste(study_id, "– Cell Types")) + NoLegend()
  p2 <- DimPlot(so, group.by="condition", pt.size=0.2) +
        ggtitle("Condition")
  p3 <- DimPlot(so, group.by="seurat_clusters", label=TRUE, pt.size=0.2) +
        ggtitle("Clusters (numbered)") + NoLegend()

  png(file.path(FIG_DIR, paste0(study_id, "_UMAP_annotated.png")), 1800, 550)
  print(p1 | p2 | p3)
  dev.off()
  cat(sprintf("Saved: %s_UMAP_annotated.png\n", study_id))

  # DotPlot by cell type
  mfi_key <- c("HLA-G","ITGA5","CDX2","KRT7","CGB","CGB5","NCAM1","FCGR3A",
               "CD68","CD163","LYVE1","IGFBP1","PRL","CD3D","CD8A","FOXP3",
               "PECAM1","VWF","HBB","COL1A1","THY1")
  mfi_key <- mfi_key[mfi_key %in% rownames(so)]
  Idents(so) <- "cell_type"

  p_dot <- DotPlot(so, features=mfi_key) +
           RotatedAxis() +
           ggtitle(paste(study_id, "– Cell Type Marker Validation"))
  png(file.path(FIG_DIR, paste0(study_id, "_dotplot_annotated.png")), 1300, 650)
  print(p_dot)
  dev.off()

  # Cell counts per condition
  cell_counts <- as.data.frame(table(so$cell_type, so$condition)) %>%
    tidyr::pivot_wider(names_from=Var2, values_from=Freq, values_fill=0)
  colnames(cell_counts)[1] <- "cell_type"
  write.csv(cell_counts, file.path(OUT_DIR, paste0(study_id,"_cell_counts.csv")), row.names=FALSE)
  cat("\nCell counts per condition:\n")
  print(cell_counts)

  saveRDS(so, file.path(OUT_DIR, paste0(study_id, "_seurat_annotated.rds")))
  cat(sprintf("Saved: C:/geo_work/processed/%s_seurat_annotated.rds\n", study_id))
  return(so)
}

# ============================================================
# GSE173193 cluster → cell type mapping
# UPDATE THESE ASSIGNMENTS after reviewing:
#   C:/geo_work/figures/GSE173193_dotplot_MFI.png
#   C:/geo_work/processed/GSE173193_cluster_markers.csv
#   C:/geo_work/processed/GSE173193_avg_expr_clusters.csv
# ============================================================
gse173193_annotation <- data.frame(
  cluster = as.character(0:20),
  cell_type = c(
    # 0  1  2  3     4    5    6    7    8    9    10
    "CTB","dS","CTB","STB","EVT","CTB","dS","CTB","dM","dNK","Eryth",
    # 11    12     13    14    15       16      17      18       19      20
    "CTB","T_cell","dNK","dS","Stromal","Eryth","Eryth","T_cell","Endo","Unknown"
  )
)
# NOTE: Update the cell_type column above based on your marker analysis!

# ============================================================
# Study2 cluster → cell type mapping (update after reviewing)
# ============================================================
study2_annotation <- data.frame(
  cluster = as.character(0:15),  # adjust number of clusters
  cell_type = rep("Unknown", 16)
)

# Run annotation
s1_ann <- annotate_study("GSE173193", gse173193_annotation)
# s2_ann <- annotate_study("Study2", study2_annotation)  # uncomment after Study2 clusters done

cat("\n=== Annotation complete ===\n")
cat("Next: Run scripts/05_DEG_pathway.R or scripts/06_cellchat.R\n")
