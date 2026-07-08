# Script: 03_clustering_annotation.R
# Purpose: PCA, UMAP, clustering, and cell type annotation
# Date: 2026-06-26
# Data:   C:/geo_work/{GSE_ID}/samples/{sample}/
# Output: C:/geo_work/processed/{ID}_seurat_clustered.rds
#
# Run: Rscript scripts/03_clustering_annotation.R
# NOTE: All data at C:/geo_work/ (ASCII path required on Windows for tar.exe)

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
set.seed(42)
options(future.globals.maxSize = 4000 * 1024^2)

OUT_DIR <- "C:/geo_work/processed"
FIG_DIR <- "C:/geo_work/figures"
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)
dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)

# ============================================================
# Cell type markers for maternal-fetal interface
# ============================================================
MFI_MARKERS <- list(
  EVT    = c("HLA-G","ITGA5","MMP2","NOTCH2","ITGA1"),
  CTB    = c("CDX2","KRT7","EGFR","TP63","TEAD4"),
  STB    = c("CGB","CGB5","TFAP2A","ERVFRD-1","SDC1"),
  dNK    = c("NCAM1","FCGR3A","LILRB1","TIGIT","KLRB1"),
  dM_HBC = c("CD68","MRC1","CSF1R","CD163","LYVE1","F13A1"),
  dS     = c("IGFBP1","PRL","DKK1","LEFTY2","C4BPA"),
  T_cell = c("CD3D","CD3E","CD8A","FOXP3","CD4"),
  Endo   = c("PECAM1","CDH5","VWF","CLDN5","ENG"),
  Stromal= c("COL1A1","COL3A1","DCN","LUM","POSTN"),
  Eryth  = c("HBB","HBA1","GYPA","ALAS2"),
  PMSCs  = c("THY1","NT5E","ENG","PDGFRB","CD44")
)

# ============================================================
# Function: run clustering pipeline on a list of samples
# ============================================================
run_clustering <- function(sample_cfg, study_id, resolution=0.5) {
  cat(sprintf("\n=== Loading %s samples ===\n", study_id))
  solist <- lapply(names(sample_cfg), function(sname) {
    s  <- sample_cfg[[sname]]
    so <- CreateSeuratObject(Read10X(s$path), project=sname, min.cells=3, min.features=200)
    so$sample <- sname; so$dataset <- study_id; so$condition <- s$condition
    so[["pct_mt"]] <- PercentageFeatureSet(so, pattern="^MT-")
    so <- subset(so, subset = nFeature_RNA>200 & nFeature_RNA<6000 &
                               nCount_RNA>500   & nCount_RNA<40000 & pct_mt<20)
    cat(sprintf("  %s [%s]: %d cells\n", sname, s$condition, ncol(so)))
    so
  })
  names(solist) <- names(sample_cfg)

  cat(sprintf("Merging %d samples...\n", length(solist)))
  merged <- merge(solist[[1]], y=solist[-1], add.cell.ids=names(solist), project=study_id)
  merged <- JoinLayers(merged)  # required for Seurat v5
  cat(sprintf("Total: %d cells\n", ncol(merged)))

  cat("Normalizing / PCA...\n")
  merged <- NormalizeData(merged, verbose=FALSE)
  merged <- FindVariableFeatures(merged, nfeatures=2000, verbose=FALSE)
  merged <- ScaleData(merged, vars.to.regress=c("pct_mt","nCount_RNA"), verbose=FALSE)
  merged <- RunPCA(merged, npcs=50, verbose=FALSE)

  cat("Harmony / UMAP / Clustering...\n")
  merged <- RunHarmony(merged, group.by.vars="sample",
                       reduction="pca", reduction.save="harmony", verbose=FALSE)
  merged <- RunUMAP(merged, reduction="harmony", dims=1:30, verbose=FALSE)
  merged <- FindNeighbors(merged, reduction="harmony", dims=1:30, verbose=FALSE)
  merged <- FindClusters(merged, resolution=resolution, verbose=FALSE)
  cat(sprintf("Clusters: %d\n", nlevels(merged$seurat_clusters)))

  # UMAP figures
  png(file.path(FIG_DIR, paste0(study_id,"_UMAP_overview.png")), 1600, 500)
  print((DimPlot(merged, group.by="seurat_clusters", label=TRUE, pt.size=0.2) +
         DimPlot(merged, group.by="condition", pt.size=0.2) +
         DimPlot(merged, group.by="sample", pt.size=0.2)) &
        theme(legend.text=element_text(size=7)))
  dev.off()

  # MFI marker dotplot
  mfi_genes <- unique(unlist(MFI_MARKERS))
  mfi_genes <- mfi_genes[mfi_genes %in% rownames(merged)]
  png(file.path(FIG_DIR, paste0(study_id,"_dotplot_MFI.png")), 1800, 700)
  print(DotPlot(merged, features=mfi_genes, group.by="seurat_clusters") +
        RotatedAxis() + theme(axis.text.x=element_text(size=6)) +
        ggtitle(paste(study_id, "– MFI Markers per Cluster")))
  dev.off()

  # FeaturePlots for key markers
  fp <- c("HLA-G","CDX2","CGB","NCAM1","CD68","IGFBP1","CD3D","PECAM1","HBB","COL1A1")
  fp <- fp[fp %in% rownames(merged)]
  png(file.path(FIG_DIR, paste0(study_id,"_featureplots.png")), 2000, 800)
  print(FeaturePlot(merged, features=fp, ncol=5, pt.size=0.1, order=TRUE))
  dev.off()

  # Average expression of key markers per cluster
  mfi_key <- c("HLA-G","ITGA5","CDX2","KRT7","CGB","CGB5","NCAM1","FCGR3A",
               "CD68","CD163","LYVE1","IGFBP1","PRL","CD3D","CD8A",
               "PECAM1","VWF","HBB","COL1A1","THY1")
  mfi_key <- mfi_key[mfi_key %in% rownames(merged)]
  avg_expr <- AverageExpression(merged, features=mfi_key,
                                 group.by="seurat_clusters", assays="RNA")$RNA
  write.csv(avg_expr, file.path(OUT_DIR, paste0(study_id,"_avg_expr_clusters.csv")))

  cat(sprintf("\n=== Top MFI marker per cluster (%s) ===\n", study_id))
  for (cl in colnames(avg_expr)) {
    best <- rownames(avg_expr)[which.max(avg_expr[,cl])]
    val  <- round(max(avg_expr[,cl]), 3)
    cat(sprintf("  Cluster %2s: %s (%.3f)\n", cl, best, val))
  }

  # Find cluster markers
  cat("\nFinding cluster markers (this takes time)...\n")
  Idents(merged) <- "seurat_clusters"
  markers <- FindAllMarkers(merged, only.pos=TRUE, min.pct=0.25,
                             logfc.threshold=0.5, test.use="wilcox", verbose=FALSE)
  cat(sprintf("Markers found: %d\n", nrow(markers)))
  write.csv(markers, file.path(OUT_DIR, paste0(study_id,"_cluster_markers.csv")), row.names=FALSE)

  if (nrow(markers) > 0) {
    top3 <- markers %>% group_by(cluster) %>%
      slice_max(avg_log2FC, n=3) %>%
      summarise(top_genes=paste(gene, collapse=", "), .groups="drop")
    cat("\nTop 3 markers per cluster:\n")
    print(as.data.frame(top3), row.names=FALSE)
  }

  # Save
  saveRDS(merged, file.path(OUT_DIR, paste0(study_id,"_seurat_clustered.rds")))
  cat(sprintf("Saved: C:/geo_work/processed/%s_seurat_clustered.rds\n", study_id))
  return(merged)
}

# ============================================================
# Study 1: GSE173193
# ============================================================
study1_cfg <- list(
  C1  = list(path="C:/geo_work/GSE173193/samples/C1",  condition="Control"),
  C2  = list(path="C:/geo_work/GSE173193/samples/C2",  condition="Control"),
  P1  = list(path="C:/geo_work/GSE173193/samples/P1",  condition="PE"),
  P2  = list(path="C:/geo_work/GSE173193/samples/P2",  condition="PE"),
  G1  = list(path="C:/geo_work/GSE173193/samples/G1",  condition="GDM"),
  G2  = list(path="C:/geo_work/GSE173193/samples/G2",  condition="GDM"),
  GL1 = list(path="C:/geo_work/GSE173193/samples/GL1", condition="Elderly"),
  GL2 = list(path="C:/geo_work/GSE173193/samples/GL2", condition="Elderly")
)
s1 <- run_clustering(study1_cfg, "GSE173193")

# ============================================================
# Study 2: GSE298119 + GSE282038
# ============================================================
study2_cfg <- list(
  PE001 = list(path="C:/geo_work/GSE282038/samples/PE001", condition="PE"),
  PE002 = list(path="C:/geo_work/GSE298119/samples/PE002", condition="PE"),
  PE003 = list(path="C:/geo_work/GSE298119/samples/PE003", condition="PE"),
  CTL2  = list(path="C:/geo_work/GSE298119/samples/CTL2",  condition="Control")
)
s2 <- run_clustering(study2_cfg, "Study2")

cat("\n\n=== All clustering complete ===\n")
cat("Next step: review figures and run 04_manual_annotation.R\n")
