suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
extract <- function(rds_path, study_id) {
  cat(sprintf("Loading %s...\n", study_id))
  so <- readRDS(rds_path)
  umap <- as.data.frame(so@reductions$umap@cell.embeddings)
  colnames(umap) <- c("UMAP1","UMAP2")
  meta <- so@meta.data[, c("condition","cell_type","orig.ident"), drop=FALSE]
  df <- cbind(umap, meta)
  df$study <- study_id
  out <- sprintf("C:/geo_work/figures/meta_%s.csv", study_id)
  write.csv(df, out, row.names=TRUE)
  cat(sprintf("Saved %d cells to %s\n", nrow(df), out))
  rm(so); gc()
}
extract("C:/geo_work/processed/GSE173193_seurat_annotated.rds", "GSE173193")
extract("C:/geo_work/processed/Study2_seurat_annotated.rds",    "Study2")
cat("Done.\n")
