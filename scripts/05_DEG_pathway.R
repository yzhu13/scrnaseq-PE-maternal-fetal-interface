# Script: 05_DEG_pathway.R
# Purpose: Pseudo-bulk DESeq2 — PE vs Control per cell type, per study
# Date: 2026-06-26
# Input:   C:/geo_work/processed/{study}_seurat_annotated.rds
# Output:  C:/geo_work/DEG/{study}/{cell_type}_DESeq2.csv
#          C:/geo_work/figures/DEG_*.png

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
set.seed(42)

OUT_DIR <- "C:/geo_work/DEG"
FIG_DIR <- "C:/geo_work/figures"
dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)

run_pseudobulk_DEG <- function(rds_path, study_id,
                                pe_label="PE", ctl_label="Control",
                                min_cells=10, min_samples=2) {
  cat(sprintf("\n========== %s ==========\n", study_id))
  out_dir <- file.path(OUT_DIR, study_id)
  dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

  so <- readRDS(rds_path)
  so <- JoinLayers(so)

  # Subset to PE and Control only
  so <- subset(so, subset = condition %in% c(pe_label, ctl_label))
  cat(sprintf("Cells: %d (PE=%d, Control=%d)\n",
              ncol(so),
              sum(so$condition==pe_label),
              sum(so$condition==ctl_label)))

  cell_types <- unique(so$cell_type)
  cat("Cell types:", paste(sort(cell_types), collapse=", "), "\n")

  all_DEG <- list()

  for (ct in sort(cell_types)) {
    cells_ct <- subset(so, subset = cell_type == ct)
    n_PE  <- sum(cells_ct$condition == pe_label)
    n_CTL <- sum(cells_ct$condition == ctl_label)
    if (n_PE < min_cells || n_CTL < min_cells) {
      cat(sprintf("  Skipping %s (PE=%d, CTL=%d cells)\n", ct, n_PE, n_CTL))
      next
    }
    cat(sprintf("  %s (PE=%d, CTL=%d) ... ", ct, n_PE, n_CTL))

    # Pseudo-bulk: aggregate counts per sample per cell type
    meta <- cells_ct@meta.data
    # Use 'orig.ident' as sample identifier (column 'sample' also works)
    sample_col <- if ("orig.ident" %in% colnames(meta)) "orig.ident" else "sample"
    samples <- unique(meta[[sample_col]])

    # Build pseudo-bulk count matrix
    pb_list <- lapply(setNames(samples, samples), function(s) {
      cidx <- rownames(meta)[meta[[sample_col]] == s]
      if (length(cidx) < 2) return(NULL)
      raw <- GetAssayData(cells_ct, layer="counts")[, cidx, drop=FALSE]
      Matrix::rowSums(raw)
    })
    pb_list <- Filter(Negate(is.null), pb_list)
    if (length(pb_list) == 0) { cat("no valid samples\n"); next }
    pb_counts <- do.call(cbind, pb_list)

    # Sample metadata
    meta$._sample_ <- meta[[sample_col]]
    sample_meta <- meta %>%
      group_by(._sample_) %>%
      summarise(condition=first(condition), .groups="drop") %>%
      filter(._sample_ %in% colnames(pb_counts))
    sample_meta <- sample_meta[match(colnames(pb_counts), sample_meta$._sample_), ]

    n_PE_samp  <- sum(sample_meta$condition == pe_label)
    n_CTL_samp <- sum(sample_meta$condition == ctl_label)
    if (n_PE_samp < min_samples || n_CTL_samp < min_samples) {
      cat(sprintf("skipped (only %d PE, %d CTL samples)\n", n_PE_samp, n_CTL_samp))
      next
    }

    # DESeq2
    tryCatch({
      dds <- DESeqDataSetFromMatrix(
        countData = round(pb_counts),
        colData   = data.frame(condition=factor(sample_meta$condition,
                                                levels=c(ctl_label, pe_label)),
                               row.names=sample_meta$sample_id),
        design    = ~condition
      )
      dds <- dds[rowSums(counts(dds)) >= 10, ]
      dds <- DESeq(dds, quiet=TRUE)
      res <- results(dds, contrast=c("condition", pe_label, ctl_label),
                     alpha=0.05) %>% as.data.frame() %>%
        tibble::rownames_to_column("gene") %>%
        mutate(cell_type=ct, study=study_id,
               sig = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5) %>%
        arrange(padj)

      write.csv(res, file.path(out_dir, sprintf("%s_DESeq2.csv", gsub("/","_",ct))),
                row.names=FALSE)
      n_sig <- sum(res$sig, na.rm=TRUE)
      cat(sprintf("done. %d sig DEGs (|LFC|>0.5, FDR<5%%)\n", n_sig))

      # Store top results
      all_DEG[[ct]] <- res %>% filter(sig) %>%
        select(gene, cell_type, log2FoldChange, padj)
    }, error=function(e) cat(sprintf("ERROR: %s\n", conditionMessage(e))))
  }

  if (length(all_DEG) == 0) {
    cat("No DEG results.\n")
    return(invisible(NULL))
  }

  # Combined table
  combined <- bind_rows(all_DEG)
  write.csv(combined, file.path(out_dir, "all_sig_DEGs.csv"), row.names=FALSE)
  cat(sprintf("\nTotal significant DEGs across cell types: %d\n", nrow(combined)))

  # ── Volcano-like summary plot ──────────────────────────────
  deg_summary <- combined %>%
    group_by(cell_type) %>%
    summarise(
      n_up   = sum(log2FoldChange > 0),
      n_down = sum(log2FoldChange < 0),
      .groups="drop"
    ) %>%
    pivot_longer(c(n_up, n_down), names_to="direction", values_to="n") %>%
    mutate(n = ifelse(direction=="n_down", -n, n),
           direction = ifelse(direction=="n_up","UP in PE","DOWN in PE"))

  p_bar <- ggplot(deg_summary, aes(x=reorder(cell_type, abs(n)), y=n, fill=direction)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values=c("UP in PE"="#D6604D","DOWN in PE"="#2166AC")) +
    theme_bw(12) + theme(legend.position="bottom") +
    labs(title=sprintf("%s — Significant DEGs per cell type (PE vs Control)", study_id),
         x="Cell type", y="N significant DEGs (FDR<5%, |LFC|>0.5)")

  png(file.path(FIG_DIR, sprintf("%s_DEG_summary.png", study_id)), 1000, 700)
  print(p_bar); dev.off()
  cat(sprintf("%s_DEG_summary.png saved\n", study_id))

  # ── Top DEGs heatmap-style dot ─────────────────────────────
  top_genes <- combined %>%
    group_by(cell_type) %>%
    slice_max(abs(log2FoldChange), n=5) %>% ungroup() %>%
    arrange(cell_type, desc(log2FoldChange))

  if (nrow(top_genes) > 0) {
    p_dot <- ggplot(top_genes,
      aes(x=cell_type, y=reorder(gene, log2FoldChange),
          color=log2FoldChange, size=-log10(padj+1e-300))) +
      geom_point() +
      scale_color_gradient2(low="#2166AC",mid="white",high="#D6604D",
                            name="log2FC\n(PE vs CTL)") +
      scale_size_continuous(range=c(2,7), name="-log10(FDR)") +
      theme_bw(10) +
      theme(axis.text.x=element_text(angle=45,hjust=1,size=8),
            axis.text.y=element_text(size=7)) +
      labs(title=sprintf("%s — Top DEGs per cell type", study_id),
           x="Cell type", y="Gene")

    png(file.path(FIG_DIR, sprintf("%s_DEG_top_dotplot.png", study_id)), 1200, 1000)
    print(p_dot); dev.off()
    cat(sprintf("%s_DEG_top_dotplot.png saved\n", study_id))
  }

  return(invisible(combined))
}

# Run both studies
# Study 1: 2 Control + 2 PE samples (C1/C2 + P1/P2) — use min_samples=2
deg1 <- run_pseudobulk_DEG("C:/geo_work/processed/GSE173193_seurat_annotated.rds",  "GSE173193")
# Study 2: only 1 Control sample (CTL2) + 3 PE samples — use min_samples=1
deg2 <- run_pseudobulk_DEG("C:/geo_work/processed/Study2_seurat_annotated.rds",     "Study2",
                             min_samples=1)

cat("\n========== DEG ANALYSIS COMPLETE ==========\n")
cat("Outputs: C:/geo_work/DEG/{study}/\n")
