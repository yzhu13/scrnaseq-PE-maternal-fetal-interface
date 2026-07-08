# Script: 06_LR_scoring.R
# Purpose: Ligand-Receptor interaction scoring (PE vs Control)
#          Custom implementation using geometric mean method
#          (equivalent to CellChat's core algorithm; Ramilowski 2015)
# Date: 2026-06-26
# Database: NicheNet lr_network (4986 human L-R pairs, Zenodo 7074291)
# Input:   C:/geo_work/processed/{study}_seurat_annotated.rds
# Output:  C:/geo_work/cellchat/{study}/LR_PE_vs_Control_delta.csv
#          C:/geo_work/figures/{study}_LR_*.png

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(tidyr)
})
set.seed(42)

OUT_BASE <- "C:/geo_work/cellchat"
FIG_DIR  <- "C:/geo_work/figures"
DB_PATH  <- "C:/geo_work/lr_network_human.rds"
dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)

# ── Load L-R database ─────────────────────────────────────
cat("Loading NicheNet L-R database...\n")
lr_db <- readRDS(DB_PATH)
cat(sprintf("L-R pairs: %d\nColumns: %s\n", nrow(lr_db), paste(colnames(lr_db), collapse=", ")))
# Standardize: from=ligand, to=receptor
lr_db <- lr_db %>%
  rename_with(~"ligand",   any_of(c("from","ligand"))) %>%
  rename_with(~"receptor", any_of(c("to","receptor"))) %>%
  select(ligand, receptor) %>%
  distinct()
cat(sprintf("Unique L-R pairs after dedup: %d\n", nrow(lr_db)))

# ── Core scoring function ──────────────────────────────────
# For each (sender, receiver, L-R pair):
#   score = geometric_mean(mean_expr_ligand_in_sender,
#                          mean_expr_receptor_in_receiver)
# Uses trimmed mean (trim=0.1) like CellChat triMean

score_LR <- function(so, condition_label, lr_pairs,
                     cell_type_col="cell_type", trim=0.1) {
  cat(sprintf("\n  Scoring L-R pairs for: %s\n", condition_label))

  # Average expression per cell type (trimmed mean)
  cell_types <- unique(so@meta.data[[cell_type_col]])
  avg_list <- lapply(cell_types, function(ct) {
    cells <- rownames(so@meta.data)[so@meta.data[[cell_type_col]] == ct]
    if (length(cells) < 5) return(NULL)
    mat <- GetAssayData(so, layer="data")[, cells, drop=FALSE]
    # trimmed mean per gene
    apply(mat, 1, function(x) mean(sort(x)[max(1, floor(trim*length(x))):
                                            min(length(x), ceiling((1-trim)*length(x)))])
    )
  })
  names(avg_list) <- cell_types
  avg_list <- avg_list[!sapply(avg_list, is.null)]
  avg_mat <- do.call(cbind, avg_list)  # genes × cell_types

  # Filter L-R pairs to genes present
  all_genes <- rownames(avg_mat)
  lr_filt <- lr_pairs %>%
    filter(ligand %in% all_genes, receptor %in% all_genes)
  cat(sprintf("    L-R pairs with genes in data: %d / %d\n", nrow(lr_filt), nrow(lr_pairs)))

  # Score all sender-receiver combinations
  ct_names <- colnames(avg_mat)
  results <- list()
  for (sender in ct_names) {
    for (receiver in ct_names) {
      lig_expr <- avg_mat[lr_filt$ligand, sender]
      rec_expr <- avg_mat[lr_filt$receptor, receiver]
      score    <- sqrt(lig_expr * rec_expr)  # geometric mean

      df <- data.frame(
        condition  = condition_label,
        source     = sender,
        target     = receiver,
        ligand     = lr_filt$ligand,
        receptor   = lr_filt$receptor,
        lr_pair    = paste0(lr_filt$ligand, "_", lr_filt$receptor),
        score      = score,
        stringsAsFactors = FALSE
      ) %>% filter(score > 0)
      results[[length(results)+1]] <- df
    }
  }
  bind_rows(results)
}

# ── Run one study ─────────────────────────────────────────
run_study <- function(rds_path, study_id) {
  cat(sprintf("\n\n========== %s ==========\n", study_id))
  out_dir <- file.path(OUT_BASE, study_id)
  dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

  so <- readRDS(rds_path)
  so <- JoinLayers(so)

  # Score PE and Control separately
  so_PE  <- subset(so, subset = condition == "PE")
  so_CTL <- subset(so, subset = condition == "Control")
  cat(sprintf("PE: %d cells | Control: %d cells\n", ncol(so_PE), ncol(so_CTL)))

  lr_PE  <- score_LR(so_PE,  "PE",      lr_db)
  lr_CTL <- score_LR(so_CTL, "Control", lr_db)

  # Save raw scores
  write.csv(lr_PE,  file.path(out_dir, "LR_PE.csv"),      row.names=FALSE)
  write.csv(lr_CTL, file.path(out_dir, "LR_Control.csv"), row.names=FALSE)
  cat(sprintf("PE interactions: %d | Control: %d\n", nrow(lr_PE), nrow(lr_CTL)))

  # Compute delta score (PE - Control)
  lr_delta <- full_join(
    lr_PE  %>% select(source, target, lr_pair, ligand, receptor, score) %>%
               rename(score_PE=score),
    lr_CTL %>% select(source, target, lr_pair,
                      ligand_c=ligand, receptor_c=receptor, score) %>%
               rename(score_CTL=score),
    by=c("source","target","lr_pair")
  ) %>%
    mutate(ligand   = coalesce(ligand,   ligand_c),
           receptor = coalesce(receptor, receptor_c)) %>%
    select(-ligand_c, -receptor_c) %>%
    mutate(
      score_PE  = replace_na(score_PE,  0),
      score_CTL = replace_na(score_CTL, 0),
      delta     = score_PE - score_CTL,
      direction = ifelse(delta > 0, "UP_in_PE", "DOWN_in_PE")
    ) %>%
    filter(score_PE > 0 | score_CTL > 0) %>%
    arrange(desc(abs(delta)))

  write.csv(lr_delta, file.path(out_dir, "LR_PE_vs_Control_delta.csv"), row.names=FALSE)
  cat(sprintf("Total L-R pairs with delta: %d\n", nrow(lr_delta)))

  # ── Top changed pairs per cell-type combination ──────────
  cat("\nTop 20 most changed L-R pairs (|delta|):\n")
  top20 <- head(lr_delta[, c("source","target","ligand","receptor","score_PE","score_CTL","delta")], 20)
  print(top20, row.names=FALSE)

  # ── Focus: EVT and key immune pairs ───────────────────────
  key_sources <- c("EVT","CTB","STB","CTB_IFN")
  key_targets <- c("dNK","dM","HBC","T_cell","Neutrophil","dS")

  lr_focal <- lr_delta %>%
    filter(source %in% key_sources | target %in% key_sources) %>%
    filter(source %in% c(key_sources, key_targets) &
           target %in% c(key_sources, key_targets)) %>%
    arrange(desc(abs(delta)))

  write.csv(lr_focal, file.path(out_dir, "LR_focal_EVT_immune.csv"), row.names=FALSE)
  cat(sprintf("\nFocal EVT-immune L-R pairs: %d\n", nrow(lr_focal)))
  cat("Top 15 focal pairs:\n")
  print(head(lr_focal[, c("source","target","ligand","receptor","delta","direction")], 15),
        row.names=FALSE)

  # ── Bubble plot: top UP and DOWN pairs ──────────────────
  top_pairs <- lr_focal %>%
    group_by(direction) %>%
    slice_max(abs(delta), n=20) %>% ungroup() %>%
    mutate(pair_label = paste0(source,"→",target,"\n",ligand,"-",receptor))

  if (nrow(top_pairs) > 0) {
    p_bub <- ggplot(top_pairs,
                    aes(x=pair_label, y=paste0(source,"→",target),
                        size=abs(delta), color=delta)) +
      geom_point() +
      scale_color_gradient2(low="#2166AC", mid="white", high="#D6604D",
                            name="ΔScore\n(PE-Ctrl)") +
      scale_size_continuous(range=c(2,8), name="|ΔScore|") +
      facet_wrap(~direction, scales="free_x") +
      theme_bw(12) +
      theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
            strip.background=element_rect(fill="#E8E8E8")) +
      labs(title=sprintf("%s – Top EVT-immune L-R changes (PE vs Control)", study_id),
           x="L-R pair", y="Cell-type pair")

    png(file.path(FIG_DIR, sprintf("%s_LR_bubble_focal.png", study_id)), 1600, 800)
    print(p_bub)
    dev.off()
    cat(sprintf("Bubble plot saved: %s_LR_bubble_focal.png\n", study_id))
  }

  # ── Heatmap: total ΔScore per cell-type pair ─────────────
  delta_mat <- lr_delta %>%
    group_by(source, target) %>%
    summarise(mean_delta = mean(delta),
              n_UP   = sum(delta > 0.001),
              n_DOWN = sum(delta < -0.001),
              .groups="drop")

  p_heat <- ggplot(delta_mat, aes(x=target, y=source, fill=mean_delta)) +
    geom_tile(color="white", linewidth=0.3) +
    geom_text(aes(label=sprintf("↑%d\n↓%d", n_UP, n_DOWN)),
              size=2.5, color="black") +
    scale_fill_gradient2(low="#2166AC", mid="white", high="#D6604D",
                         name="Mean\nΔScore") +
    theme_minimal(11) +
    theme(axis.text.x=element_text(angle=45, hjust=1)) +
    labs(title=sprintf("%s – Cell-type communication change (PE vs Control)", study_id),
         x="Receiver", y="Sender")

  png(file.path(FIG_DIR, sprintf("%s_LR_heatmap_delta.png", study_id)), 1000, 800)
  print(p_heat)
  dev.off()
  cat(sprintf("Heatmap saved: %s_LR_heatmap_delta.png\n", study_id))

  return(invisible(lr_delta))
}

# ── Run both studies ──────────────────────────────────────
lr1 <- run_study("C:/geo_work/processed/GSE173193_seurat_annotated.rds", "GSE173193")
lr2 <- run_study("C:/geo_work/processed/Study2_seurat_annotated.rds",    "Study2")

cat("\n\n========== L-R SCORING COMPLETE ==========\n")
cat("Next: Run scripts/06b_robust_LR_crossvalidation.R\n")
cat("  to find L-R pairs consistently dysregulated in BOTH studies\n")
