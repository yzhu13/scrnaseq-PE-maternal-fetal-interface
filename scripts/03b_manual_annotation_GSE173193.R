# Final manual annotation for GSE173193 - 21 clusters
# Based on AverageExpression validation:
#   Cluster 4:  HLA-G=12.13 → EVT
#   Cluster 3:  CD68=7.81 + HBC markers (LYVE1/F13A1 in score matrix) → HBC
#   Cluster 7:  CD68=6.60 → dM
#   Cluster 8:  CD3D=3.59 → T_cell
#   Cluster 9:  NCAM1=0.34 + dNK score highest → dNK
#   Cluster 17: IGFBP1=47.82 → dS
#   Cluster 18: HBB=721.31 → Eryth
#   Cluster 19: PECAM1=12.60 → Endo
#   Cluster 14: HBB=6.67 → Eryth (less pure)
#   Cluster 15: CD68=0.83 (third highest) → dM subtype
#   Cluster 20: HBC score (from score matrix) → HBC
#   Remaining:  KRT7 high → CTB (trophoblast)

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(patchwork)
})

OUT_DIR <- "C:/geo_work/processed"
FIG_DIR <- "C:/geo_work/figures"

so <- readRDS(file.path(OUT_DIR, "GSE173193_seurat_annotated.rds"))
so <- JoinLayers(so)

# Pure manual mapping (cluster number → cell type)
manual_map <- c(
  "0"  = "CTB",      # large bottom crescent, KRT7=1.49
  "1"  = "CTB",      # KRT7=11.60
  "2"  = "CTB",      # KRT7=17.42
  "3"  = "HBC",      # CD68=7.81 + HBC score highest → Hofbauer cells
  "4"  = "EVT",      # HLA-G=12.13, ITGA5=3.27 ← KEY CLUSTER
  "5"  = "CTB",      # KRT7=12.69
  "6"  = "CTB",      # all markers low, likely CTB progenitor
  "7"  = "dM",       # CD68=6.60 → decidual macrophage
  "8"  = "T_cell",   # CD3D=3.59
  "9"  = "dNK",      # NCAM1=0.34 → decidual NK
  "10" = "CTB",      # KRT7=1.05
  "11" = "CTB",      # KRT7=6.80
  "12" = "CTB",      # KRT7=11.03
  "13" = "CTB",      # KRT7=40.65 (may contain STB)
  "14" = "Eryth",    # HBB=6.67
  "15" = "dM",       # CD68=0.83 (3rd highest)
  "16" = "Unknown",  # all markers very low
  "17" = "dS",       # IGFBP1=47.82 → decidual stromal
  "18" = "Eryth",    # HBB=721.31 → pure erythrocytes
  "19" = "Endo",     # PECAM1=12.60 → endothelial
  "20" = "HBC"       # HBC score from marker analysis
)

so@meta.data$cell_type <- manual_map[as.character(so@meta.data$seurat_clusters)]

cat("Cell type distribution:\n")
ct_table <- sort(table(so$cell_type), decreasing=TRUE)
print(ct_table)

# ── UMAP ──────────────────────────────────────────────────
ct_colors <- c(
  EVT    = "#E63946", CTB    = "#F4A261", STB    = "#E9C46A",
  dNK    = "#2A9D8F", dM     = "#5E81AC", HBC    = "#1D3557",
  dS     = "#8338EC", T_cell = "#06D6A0", Endo   = "#118AB2",
  Eryth  = "#EF476F", Unknown= "#BBBBBB"
)
used <- unique(so$cell_type)
cols <- ct_colors[names(ct_colors) %in% used]
Idents(so) <- "cell_type"

p1 <- DimPlot(so, label=TRUE, repel=TRUE, cols=cols, pt.size=0.2, label.size=3.5) +
      ggtitle("GSE173193 – Cell Types (Manual Annotation)") + NoLegend()
p2 <- DimPlot(so, group.by="condition", pt.size=0.2, cols=c(
        Control="#2196F3", PE="#F44336", GDM="#FF9800", Elderly="#9C27B0")) +
      ggtitle("Condition (PE vs Control)")
p3 <- DimPlot(so, group.by="seurat_clusters", label=TRUE, pt.size=0.2, label.size=3) +
      ggtitle("Cluster numbers") + NoLegend()

png(file.path(FIG_DIR,"GSE173193_UMAP_FINAL.png"), 1800, 560)
print(p1 | p2 | p3)
dev.off()

# ── DotPlot validation ────────────────────────────────────
ct_order <- c("EVT","CTB","HBC","dM","dNK","T_cell","dS","Endo","Eryth","Unknown")
ct_order <- ct_order[ct_order %in% used]
so@meta.data$cell_type_f <- factor(so@meta.data$cell_type, levels=ct_order)
Idents(so) <- so@meta.data$cell_type_f

mfi_key <- c("HLA-G","ITGA5","KRT7","CDX2","CD163","LYVE1","CD68","MRC1",
             "NCAM1","FCGR3A","CD3D","CD8A","FOXP3","IGFBP1","PRL",
             "PECAM1","VWF","HBB","HBA1")
mfi_key <- mfi_key[mfi_key %in% rownames(so)]

png(file.path(FIG_DIR,"GSE173193_dotplot_FINAL.png"), 1400, 600)
print(DotPlot(so, features=mfi_key) +
      RotatedAxis() +
      ggtitle("GSE173193 – MFI cell type marker validation"))
dev.off()

# ── Stacked bar: PE vs Control composition ─────────────────
comp <- as.data.frame(table(so$cell_type, so$condition)) %>%
  rename(cell_type=Var1, condition=Var2, count=Freq) %>%
  group_by(condition) %>%
  mutate(pct = count/sum(count)*100) %>% ungroup()

pe_ctrl <- comp %>% filter(condition %in% c("PE","Control"))
p_bar <- ggplot(pe_ctrl, aes(x=condition, y=pct, fill=cell_type)) +
  geom_col(width=0.7) +
  scale_fill_manual(values=ct_colors) +
  labs(y="Percentage (%)", x="", fill="Cell type",
       title="Cell composition: PE vs Control (GSE173193)") +
  theme_classic(base_size=14)

png(file.path(FIG_DIR,"GSE173193_composition_PE_ctrl.png"), 700, 550)
print(p_bar)
dev.off()

# ── Cell counts ────────────────────────────────────────────
cat("\n=== Cell composition per condition ===\n")
comp_wide <- comp %>%
  select(cell_type, condition, count) %>%
  tidyr::pivot_wider(names_from=condition, values_from=count, values_fill=0)
print(as.data.frame(comp_wide), row.names=FALSE)
write.csv(comp_wide, file.path(OUT_DIR,"GSE173193_cell_composition.csv"), row.names=FALSE)

# ── Save ──────────────────────────────────────────────────
saveRDS(so, file.path(OUT_DIR,"GSE173193_seurat_annotated.rds"))
cat("\nFinal annotated object saved.\n")
cat("Key figures:\n")
cat("  C:/geo_work/figures/GSE173193_UMAP_FINAL.png\n")
cat("  C:/geo_work/figures/GSE173193_dotplot_FINAL.png\n")
cat("  C:/geo_work/figures/GSE173193_composition_PE_ctrl.png\n")
cat("\n=== GSE173193 ANNOTATION COMPLETE ===\n")
