# ============================================================
# Publication figures — Nature-level aesthetics
# All main figures + supplementals
# Run AFTER fig00_extract_metadata.R
# ============================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
  library(RColorBrewer)
})

FIG  <- "C:/geo_work/figures"
CELL <- "C:/geo_work/cellchat"
DEG  <- "C:/geo_work/DEG"

# ── Global theme (Nature style) ───────────────────────────
theme_nature <- function(base_size=9) {
  theme_classic(base_size=base_size) +
    theme(
      text             = element_text(family="sans", color="black"),
      axis.text        = element_text(color="black", size=base_size-1),
      axis.title       = element_text(size=base_size, face="plain"),
      axis.line        = element_line(color="black", linewidth=0.4),
      axis.ticks       = element_line(color="black", linewidth=0.3),
      legend.text      = element_text(size=base_size-1),
      legend.title     = element_text(size=base_size, face="plain"),
      legend.key.size  = unit(3,"mm"),
      plot.title       = element_text(size=base_size+1, face="bold", hjust=0.5),
      plot.subtitle    = element_text(size=base_size-1, color="grey40"),
      strip.background = element_blank(),
      strip.text       = element_text(size=base_size, face="bold"),
      panel.grid       = element_blank()
    )
}

# ── Cell-type color palette (consistent across figures) ───
CT_COLORS <- c(
  CTB        = "#E8A87C",  # warm orange
  CTB_IFN    = "#C0392B",  # dark red — novel
  CTB_prolif = "#F0A500",  # amber
  EVT        = "#2E86AB",  # teal blue
  STB        = "#A23B72",  # purple
  HBC        = "#F18F01",  # orange
  dM         = "#C73E1D",  # brick red
  dNK        = "#3B1F2B",  # dark maroon
  dS         = "#44BBA4",  # teal green
  T_cell     = "#E94F37",  # red
  B_cell     = "#393E41",  # dark grey
  Neutrophil = "#6B4226",  # brown
  Endo       = "#55B4B0",  # seafoam
  Eryth      = "#D4A5A5",  # dusty pink
  MK_Plt     = "#B0B0B0",  # grey
  Mast_cell  = "#7B2D8B",  # violet
  Stromal    = "#90BE6D"   # sage green
)

COND_COLORS <- c(PE="#D6604D", Control="#4393C3", GDM="#74C476", Elderly="#FD8D3C")

cat("Loaded global settings.\n")

# ============================================================
# FIGURE 1: Study Design + UMAP Overview
# ============================================================
cat("Generating Figure 1...\n")

meta1 <- read.csv(file.path(FIG,"meta_GSE173193.csv"), row.names=1)
meta2 <- read.csv(file.path(FIG,"meta_Study2.csv"),    row.names=1)
meta1$cell_type <- factor(meta1$cell_type, levels=names(CT_COLORS))
meta2$cell_type <- factor(meta2$cell_type, levels=names(CT_COLORS))

# ── 1A: UMAP Study 1 colored by cell type ─────────────────
umap_ct <- function(df, title, pt=0.15, label=TRUE) {
  cents <- df %>% group_by(cell_type) %>%
    summarise(x=median(UMAP1), y=median(UMAP2), .groups="drop")
  cts_present <- unique(df$cell_type)
  cols <- CT_COLORS[names(CT_COLORS) %in% cts_present]
  p <- ggplot(df[sample(nrow(df)),], aes(UMAP1, UMAP2, color=cell_type)) +
    geom_point(size=pt, alpha=0.7, stroke=0) +
    scale_color_manual(values=cols, name="Cell type") +
    coord_fixed() + theme_nature() +
    theme(axis.line=element_blank(), axis.text=element_blank(),
          axis.ticks=element_blank(), axis.title=element_text(size=8),
          legend.position="none") +
    labs(title=title, x="UMAP1", y="UMAP2")
  if (label) {
    p <- p + ggrepel::geom_text_repel(
      data=cents, aes(x,y,label=cell_type), inherit.aes=FALSE,
      size=2.2, fontface="bold", color="black",
      box.padding=0.15, max.overlaps=20, segment.size=0.2)
  }
  p
}

# ── 1B: UMAP by condition ─────────────────────────────────
umap_cond <- function(df, title, pt=0.1) {
  conds_present <- unique(df$condition)
  cols <- COND_COLORS[names(COND_COLORS) %in% conds_present]
  ggplot(df[sample(nrow(df)),], aes(UMAP1,UMAP2,color=condition)) +
    geom_point(size=pt, alpha=0.6, stroke=0) +
    scale_color_manual(values=cols) +
    coord_fixed() + theme_nature() +
    theme(axis.line=element_blank(), axis.text=element_blank(),
          axis.ticks=element_blank(), legend.position="right",
          legend.key.size=unit(3,"mm")) +
    labs(title=title, x="UMAP1", y="UMAP2", color="Condition")
}

# ── 1C: Cell composition bar ─────────────────────────────
cell_comp <- function(df, study_label) {
  df2 <- df %>%
    filter(condition %in% c("PE","Control")) %>%
    group_by(condition, cell_type) %>% tally() %>%
    group_by(condition) %>%
    mutate(pct = n/sum(n)*100,
           condition=factor(condition, levels=c("Control","PE")))
  cts_present <- unique(df2$cell_type)
  cols <- CT_COLORS[names(CT_COLORS) %in% cts_present]
  ggplot(df2, aes(x=condition, y=pct, fill=cell_type)) +
    geom_col(width=0.7) +
    scale_fill_manual(values=cols, guide=guide_legend(ncol=1)) +
    scale_y_continuous(expand=c(0,0)) +
    theme_nature() +
    theme(legend.position="right", legend.key.size=unit(3,"mm"),
          axis.text.x=element_text(angle=30,hjust=1)) +
    labs(title=study_label, x=NULL, y="Cell proportion (%)", fill="Cell type")
}

# Check ggrepel
has_ggrepel <- requireNamespace("ggrepel", quietly=TRUE)

p1a <- umap_ct(meta1, "Cohort 1 (GSE173193, n=51,041)", label=has_ggrepel)
p1b <- umap_ct(meta2, "Cohort 2 (GSE298119+GSE282038, n=51,060)", label=has_ggrepel)
p1c <- umap_cond(meta1, "Cohort 1 by condition")
p1d <- umap_cond(meta2, "Cohort 2 by condition")
p1e <- cell_comp(meta1, "Cohort 1")
p1f <- cell_comp(meta2, "Cohort 2")

fig1 <- (p1a | p1b) / (p1c | p1d) / (p1e | p1f) +
  plot_annotation(
    title = "Figure 1. Single-cell transcriptomic landscape of the maternal-fetal interface in preeclampsia",
    subtitle = "Two independent cohorts; Harmony-corrected UMAP; cell types identified by canonical marker expression",
    tag_levels = "a",
    theme = theme(
      plot.title    = element_text(size=10, face="bold"),
      plot.subtitle = element_text(size=8, color="grey40"),
      plot.tag      = element_text(size=10, face="bold")
    )
  )

ggsave(file.path(FIG,"Figure1_overview.pdf"), fig1,
       width=183, height=230, units="mm", device=cairo_pdf)
ggsave(file.path(FIG,"Figure1_overview.png"), fig1,
       width=183, height=230, units="mm", dpi=300)
cat("Figure 1 saved.\n")

# ============================================================
# FIGURE 2: Cell-type annotation validation + CTB_IFN
# ============================================================
cat("Generating Figure 2...\n")

# 2A: Highlight CTB_IFN on UMAP
highlight_ct <- function(df, target_ct, title) {
  df2 <- df %>% mutate(
    highlight = ifelse(cell_type==target_ct, target_ct, "Other"),
    alpha_val = ifelse(cell_type==target_ct, 1.0, 0.25),
    size_val  = ifelse(cell_type==target_ct, 0.8, 0.15)
  )
  cols <- c(setNames("#C0392B", target_ct), Other="grey75")
  ggplot(df2[order(df2$highlight, decreasing=FALSE),],
         aes(UMAP1, UMAP2, color=highlight, size=size_val, alpha=alpha_val)) +
    geom_point(stroke=0) +
    scale_color_manual(values=cols) +
    scale_size_identity() + scale_alpha_identity() +
    coord_fixed() + theme_nature() +
    theme(axis.line=element_blank(), axis.text=element_blank(),
          axis.ticks=element_blank(), legend.position="none",
          plot.margin=margin(t=14, l=6, r=4, b=4, unit="pt"),
          plot.title=element_text(size=8, face="bold", hjust=0.5,
                                  margin=margin(t=2, b=2))) +
    labs(title=title, x="UMAP1", y="UMAP2")
}

p2a <- highlight_ct(meta1, "CTB_IFN", "CTB_IFN (IFN-stimulated trophoblasts)")
p2b <- highlight_ct(meta1, "EVT",     "EVT (extravillous trophoblasts)")
p2c <- highlight_ct(meta1, "dNK",     "dNK (decidual NK cells)")

# 2B: Condition proportion per cell type (PE vs Control)
prop_plot <- function(df, title) {
  df2 <- df %>% filter(condition %in% c("PE","Control")) %>%
    group_by(cell_type, condition) %>% tally() %>%
    group_by(cell_type) %>% mutate(pct=n/sum(n)*100) %>%
    mutate(condition=factor(condition, c("Control","PE")))
  cts_order <- df2 %>% filter(condition=="PE") %>%
    arrange(desc(pct)) %>% pull(cell_type)
  df2$cell_type <- factor(df2$cell_type, levels=cts_order)
  ggplot(df2, aes(x=cell_type, y=pct, fill=condition)) +
    geom_col(position="stack", width=0.75) +
    geom_hline(yintercept=50, linetype="dashed", color="grey60", linewidth=0.4) +
    scale_fill_manual(values=COND_COLORS) +
    scale_y_continuous(expand=c(0,0), limits=c(0,101)) +
    theme_nature() +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=8),
          legend.position="top") +
    labs(title=title, x=NULL, y="% of cells", fill=NULL)
}

p2d <- prop_plot(meta1, "Cohort 1: cell type composition (PE vs Control)")
p2e <- prop_plot(meta2, "Cohort 2: cell type composition (PE vs Control)")

fig2 <- (p2a | p2b | p2c) / (p2d | p2e) +
  plot_annotation(
    title = "Figure 2. Cell type annotation and disease-associated composition shifts",
    tag_levels = "a",
    theme = theme(plot.title=element_text(size=10,face="bold"),
                  plot.tag=element_text(size=10,face="bold"))
  ) + plot_layout(heights=c(1,1.2))

ggsave(file.path(FIG,"Figure2_annotation.pdf"), fig2,
       width=183, height=180, units="mm", device=cairo_pdf)
ggsave(file.path(FIG,"Figure2_annotation.png"), fig2,
       width=183, height=180, units="mm", dpi=300)
cat("Figure 2 saved.\n")

# ============================================================
# FIGURE 3: Cross-dataset L-R validation (CORE FIGURE)
# ============================================================
cat("Generating Figure 3...\n")

robust  <- read.csv(file.path(CELL,"robust_LR_pairs.csv"))
focal   <- read.csv(file.path(CELL,"robust_LR_focal.csv"))
lr1_all <- read.csv(file.path(CELL,"GSE173193/LR_PE_vs_Control_delta.csv"))
lr2_all <- read.csv(file.path(CELL,"Study2/LR_PE_vs_Control_delta.csv"))

# 3A: Cross-validation scatter — one point per robust focal pair
# Sample to avoid overplotting (take top 2000 by |mean_delta|)
set.seed(42)
scatter_df <- focal %>%
  filter(!is.na(delta_s1), !is.na(delta_s2)) %>%
  mutate(is_top = robust_score > quantile(robust_score, 0.90))

# Label top 15 pairs
top_lab <- focal %>% slice_head(n=15) %>%
  mutate(label=paste0(ligand,"-",receptor,"\n(",source,"→",target,")"))

p3a <- ggplot(scatter_df, aes(x=delta_s1, y=delta_s2)) +
  geom_hline(yintercept=0, color="grey80", linewidth=0.3) +
  geom_vline(xintercept=0, color="grey80", linewidth=0.3) +
  geom_point(aes(color=direction, alpha=is_top, size=is_top), stroke=0) +
  scale_color_manual(values=c(UP_in_PE="#D6604D", DOWN_in_PE="#2166AC"),
                     labels=c("UP in PE","DOWN in PE"), name=NULL) +
  scale_alpha_manual(values=c("TRUE"=0.8,"FALSE"=0.2), guide="none") +
  scale_size_manual( values=c("TRUE"=1.2,"FALSE"=0.5), guide="none") +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="grey50", linewidth=0.4) +
  theme_nature() +
  theme(legend.position=c(0.85,0.15)) +
  labs(title="Cross-cohort validation of L-R changes",
       x="ΔScore Cohort 1 (GSE173193)",
       y="ΔScore Cohort 2 (GSE298119+GSE282038)")

if (has_ggrepel && nrow(top_lab)>0) {
  p3a <- p3a + ggrepel::geom_text_repel(
    data=top_lab, aes(x=delta_s1, y=delta_s2, label=label),
    inherit.aes=FALSE, size=1.8, color="black",
    box.padding=0.3, max.overlaps=15, segment.size=0.2,
    segment.color="grey60")
}

# 3B: ΔScore heatmap per cell-type pair — Study 1
heatmap_delta <- function(df, title, ct_keep=NULL) {
  delta_mat <- df %>%
    {if (!is.null(ct_keep)) filter(., source %in% ct_keep & target %in% ct_keep) else .} %>%
    group_by(source, target) %>%
    summarise(mean_delta=mean(delta, na.rm=TRUE),
              n_up  =sum(delta>0.001, na.rm=TRUE),
              n_down=sum(delta< -0.001,na.rm=TRUE), .groups="drop")

  lim <- max(abs(delta_mat$mean_delta), na.rm=TRUE)
  ggplot(delta_mat, aes(x=target, y=source, fill=mean_delta)) +
    geom_tile(color="white", linewidth=0.3) +
    geom_text(aes(label=ifelse(abs(mean_delta)>0.30,
                               sprintf("%+.2f",mean_delta),"")),
              size=2.2, color="grey20", fontface="bold") +
    scale_fill_gradient2(low="#2166AC", mid="white", high="#D6604D",
                         limits=c(-lim, lim), name="Mean\nΔScore") +
    theme_nature() +
    theme(axis.text.x=element_text(angle=45,hjust=1,size=7),
          axis.text.y=element_text(size=7),
          legend.key.height=unit(8,"mm")) +
    coord_fixed() +
    labs(title=title, x="Receiver", y="Sender")
}

key_ct <- c("EVT","CTB","CTB_IFN","STB","dNK","dM","HBC","T_cell","Neutrophil","dS","Endo")
p3b <- heatmap_delta(lr1_all, "Cohort 1: ΔScore (PE–Control)", key_ct)
p3c <- heatmap_delta(lr2_all, "Cohort 2: ΔScore (PE–Control)", key_ct)

# 3D: Bubble plot — top 40 robust focal pairs
top_bub <- focal %>%
  group_by(direction) %>%
  slice_max(robust_score, n=20) %>% ungroup() %>%
  mutate(lr_label = paste0(ligand,"→",receptor),
         ct_pair  = paste0(source,"→",target))

p3d <- ggplot(top_bub,
  aes(x=reorder(lr_label, robust_score),
      y=reorder(ct_pair, abs(mean_delta)),
      size=robust_score, color=mean_delta)) +
  geom_point(alpha=0.85) +
  scale_color_gradient2(low="#2166AC", mid="#F7F7F7", high="#D6604D",
                        name="Mean\nΔScore") +
  scale_size_continuous(range=c(1,6), name="Robust\nscore") +
  facet_wrap(~ifelse(direction=="UP_in_PE","↑ UP in PE","↓ DOWN in PE"),
             scales="free_x", ncol=2) +
  theme_nature() +
  theme(axis.text.x=element_text(angle=50,hjust=1,size=6.5),
        axis.text.y=element_text(size=7),
        strip.text=element_text(size=9,face="bold"),
        panel.border=element_rect(fill=NA,color="grey80",linewidth=0.4)) +
  labs(title="Top robust L-R pairs (cross-validated, n=2 cohorts)",
       x="Ligand → Receptor", y="Sender → Receiver")

fig3 <- (p3a | (p3b / p3c)) / p3d +
  plot_annotation(
    title="Figure 3. Cross-dataset validation identifies robust L-R communication changes in PE",
    subtitle=sprintf("8,175 robust pairs (same direction, both cohorts); EVT-immune focal pairs shown (n=%d)", nrow(focal)),
    tag_levels="a",
    theme=theme(plot.title=element_text(size=10,face="bold"),
                plot.subtitle=element_text(size=8,color="grey40"),
                plot.tag=element_text(size=10,face="bold"))
  ) + plot_layout(heights=c(1.4,1.6))

ggsave(file.path(FIG,"Figure3_LR_crossvalidation.pdf"), fig3,
       width=183, height=240, units="mm", device=cairo_pdf)
ggsave(file.path(FIG,"Figure3_LR_crossvalidation.png"), fig3,
       width=183, height=240, units="mm", dpi=300)
cat("Figure 3 saved.\n")

# ============================================================
# FIGURE 4: Drug Target Discovery
# ============================================================
cat("Generating Figure 4...\n")

priority <- read.csv(file.path(CELL,"drug_targets_priority.csv"))

# Gene-level robust pair counts
gene_counts <- focal %>%
  pivot_longer(c(ligand,receptor), values_to="gene", names_to="role") %>%
  filter(!is.na(gene)) %>%
  group_by(gene) %>%
  summarise(n_UP   = sum(direction=="UP_in_PE",   na.rm=TRUE),
            n_DOWN = sum(direction=="DOWN_in_PE",  na.rm=TRUE),
            n_total= n(), .groups="drop")

plot_df <- priority %>%
  left_join(gene_counts, by="gene") %>%
  mutate(
    n_total = replace_na(n_total, 0),
    n_UP    = replace_na(n_UP, 0),
    n_DOWN  = replace_na(n_DOWN, 0),
    phase_cat = case_when(
      max_phase >= 3 ~ "Approved / Phase 3-4",
      max_phase == 2 ~ "Phase 2",
      max_phase == 1 ~ "Phase 1",
      TRUE           ~ "Preclinical"
    ),
    phase_cat = factor(phase_cat,
      levels=c("Approved / Phase 3-4","Phase 2","Phase 1","Preclinical")),
    dir_label = ifelse(direction=="UP","UP in PE","DOWN in PE"),
    gene_label = paste0(gene, "\n(", drug, ")")
  ) %>%
  arrange(desc(n_total))

PHASE_COLS <- c("Approved / Phase 3-4"="#1A9641",
                "Phase 2"="#78C679",
                "Phase 1"="#FEE391",
                "Preclinical"="#D9D9D9")

# 4A: Lollipop chart
p4a <- ggplot(plot_df %>% head(12),
  aes(x=reorder(gene, n_total), y=n_total, color=phase_cat)) +
  geom_segment(aes(xend=gene, y=0, yend=n_total), linewidth=2, alpha=0.7) +
  geom_point(aes(size=max_phase+1), alpha=0.9) +
  geom_text(aes(label=phase_cat, hjust=ifelse(n_total>200,-0.05,1.1)),
            size=2.2, color="black") +
  coord_flip() +
  scale_color_manual(values=PHASE_COLS, name="Drug phase") +
  scale_size_continuous(range=c(3,9), name="Clinical\nphase") +
  scale_y_continuous(expand=c(0,10)) +
  theme_nature() +
  theme(legend.position="none") +
  labs(title="Druggable targets in cross-validated L-R pairs",
       x=NULL, y="N robust L-R pairs")

# 4B: Direction split (UP vs DOWN) colored bar
dir_df <- plot_df %>% head(12) %>%
  select(gene, n_UP, n_DOWN, phase_cat) %>%
  pivot_longer(c(n_UP,n_DOWN), names_to="dir", values_to="n") %>%
  mutate(n = ifelse(dir=="n_DOWN",-n,n),
         dir_label=ifelse(dir=="n_UP","UP in PE","DOWN in PE"))

p4b <- ggplot(dir_df, aes(x=reorder(gene,abs(n)), y=n, fill=dir_label)) +
  geom_col(width=0.65) +
  geom_hline(yintercept=0, color="black", linewidth=0.3) +
  coord_flip() +
  scale_fill_manual(values=c("UP in PE"="#D6604D","DOWN in PE"="#2166AC"),
                    name=NULL) +
  theme_nature() + theme(legend.position="top") +
  labs(title="Dysregulation direction",
       x=NULL, y="N robust L-R pairs\n(UP →  / ← DOWN)")

# 4C: FN1-axis network schematic (manual ggplot drawing)
nodes <- data.frame(
  gene = c("FN1","PLAUR","CD44","ITGB1","EVT","dM","Neutrophil","Endo","dNK"),
  x    = c(0,   1.5, 1.5, 1.5,  -1.5,  -1.5, -1.5, -1.5, -1.5),
  y    = c(0,   1,   0,  -1,     1.5,   0.5, -0.5, -1.5,  1.0),
  type = c("ligand","receptor","receptor","receptor",
           "EVT","dM","Neutrophil","Endo","dNK")
)
edges <- data.frame(
  from=c("EVT","Neutrophil","dM","EVT"),
  to  =c("PLAUR","PLAUR","CD44","ITGB1"),
  label=c("FN1→PLAUR","FN1→PLAUR","FN1→CD44","FN1→ITGB1"),
  col =c("#D6604D","#D6604D","#E07B54","#E8A080")
)

# Draw as simple annotated plot
p4c <- ggplot() +
  # Receptor nodes
  geom_point(data=nodes %>% filter(type %in% c("receptor")),
             aes(x,y), size=12, color="#2166AC", alpha=0.15) +
  geom_text(data=nodes %>% filter(type %in% c("receptor")),
            aes(x,y,label=gene), size=3, fontface="bold", color="#1A5276") +
  # Cell type nodes
  geom_point(data=nodes %>% filter(type %in% c("EVT","dM","Neutrophil","Endo","dNK")),
             aes(x,y,color=type), size=14, alpha=0.25) +
  geom_text(data=nodes %>% filter(type %in% c("EVT","dM","Neutrophil","Endo","dNK")),
            aes(x,y,label=type), size=2.5, fontface="bold") +
  # FN1 hub
  geom_point(data=nodes %>% filter(type=="ligand"), aes(x,y),
             size=16, color="#D6604D", alpha=0.3) +
  geom_text(data=nodes %>% filter(type=="ligand"), aes(x,y,label=gene),
            size=4, fontface="bold", color="#922B21") +
  # Arrows (approximate)
  annotate("segment", x=-1.2, xend=-0.2, y=1.5, yend=0.15,
           arrow=arrow(length=unit(2,"mm"),type="closed"),
           color="#D6604D", linewidth=0.6) +
  annotate("segment", x=-1.2, xend=-0.2, y=0.5, yend=0.05,
           arrow=arrow(length=unit(2,"mm"),type="closed"),
           color="#D6604D", linewidth=0.6) +
  annotate("segment", x=-1.2, xend=-0.2, y=-0.5, yend=-0.05,
           arrow=arrow(length=unit(2,"mm"),type="closed"),
           color="#D6604D", linewidth=0.6) +
  annotate("segment", x=0.2, xend=1.2, y=0.1, yend=1,
           arrow=arrow(length=unit(2,"mm"),type="closed"),
           color="#2166AC", linewidth=0.6, linetype="dashed") +
  annotate("segment", x=0.2, xend=1.2, y=0,   yend=0,
           arrow=arrow(length=unit(2,"mm"),type="closed"),
           color="#2166AC", linewidth=0.6, linetype="dashed") +
  annotate("segment", x=0.2, xend=1.2, y=-0.1, yend=-1,
           arrow=arrow(length=unit(2,"mm"),type="closed"),
           color="#2166AC", linewidth=0.6, linetype="dashed") +
  annotate("text", x=0, y=-2.2,
           label="FN1-PLAUR/CD44/ITGB1 axis: UP in PE across both cohorts",
           size=2.8, fontface="italic", color="grey40") +
  scale_color_manual(values=CT_COLORS) +
  coord_fixed(xlim=c(-2.5,2.5), ylim=c(-2.5,2)) +
  theme_void() + theme(legend.position="none") +
  labs(title="FN1 as communication hub in PE")

fig4 <- (p4a | p4b) / p4c +
  plot_annotation(
    title="Figure 4. Druggable targets identified from cross-validated L-R pairs",
    subtitle="Targets ranked by N robust L-R pairs × clinical evidence; approved drugs highlighted",
    tag_levels="a",
    theme=theme(plot.title=element_text(size=10,face="bold"),
                plot.subtitle=element_text(size=8,color="grey40"),
                plot.tag=element_text(size=10,face="bold"))
  ) + plot_layout(heights=c(1.2,1))

ggsave(file.path(FIG,"Figure4_drug_targets.pdf"), fig4,
       width=183, height=200, units="mm", device=cairo_pdf)
ggsave(file.path(FIG,"Figure4_drug_targets.png"), fig4,
       width=183, height=200, units="mm", dpi=300)
cat("Figure 4 saved.\n")

cat("\n===== ALL MAIN FIGURES COMPLETE =====\n")
cat("Saved to C:/geo_work/figures/\n")
cat("  Figure1_overview.{pdf,png}\n")
cat("  Figure2_annotation.{pdf,png}\n")
cat("  Figure3_LR_crossvalidation.{pdf,png}\n")
cat("  Figure4_drug_targets.{pdf,png}\n")
