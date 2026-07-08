# Supplemental Figures — Nature-level aesthetics
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(scales)
})

FIG  <- "C:/geo_work/figures"
CELL <- "C:/geo_work/cellchat"
DEG  <- "C:/geo_work/DEG"

theme_nature <- function(base_size=9) {
  theme_classic(base_size=base_size) +
    theme(text=element_text(family="sans",color="black"),
          axis.text=element_text(color="black",size=base_size-1),
          axis.title=element_text(size=base_size),
          axis.line=element_line(color="black",linewidth=0.4),
          axis.ticks=element_line(color="black",linewidth=0.3),
          legend.text=element_text(size=base_size-1),
          legend.title=element_text(size=base_size),
          legend.key.size=unit(3,"mm"),
          plot.title=element_text(size=base_size+1,face="bold",hjust=0),
          strip.background=element_blank(),
          strip.text=element_text(size=base_size,face="bold"),
          panel.grid=element_blank())
}

CT_COLORS <- c(
  CTB="#E8A87C", CTB_IFN="#C0392B", CTB_prolif="#F0A500",
  EVT="#2E86AB", STB="#A23B72", HBC="#F18F01",
  dM="#C73E1D",  dNK="#3B1F2B",  dS="#44BBA4",
  T_cell="#E94F37", B_cell="#393E41", Neutrophil="#6B4226",
  Endo="#55B4B0", Eryth="#D4A5A5", MK_Plt="#B0B0B0",
  Mast_cell="#7B2D8B", Stromal="#90BE6D"
)

# ============================================================
# FIGURE S1: Sample-level QC metrics
# ============================================================
cat("Generating Figure S1 (QC)...\n")

meta1 <- read.csv(file.path(FIG,"meta_GSE173193.csv"), row.names=1)
meta2 <- read.csv(file.path(FIG,"meta_Study2.csv"),    row.names=1)

# Load full QC fields from processed objects
# (meta CSV only has UMAP + cell_type + condition + orig.ident)
# We'll create a summary from cell counts per sample

cell_summary <- function(df, study_label) {
  df %>% group_by(orig.ident, condition) %>%
    tally(name="n_cells") %>%
    mutate(study=study_label)
}

cs1 <- cell_summary(meta1, "Cohort 1")
cs2 <- cell_summary(meta2, "Cohort 2") %>%
  rename(orig.ident=orig.ident)

# Cell counts per sample
pS1a <- ggplot(cs1, aes(x=reorder(orig.ident,n_cells), y=n_cells, fill=condition)) +
  geom_col(width=0.7) +
  scale_fill_manual(values=c(PE="#D6604D",Control="#4393C3",
                              GDM="#74C476",Elderly="#9ECAE1"),name="Condition") +
  scale_y_continuous(expand=c(0,0), labels=comma) +
  coord_flip() + theme_nature() +
  labs(title="Cohort 1: cells per sample (post-QC)", x=NULL, y="N cells")

pS1b <- ggplot(cs2, aes(x=reorder(orig.ident,n_cells), y=n_cells, fill=condition)) +
  geom_col(width=0.7) +
  scale_fill_manual(values=c(PE="#D6604D",Control="#4393C3"),name="Condition") +
  scale_y_continuous(expand=c(0,0), labels=comma) +
  coord_flip() + theme_nature() +
  labs(title="Cohort 2: cells per sample (post-QC)", x=NULL, y="N cells")

# Cell type per sample breakdown
ct_per_sample <- function(df, title) {
  df2 <- df %>% group_by(orig.ident, cell_type, condition) %>% tally() %>%
    group_by(orig.ident) %>% mutate(pct=n/sum(n)*100)
  cts_present <- unique(df2$cell_type)
  cols <- CT_COLORS[names(CT_COLORS) %in% cts_present]
  ggplot(df2, aes(x=orig.ident, y=pct, fill=cell_type)) +
    geom_col(width=0.8) +
    scale_fill_manual(values=cols, guide=guide_legend(ncol=2)) +
    scale_y_continuous(expand=c(0,0)) +
    theme_nature() +
    theme(axis.text.x=element_text(angle=45,hjust=1,size=7),
          legend.key.size=unit(2.5,"mm"),legend.text=element_text(size=7)) +
    labs(title=title, x="Sample", y="Cell proportion (%)", fill="Cell type")
}

pS1c <- ct_per_sample(meta1, "Cohort 1: cell type per sample")
pS1d <- ct_per_sample(meta2, "Cohort 2: cell type per sample")

figS1 <- (pS1a | pS1b) / (pS1c | pS1d) +
  plot_annotation(
    title="Figure S1. Sample composition and quality control summary",
    tag_levels="a",
    theme=theme(plot.title=element_text(size=10,face="bold"),
                plot.tag=element_text(size=10,face="bold"))
  )

ggsave(file.path(FIG,"FigureS1_QC.pdf"), figS1,
       width=183, height=200, units="mm", device=cairo_pdf)
ggsave(file.path(FIG,"FigureS1_QC.png"), figS1,
       width=183, height=200, units="mm", dpi=300)
cat("Figure S1 saved.\n")

# ============================================================
# FIGURE S2: DEG results
# ============================================================
cat("Generating Figure S2 (DEG)...\n")

load_deg <- function(study_id) {
  f <- file.path(DEG, study_id, "all_sig_DEGs.csv")
  if (!file.exists(f)) return(NULL)
  read.csv(f) %>% mutate(study=study_id)
}

deg1 <- load_deg("GSE173193")
deg2 <- load_deg("Study2")

deg_bar <- function(df, title) {
  if (is.null(df) || nrow(df)==0) return(NULL)
  df2 <- df %>%
    mutate(direction=ifelse(log2FoldChange>0,"UP in PE","DOWN in PE")) %>%
    group_by(cell_type, direction) %>% tally() %>%
    mutate(n2 = ifelse(direction=="DOWN in PE",-n,n))

  n_total <- df %>% group_by(cell_type) %>% tally(name="total")
  order_ct <- n_total %>% arrange(desc(total)) %>% pull(cell_type)
  df2$cell_type <- factor(df2$cell_type, levels=order_ct)

  ggplot(df2, aes(x=cell_type, y=n2, fill=direction)) +
    geom_col(width=0.7) +
    geom_hline(yintercept=0, color="black", linewidth=0.3) +
    scale_fill_manual(values=c("UP in PE"="#D6604D","DOWN in PE"="#2166AC"),name=NULL) +
    theme_nature() +
    theme(axis.text.x=element_text(angle=45,hjust=1),
          legend.position="top") +
    labs(title=title, x=NULL, y="N significant DEGs\n(FDR<5%, |LFC|>0.5)")
}

# Top DEG dot plot per study
deg_dot <- function(df, title, top_n=4) {
  if (is.null(df) || nrow(df)==0) return(NULL)
  # Only include genes appearing in >=2 cell types to avoid sparse rows
  gene_ct_count <- df %>% group_by(gene) %>% summarise(n_cts=n_distinct(cell_type))
  top_genes <- df %>%
    group_by(cell_type) %>%
    slice_max(abs(log2FoldChange), n=top_n) %>% ungroup() %>%
    left_join(gene_ct_count, by="gene") %>%
    filter(n_cts >= 2 | cell_type %in% c("dM","CTB","HBC"))
  ggplot(top_genes,
    aes(x=cell_type, y=reorder(gene,log2FoldChange),
        color=log2FoldChange, size=-log10(padj+1e-300))) +
    geom_point() +
    scale_color_gradient2(low="#2166AC",mid="white",high="#D6604D",
                          name="log2FC") +
    scale_size_continuous(range=c(1,5), name="-log10\n(FDR)") +
    theme_nature() +
    theme(axis.text.x=element_text(angle=45,hjust=1,size=7.5),
          axis.text.y=element_text(size=6.5),
          panel.grid.major.y=element_line(color="grey92",linewidth=0.3)) +
    labs(title=title, x=NULL, y=NULL)
}

pS2a <- deg_bar(deg1, "Cohort 1: DEGs per cell type (PE vs Control)")
pS2b <- deg_bar(deg2, "Cohort 2: DEGs per cell type (PE vs Control)*")
pS2c <- deg_dot(deg1, "Cohort 1: top DEGs")
pS2d <- deg_dot(deg2, "Cohort 2: top DEGs")

panels <- list(pS2a,pS2b,pS2c,pS2d)
panels <- panels[!sapply(panels,is.null)]

if (length(panels) >= 2) {
  figS2 <- (panels[[1]] | panels[[2]]) /
            (if (length(panels)>=4) panels[[3]]|panels[[4]] else panels[[3]]) +
    plot_annotation(
      title="Figure S2. Pseudo-bulk DESeq2 differential expression (PE vs Control)",
      caption="*Cohort 2 DEG analysis used n=1 control sample; results are exploratory",
      tag_levels="a",
      theme=theme(plot.title=element_text(size=10,face="bold"),
                  plot.caption=element_text(size=7,color="grey40"),
                  plot.tag=element_text(size=10,face="bold"))
    )
  ggsave(file.path(FIG,"FigureS2_DEG.pdf"), figS2,
         width=183, height=220, units="mm", device=cairo_pdf)
  ggsave(file.path(FIG,"FigureS2_DEG.png"), figS2,
         width=183, height=220, units="mm", dpi=300)
  cat("Figure S2 saved.\n")
}

# ============================================================
# FIGURE S3: Full robust L-R landscape
# ============================================================
cat("Generating Figure S3 (robust L-R full heatmaps)...\n")

robust <- read.csv(file.path(CELL,"robust_LR_pairs.csv"))

# S3A: Count of robust pairs per cell-type dyad
ct_summary <- robust %>%
  group_by(source, target, direction) %>%
  summarise(n=n(), mean_rs=mean(robust_score), .groups="drop")

pS3a <- ggplot(ct_summary %>% filter(direction=="UP_in_PE"),
  aes(x=target, y=source, size=n, fill=mean_rs)) +
  geom_point(shape=21, color="white", stroke=0.3) +
  scale_fill_gradient(low="#FDBE85",high="#D94701",name="Mean\nrobust\nscore") +
  scale_size_continuous(range=c(1,12),name="N robust\nUP pairs") +
  theme_nature() +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7.5),
        panel.grid.major=element_line(color="grey92",linewidth=0.3)) +
  labs(title="Robust UP-in-PE L-R pairs",
       x="Receiver", y="Sender")

pS3b <- ggplot(ct_summary %>% filter(direction=="DOWN_in_PE"),
  aes(x=target, y=source, size=n, fill=mean_rs)) +
  geom_point(shape=21, color="white", stroke=0.3) +
  scale_fill_gradient(low="#C6DBEF",high="#084594",name="Mean\nrobust\nscore") +
  scale_size_continuous(range=c(1,12),name="N robust\nDOWN pairs") +
  theme_nature() +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7.5),
        panel.grid.major=element_line(color="grey92",linewidth=0.3)) +
  labs(title="Robust DOWN-in-PE L-R pairs",
       x="Receiver", y="Sender")

# S3C: Top 10 ligands and receptors
top_genes_lr <- bind_rows(
  robust %>% count(ligand, direction, name="n") %>% rename(gene=ligand) %>% mutate(role="Ligand"),
  robust %>% count(receptor, direction, name="n") %>% rename(gene=receptor) %>% mutate(role="Receptor")
) %>% filter(!is.na(gene)) %>%
  group_by(role, direction) %>%
  slice_max(n, n=10) %>% ungroup()

pS3c <- ggplot(top_genes_lr %>% filter(direction=="UP_in_PE"),
  aes(x=reorder(gene,n), y=n, fill=role)) +
  geom_col(width=0.7) + coord_flip() +
  scale_fill_manual(values=c(Ligand="#D6604D",Receptor="#4393C3")) +
  facet_wrap(~role, scales="free") +
  theme_nature() + theme(legend.position="none") +
  labs(title="Top genes in UP-in-PE robust pairs",
       x=NULL, y="N robust pairs")

pS3d <- ggplot(top_genes_lr %>% filter(direction=="DOWN_in_PE"),
  aes(x=reorder(gene,n), y=n, fill=role)) +
  geom_col(width=0.7) + coord_flip() +
  scale_fill_manual(values=c(Ligand="#D6604D",Receptor="#4393C3")) +
  facet_wrap(~role, scales="free") +
  theme_nature() + theme(legend.position="none") +
  labs(title="Top genes in DOWN-in-PE robust pairs",
       x=NULL, y="N robust pairs")

figS3 <- (pS3a | pS3b) / (pS3c | pS3d) +
  plot_annotation(
    title="Figure S3. Complete landscape of cross-validated L-R communication changes in PE",
    subtitle=sprintf("Total: %d robust pairs (UP=%d, DOWN=%d)",
                     nrow(robust), sum(robust$direction=="UP_in_PE"),
                     sum(robust$direction=="DOWN_in_PE")),
    tag_levels="a",
    theme=theme(plot.title=element_text(size=10,face="bold"),
                plot.subtitle=element_text(size=8,color="grey40"),
                plot.tag=element_text(size=10,face="bold"))
  )

ggsave(file.path(FIG,"FigureS3_robust_LR_landscape.pdf"), figS3,
       width=183, height=220, units="mm", device=cairo_pdf)
ggsave(file.path(FIG,"FigureS3_robust_LR_landscape.png"), figS3,
       width=183, height=220, units="mm", dpi=300)
cat("Figure S3 saved.\n")

cat("\n===== ALL SUPPLEMENTAL FIGURES COMPLETE =====\n")
cat("  FigureS1_QC.{pdf,png}\n")
cat("  FigureS2_DEG.{pdf,png}\n")
cat("  FigureS3_robust_LR_landscape.{pdf,png}\n")
