suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(scales)
})
FIG  <- "C:/geo_work/figures"
CELL <- "C:/geo_work/cellchat"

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
  CTB="#E8A87C",CTB_IFN="#C0392B",CTB_prolif="#F0A500",
  EVT="#2E86AB",STB="#A23B72",HBC="#F18F01",
  dM="#C73E1D",dNK="#3B1F2B",dS="#44BBA4",
  T_cell="#E94F37",B_cell="#393E41",Neutrophil="#6B4226",
  Endo="#55B4B0",Eryth="#D4A5A5",MK_Plt="#B0B0B0",
  Mast_cell="#7B2D8B",Stromal="#90BE6D"
)

PHASE_COLS <- c("Approved / Phase 3-4"="#1A9641","Phase 2"="#78C679",
                "Phase 1"="#FEE391","Preclinical"="#D9D9D9")

cat("Generating Figure 4...\n")
priority <- read.csv(file.path(CELL,"drug_targets_priority.csv"))
focal    <- read.csv(file.path(CELL,"robust_LR_focal.csv"))

# priority.csv already has n_UP, n_DOWN from 06c script
plot_df <- priority %>%
  mutate(
    n_UP    = replace_na(n_UP,    0),
    n_DOWN  = replace_na(n_DOWN,  0),
    n_total = n_UP + n_DOWN,
    phase_cat = case_when(
      max_phase >= 3 ~ "Approved / Phase 3-4",
      max_phase == 2 ~ "Phase 2",
      max_phase == 1 ~ "Phase 1",
      TRUE           ~ "Preclinical"),
    phase_cat = factor(phase_cat, levels=names(PHASE_COLS))
  ) %>%
  arrange(desc(n_total))

top12 <- head(plot_df, 12)

# 4A: Lollipop
p4a <- ggplot(top12, aes(x=reorder(gene,n_total), y=n_total, color=phase_cat)) +
  geom_segment(aes(xend=gene,y=0,yend=n_total), linewidth=2.5, alpha=0.6) +
  geom_point(aes(size=max_phase+1)) +
  coord_flip() +
  scale_color_manual(values=PHASE_COLS, name="Clinical phase") +
  scale_size_continuous(range=c(4,10), guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0, 0.15))) +
  theme_nature() +
  theme(legend.position="right") +
  labs(title="Druggable targets in robust L-R pairs",
       subtitle="N robust pairs × clinical evidence",
       x=NULL, y="N robust L-R pairs")

# 4B: UP/DOWN bar
dir_df <- top12 %>%
  select(gene, n_UP, n_DOWN, phase_cat) %>%
  mutate(n_DOWN_neg = -n_DOWN) %>%
  pivot_longer(c(n_UP,n_DOWN_neg), names_to="dir", values_to="n") %>%
  mutate(dir_label=ifelse(dir=="n_UP","↑ UP in PE","↓ DOWN in PE"))

p4b <- ggplot(dir_df, aes(x=reorder(gene,abs(n)), y=n, fill=dir_label)) +
  geom_col(width=0.65) +
  geom_hline(yintercept=0, color="black", linewidth=0.3) +
  coord_flip() +
  scale_fill_manual(values=c("↑ UP in PE"="#D6604D","↓ DOWN in PE"="#2166AC"), name=NULL) +
  theme_nature() + theme(legend.position="top") +
  labs(title="Direction in PE",
       x=NULL, y="← DOWN    UP →\nN robust pairs")

# 4C: Mechanistic model (PE communication network)
# Simple schematic: EVT at center, key signals radiating
model_nodes <- data.frame(
  label = c("EVT","dM","Neutrophil","Endo","dNK","dS","CTB_IFN"),
  x     = c( 0,   1.8,  1.0,      0,    -1.0, -1.8,  0.6),
  y     = c( 0,   0.5,  1.6,     -1.8,   1.6,  0.5,  -0.8),
  col   = c("#2E86AB","#C73E1D","#6B4226","#55B4B0","#3B1F2B","#44BBA4","#C0392B"),
  size  = c(5,4,4,4,4,4,3.5)
)
model_edges <- data.frame(
  x1=c(0, 0, 0, 0, 0.3, 0.3),  y1=c(0, 0, 0, 0,-0.6,-0.6),
  x2=c(1.6,0.8,0,-0.8,-0.8,0), y2=c(0.4,1.4,-1.6,1.4,0.4,-1.6),
  label=c("FN1→CD44","FN1→PLAUR","NAMPT→INSR","FN1→ITGB1","IFN-λ→IFNLR1","IFN-λ→IFNLR1"),
  col  =c("#D6604D","#D6604D","#E07020","#D6604D","#C0392B","#C0392B"),
  UP   =c(TRUE,TRUE,TRUE,TRUE,TRUE,TRUE)
)

p4c <- ggplot() +
  geom_segment(data=model_edges,
    aes(x=x1,y=y1,xend=x2,yend=y2,color=col),
    linewidth=1.2, alpha=0.7,
    arrow=arrow(length=unit(2.5,"mm"),type="closed")) +
  geom_point(data=model_nodes,
    aes(x,y,fill=col,size=size), shape=21, color="white", stroke=1.2) +
  geom_text(data=model_nodes,
    aes(x,y,label=label), size=2.6, fontface="bold", color="black",
    vjust=-1.4) +
  geom_text(data=model_edges %>% mutate(
      lx = (x1+x2)/2 + c(0,0,0,0, 0.15,-0.15),
      ly = (y1+y2)/2 + c(0.15,0.15,0.15,0.15, 0.18, 0.18)),
    aes(x=lx, y=ly, label=label, color=col),
    size=1.9, fontface="italic") +
  scale_fill_identity() + scale_color_identity() +
  scale_size_identity() +
  coord_fixed(xlim=c(-2.5,2.5), ylim=c(-2.5,2.3)) +
  theme_void() +
  labs(title="PE: disrupted cell-cell communication",
       subtitle="Red arrows: UP in PE (both cohorts)")

fig4 <- (p4a | p4b) / p4c +
  plot_annotation(
    title="Figure 4. Druggable targets identified from cross-validated L-R communication pairs",
    subtitle="FN1-PLAUR/CD44/ITGB1 and NAMPT-INSR axes consistently activated in PE; EGFR and Metformin are approved drugs",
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
