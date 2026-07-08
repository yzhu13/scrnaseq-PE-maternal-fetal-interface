# Script: 06b_robust_LR_crossvalidation.R
# Purpose: Find L-R pairs CONSISTENTLY dysregulated in PE across BOTH studies
#          This is the CORE NOVELTY of the paper
# Date: 2026-06-26
# Input:   C:/geo_work/cellchat/GSE173193/LR_PE_vs_Control_delta.csv
#          C:/geo_work/cellchat/Study2/LR_PE_vs_Control_delta.csv
# Output:  C:/geo_work/cellchat/robust_LR_pairs.csv
#          C:/geo_work/figures/robust_LR_*.png

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(tidyr)
})
set.seed(42)

OUT_DIR <- "C:/geo_work/cellchat"
FIG_DIR <- "C:/geo_work/figures"

DELTA_THRESHOLD <- 0.001
SCORE_MIN       <- 0.001

cat("Loading L-R delta scores from both studies...\n")
lr1 <- read.csv(file.path(OUT_DIR, "GSE173193/LR_PE_vs_Control_delta.csv"))
lr2 <- read.csv(file.path(OUT_DIR, "Study2/LR_PE_vs_Control_delta.csv"))
cat(sprintf("Study 1: %d | Study 2: %d L-R entries\n", nrow(lr1), nrow(lr2)))

# Harmonize cell type names
ct_map <- c("CTB_prolif"="CTB")
lr2 <- lr2 %>% mutate(source=recode(source,!!!ct_map), target=recode(target,!!!ct_map))

# Filter changed pairs
lr1_sig <- lr1 %>% filter(abs(delta)>=DELTA_THRESHOLD, score_PE>=SCORE_MIN|score_CTL>=SCORE_MIN)
lr2_sig <- lr2 %>% filter(abs(delta)>=DELTA_THRESHOLD, score_PE>=SCORE_MIN|score_CTL>=SCORE_MIN)
cat(sprintf("Changed pairs: Study1=%d | Study2=%d\n", nrow(lr1_sig), nrow(lr2_sig)))

# Cross-validation
make_key <- function(df) mutate(df, key=paste0(source,"_",target,"_",ligand,"_",receptor))
lr1_key <- make_key(lr1_sig)
lr2_key <- make_key(lr2_sig)
shared  <- intersect(lr1_key$key, lr2_key$key)
cat(sprintf("Pairs changed in BOTH studies: %d\n", length(shared)))

robust <- inner_join(
  lr1_key %>% filter(key %in% shared) %>%
    select(key,source,target,ligand,receptor,direction,
           delta_s1=delta, score_PE_s1=score_PE, score_CTL_s1=score_CTL),
  lr2_key %>% filter(key %in% shared) %>%
    select(key, direction_s2=direction,
           delta_s2=delta, score_PE_s2=score_PE, score_CTL_s2=score_CTL),
  by="key"
) %>%
  filter(direction==direction_s2) %>%
  mutate(mean_delta  = (delta_s1+delta_s2)/2,
         robust_score = abs(mean_delta)*sqrt(abs(delta_s1*delta_s2))) %>%
  arrange(desc(robust_score))

cat(sprintf("\nROBUST PAIRS (same direction, both studies): %d\n", nrow(robust)))
cat(sprintf("  UP in PE:   %d\n", sum(robust$direction=="UP_in_PE")))
cat(sprintf("  DOWN in PE: %d\n", sum(robust$direction=="DOWN_in_PE")))

write.csv(robust, file.path(OUT_DIR,"robust_LR_pairs.csv"), row.names=FALSE)

# Focal: EVT-immune
key_ct <- c("EVT","CTB","STB","CTB_IFN","dNK","dM","HBC","T_cell","Neutrophil","dS","Endo")
robust_focal <- robust %>% filter(source %in% key_ct, target %in% key_ct) %>%
  arrange(desc(robust_score))
write.csv(robust_focal, file.path(OUT_DIR,"robust_LR_focal.csv"), row.names=FALSE)
cat(sprintf("Focal (EVT-immune) robust pairs: %d\n", nrow(robust_focal)))

cat("\nTop 30 robust pairs:\n")
print(head(robust[,c("source","target","ligand","receptor","direction","delta_s1","delta_s2","robust_score")],30),
      row.names=FALSE)

# ── Bubble plot ──────────────────────────────────────────
if (nrow(robust_focal) > 0) {
  plot_data <- robust_focal %>% slice_head(n=50) %>%
    mutate(lr_label=paste0(ligand,"-",receptor),
           ct_pair =paste0(source,"→",target))

  p_bub <- ggplot(plot_data,
    aes(x=lr_label, y=ct_pair, size=robust_score, color=mean_delta)) +
    geom_point(alpha=0.85) +
    scale_color_gradient2(low="#2166AC",mid="#F7F7F7",high="#D6604D",
                          name="Mean ΔScore\n(PE-Control)") +
    scale_size_continuous(range=c(2,9), name="Robust\nScore") +
    facet_wrap(~direction, ncol=1, scales="free_x") +
    theme_bw(11) +
    theme(axis.text.x=element_text(angle=50,hjust=1,size=7),
          strip.background=element_rect(fill="#2C3E50"),
          strip.text=element_text(color="white",face="bold")) +
    labs(title="Robust L-R pairs: consistent PE dysregulation across 2 independent cohorts",
         x="Ligand-Receptor", y="Sender→Receiver")

  png(file.path(FIG_DIR,"robust_LR_bubble.png"), 1600, 900)
  print(p_bub); dev.off()
  cat("robust_LR_bubble.png saved\n")
}

# ── Scatter: delta S1 vs S2 ─────────────────────────────
p_scat <- ggplot(robust_focal, aes(x=delta_s1, y=delta_s2, color=direction)) +
  geom_point(alpha=0.6, size=2) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="gray50") +
  geom_hline(yintercept=0, color="gray80") + geom_vline(xintercept=0, color="gray80") +
  scale_color_manual(values=c(UP_in_PE="#D6604D", DOWN_in_PE="#2166AC")) +
  theme_bw(12) +
  labs(title="Cross-cohort validation of L-R interaction changes in PE",
       x="ΔScore Study 1 (GSE173193)",
       y="ΔScore Study 2 (GSE298119+GSE282038)",
       color="Direction in PE")
png(file.path(FIG_DIR,"robust_LR_scatter.png"), 850, 750)
print(p_scat); dev.off()
cat("robust_LR_scatter.png saved\n")

# ── Cell-type pair summary ────────────────────────────────
ct_sum <- robust_focal %>%
  group_by(source, target, direction) %>%
  summarise(n=n(), mean_rs=mean(robust_score), .groups="drop")

p_heat <- ggplot(ct_sum %>% filter(direction=="UP_in_PE"),
                  aes(x=target, y=source, fill=n, size=mean_rs)) +
  geom_point(shape=21, color="white") +
  scale_fill_gradient(low="#FEE8C8", high="#D7301F", name="N robust\nUP pairs") +
  scale_size_continuous(range=c(3,14)) +
  theme_minimal(12) + theme(axis.text.x=element_text(angle=45,hjust=1)) +
  labs(title="Robust UP-regulated pairs (PE): sender-receiver overview",
       x="Receiver", y="Sender")
png(file.path(FIG_DIR,"robust_LR_celltype_heatmap.png"), 1000, 800)
print(p_heat); dev.off()
cat("Cell-type heatmap saved\n")

cat("\n===== CROSS-VALIDATION COMPLETE =====\n")
cat("Next: scripts/06c_drug_target_discovery.R\n")
