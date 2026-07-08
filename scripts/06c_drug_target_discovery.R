# Script: 06c_drug_target_discovery.R
# Purpose: Drug target discovery from robust L-R pairs
# Date: 2026-06-26
# Input:   C:/geo_work/cellchat/robust_LR_focal.csv
# Output:  C:/geo_work/cellchat/drug_targets_*.csv, figures/drug_target_*.png

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(httr)
  library(jsonlite)
})

OUT_DIR <- "C:/geo_work/cellchat"
FIG_DIR <- "C:/geo_work/figures"
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b

cat("Loading robust L-R pairs...\n")
robust <- read.csv(file.path(OUT_DIR, "robust_LR_focal.csv"))
cat(sprintf("Focal robust pairs: %d (UP: %d, DOWN: %d)\n",
            nrow(robust), sum(robust$direction=="UP_in_PE"),
            sum(robust$direction=="DOWN_in_PE")))

genes_UP   <- robust %>% filter(direction=="UP_in_PE")   %>% select(ligand,receptor) %>% unlist() %>% unique() %>% na.omit()
genes_DOWN <- robust %>% filter(direction=="DOWN_in_PE") %>% select(ligand,receptor) %>% unlist() %>% unique() %>% na.omit()
all_genes  <- unique(c(genes_UP, genes_DOWN))
cat(sprintf("Unique genes: %d\n", length(all_genes)))

# OpenTargets query
query_opentargets <- function(gene_symbol) {
  query <- paste0('{
    search(queryString: "', gene_symbol, '", entityNames: ["target"]) {
      hits { id object {
        ... on Target {
          id approvedSymbol
          knownDrugs { rows {
            drug { id name maximumClinicalTrialPhase }
            phase status mechanismOfAction
            disease { name }
          }}
        }
      }}
    }
  }')
  tryCatch({
    resp <- POST("https://api.platform.opentargets.org/api/v4/graphql",
                 body=list(query=query), encode="json", timeout(20))
    if (status_code(resp) != 200) return(NULL)
    data <- fromJSON(content(resp,"text",encoding="UTF-8"), simplifyVector=FALSE)
    hits <- data$data$search$hits
    if (length(hits)==0) return(NULL)
    for (hit in hits) {
      obj <- hit$object
      if (!is.null(obj$approvedSymbol) && toupper(obj$approvedSymbol)==toupper(gene_symbol)) {
        drugs <- obj$knownDrugs$rows
        if (length(drugs)==0) return(data.frame())
        rows <- lapply(drugs, function(d) data.frame(
          gene=gene_symbol, drug_id=d$drug$id%||%NA, drug_name=d$drug$name%||%NA,
          max_phase=d$drug$maximumClinicalTrialPhase%||%NA,
          phase=d$phase%||%NA, status=d$status%||%NA,
          mechanism=d$mechanismOfAction%||%NA, disease=d$disease$name%||%NA,
          stringsAsFactors=FALSE))
        return(bind_rows(rows))
      }
    }
    NULL
  }, error=function(e) NULL)
}

cat("\nQuerying OpenTargets API for", length(all_genes), "genes...\n")
drug_results <- list()
for (i in seq_along(all_genes)) {
  g <- all_genes[i]
  cat(sprintf("  [%d/%d] %s ... ", i, length(all_genes), g))
  res <- query_opentargets(g)
  if (!is.null(res) && nrow(res)>0) {
    cat(sprintf("%d drugs\n", nrow(res)))
    drug_results[[g]] <- res
  } else cat("0\n")
  Sys.sleep(0.25)
}

if (length(drug_results) > 0) {
  ot_drugs <- bind_rows(drug_results) %>%
    mutate(direction=ifelse(gene %in% genes_UP, "UP_in_PE","DOWN_in_PE"))
  write.csv(ot_drugs, file.path(OUT_DIR,"drug_targets_OT.csv"), row.names=FALSE)
  cat(sprintf("OpenTargets: %d drug-gene pairs saved\n", nrow(ot_drugs)))
  cat("Genes with drugs:", paste(names(drug_results), collapse=", "), "\n")
  # Top drugs by phase
  top_drugs <- ot_drugs %>% filter(!is.na(max_phase)) %>%
    arrange(desc(max_phase)) %>% head(20)
  cat("\nTop drugs (by phase):\n")
  print(top_drugs[,c("gene","drug_name","max_phase","mechanism","disease")], row.names=FALSE)
} else {
  cat("OpenTargets returned no results (network issue?). Using curated data only.\n")
}

# Curated database
curated <- data.frame(
  gene=c("FN1","PLAUR","CD44","ITGB1","EGFR","NAMPT","MIF",
          "S100A8","S100A9","PECAM1","TIMP1","DCN","FPR1","INSR","CD74"),
  direction=c("UP","UP","UP","UP","UP","UP","DOWN",
               "DOWN","DOWN","DOWN","DOWN","UP","DOWN","UP","DOWN"),
  drug=c("Natalizumab/RGD peptides","Upamostat (WX-671)","Hyaluronate/CD44 antibody",
          "Volociximab","Erlotinib/Gefitinib","FK866/Daporinad",
          "ISO-1","Paquinimod","Paquinimod","CD31-Fc peptide",
          "Recombinant TIMP-1","Decorin protein","Annexin A1 peptides",
          "Metformin","Anti-CD74 antibody (Milatuzumab)"),
  max_phase=c(2,2,2,2,4,2,1,2,2,1,1,2,1,4,2),
  PE_rationale=c(
    "FN1 UP in EVT→immune: drives pro-inflammatory ECM remodeling",
    "PLAUR/uPAR UP: disrupts trophoblast invasion signaling",
    "CD44 UP in dM/dNK: promotes immune cell activation",
    "ITGB1 UP: promotes fibrosis and impaired EVT invasion",
    "EGFR UP in STB: disrupts placental development",
    "NAMPT UP in Neutrophil/dM→Endo: drives endothelial dysfunction",
    "MIF DOWN: loss of immunomodulation at MFI",
    "S100A8 DOWN: impaired neutrophil-immune crosstalk",
    "S100A9 DOWN: impaired alarmin signaling",
    "PECAM1 DOWN: endothelial junction disruption",
    "TIMP1 DOWN: uncontrolled MMP-driven ECM degradation",
    "DCN UP in STB: may suppress EVT invasion via EGFR",
    "FPR1 DOWN (EVT→dS): loss of lipoxin anti-inflammatory resolution",
    "INSR UP target: NAMPT-INSR metabolic-vascular axis in PE",
    "MIF-CD74 DOWN: impaired macrophage regulatory signaling"
  ), stringsAsFactors=FALSE)

write.csv(curated, file.path(OUT_DIR,"drug_targets_curated.csv"), row.names=FALSE)

# Gene pair counts
gene_counts <- robust %>%
  pivot_longer(c(ligand,receptor), names_to="role", values_to="gene") %>%
  filter(!is.na(gene)) %>%
  group_by(gene, direction) %>%
  summarise(n_pairs=n(), mean_rs=mean(robust_score), .groups="drop")

priority <- curated %>%
  left_join(gene_counts %>% filter(direction=="UP_in_PE")   %>% select(gene,n_UP=n_pairs),   by="gene") %>%
  left_join(gene_counts %>% filter(direction=="DOWN_in_PE") %>% select(gene,n_DOWN=n_pairs), by="gene") %>%
  mutate(n_UP=replace_na(n_UP,0), n_DOWN=replace_na(n_DOWN,0),
         priority=(n_UP+n_DOWN)*(max_phase+1)) %>%
  arrange(desc(priority))

write.csv(priority, file.path(OUT_DIR,"drug_targets_priority.csv"), row.names=FALSE)
cat("\n=== PRIORITY DRUG TARGETS ===\n")
print(priority[,c("gene","direction","drug","max_phase","n_UP","n_DOWN","priority")], row.names=FALSE)

# Figure
plot_df <- priority %>%
  mutate(
    phase_cat = case_when(max_phase>=3~"Phase 3-4",max_phase==2~"Phase 2",
                          max_phase==1~"Phase 1",TRUE~"Preclinical"),
    dir_label = ifelse(direction=="UP","UP in PE","DOWN in PE")
  )
p <- ggplot(plot_df, aes(x=reorder(gene,priority), y=n_UP+n_DOWN, fill=phase_cat, color=dir_label)) +
  geom_col(linewidth=1.3) + coord_flip() +
  scale_fill_manual(values=c("Phase 3-4"="#1A9641","Phase 2"="#78C679",
                               "Phase 1"="#FEE391","Preclinical"="#D9D9D9"), name="Drug Phase") +
  scale_color_manual(values=c("UP in PE"="#D6604D","DOWN in PE"="#2166AC"), name="PE Direction") +
  theme_bw(12) + theme(legend.position="right") +
  labs(title="Druggable targets in robust PE L-R pairs (cross-validated, N=2 cohorts)",
       x="Gene", y="N robust L-R pairs")

png(file.path(FIG_DIR,"drug_target_landscape.png"), 1200, 800)
print(p); dev.off()
cat("drug_target_landscape.png saved\n")

cat("\n===== DRUG TARGET DISCOVERY COMPLETE =====\n")
cat("Files:\n  drug_targets_curated.csv\n  drug_targets_priority.csv\n  drug_target_landscape.png\n")
