# Script: 00_setup_environment.R
# Purpose: Install and verify all required R packages
# Date: 2026-06-26
# Run ONCE before starting the analysis pipeline

# Increase timeout for large package downloads
options(timeout = 600)

# ============================================================
# CRAN packages
# ============================================================
cran_packages <- c(
  "Seurat",         # v5 recommended
  "SeuratObject",
  "dplyr",
  "ggplot2",
  "patchwork",
  "ggrepel",
  "scales",
  "RColorBrewer",
  "viridis",
  "pheatmap",
  "cowplot",
  "Matrix",
  "devtools",
  "remotes"
)

install_if_missing <- function(pkgs) {
  to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
  if (length(to_install) > 0) {
    cat("Installing:", paste(to_install, collapse = ", "), "\n")
    install.packages(to_install, repos = "https://cran.r-project.org")
  } else {
    cat("All CRAN packages already installed.\n")
  }
}

install_if_missing(cran_packages)

# ============================================================
# Bioconductor packages
# ============================================================
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

bioc_packages <- c(
  "SingleR",
  "celldex",
  "MAST",
  "DESeq2",
  "edgeR",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot",
  "pathview",
  "ReactomePA",
  "fgsea",
  "limma",
  "scran",
  "scater",
  "monocle"   # Note: Monocle3 is installed separately via GitHub
)

BiocManager::install(bioc_packages, ask = FALSE, update = FALSE)

# ============================================================
# GitHub packages
# ============================================================
github_packages <- list(
  harmony         = "immunogenomics/harmony",
  SeuratWrappers  = "satijalab/seurat-wrappers",
  monocle3        = "cole-trapnell-lab/monocle3",
  CellChat        = "jinworks/CellChat"   # CellChat v2
)

for (pkg_name in names(github_packages)) {
  if (!pkg_name %in% installed.packages()[, "Package"]) {
    cat(sprintf("Installing %s from GitHub...\n", pkg_name))
    tryCatch(
      remotes::install_github(github_packages[[pkg_name]], quiet = FALSE),
      error = function(e) cat(sprintf("Failed: %s\n", conditionMessage(e)))
    )
  } else {
    cat(sprintf("%s already installed.\n", pkg_name))
  }
}

# ============================================================
# Verify installation
# ============================================================
cat("\n=== Verifying installations ===\n")
all_packages <- c(cran_packages, bioc_packages, names(github_packages))
failed <- c()

for (pkg in unique(all_packages)) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("  [OK] %s %s\n", pkg,
                as.character(packageVersion(pkg))))
  } else {
    cat(sprintf("  [FAIL] %s - NOT INSTALLED\n", pkg))
    failed <- c(failed, pkg)
  }
}

if (length(failed) > 0) {
  cat("\nFailed packages:", paste(failed, collapse = ", "), "\n")
} else {
  cat("\nAll packages installed successfully!\n")
}

# ============================================================
# Session info for reproducibility
# ============================================================
cat("\n=== Session Info ===\n")
sessionInfo()
