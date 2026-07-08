#!/usr/bin/env bash
# Script: 01_download_GEO.sh
# Purpose: Download scRNA-seq datasets from GEO for maternal-fetal interface analysis
# Date: 2026-06-26 (Updated after GEO verification)
# Usage: bash 01_download_GEO.sh
#
# ============================================================
# VERIFIED DATASETS (confirmed 2026-06-26 via GEOquery):
# ============================================================
# GSE173193:  8 samples (2 PE + 2 Control + 2 GDM + 2 elderly)
#             Original paper: PMC9095508, Molecules & Cells 2022
#             10X Genomics, Cell Ranger v3.1.0, ~480 MB RAW.tar
#
# GSE298119:  3 samples (2 EOPE + 1 Control)
#             Paper: Frontiers in Immunology 2025
#             scRNA-seq SRA format, ~385 MB RAW.tar
#
# GSE282038:  1 sample (1 EOPE)
#             Same study as GSE298119, ~122 MB RAW.tar
# ============================================================
# DISCARDED (wrong content, not PE scRNA-seq):
#   GSE174368 = C. elegans microRNA
#   GSE155121 = Human embryo development
#   GSE189297 = Mouse dendritic cells
#   GSE213216 = Endometriosis
# ============================================================

set -euo pipefail

DATA_DIR="../data/raw"
mkdir -p "$DATA_DIR"

DATASETS=(
    "GSE173193"   # Primary: 2 PE + 2 Control, 10X Genomics
    "GSE298119"   # Validation: 2 EOPE + 1 Control
    "GSE282038"   # Validation: 1 EOPE (part of same study as GSE298119)
)

echo "=== GEO Download Script for MFI scRNA-seq Project ==="
echo "Date: $(date)"
echo ""

# Option 1: Download processed count matrices via R (recommended for speed)
cat << 'EOF' > download_via_R.R
library(GEOquery)

datasets <- c("GSE173193", "GSE174368", "GSE155121", "GSE189297")

for (gse_id in datasets) {
  cat("\n=== Downloading", gse_id, "===\n")
  tryCatch({
    gse <- getGEO(gse_id, GSEMatrix = TRUE, destdir = paste0("../data/raw/", gse_id))
    cat("Metadata downloaded for", gse_id, "\n")

    # Download supplementary files (count matrices)
    getGEOSuppFiles(gse_id, makeDirectory = TRUE,
                    baseDir = "../data/raw/")
    cat("Supplementary files downloaded for", gse_id, "\n")
  }, error = function(e) {
    cat("ERROR for", gse_id, ":", conditionMessage(e), "\n")
  })
}
EOF

echo "Running R download script..."
Rscript download_via_R.R

# Option 2: Direct FTP download for specific files (backup)
# Uncomment and adjust as needed after checking GEO for exact file names

# FTP_BASE="https://ftp.ncbi.nlm.nih.gov/geo/series"

# GSE173193 - adjust GSE number prefix (e.g., GSE173nnn)
# wget -r -np -nd -P "../data/raw/GSE173193" \
#   "${FTP_BASE}/GSE173nnn/GSE173193/suppl/"

echo ""
echo "=== Download complete. Files saved to: $DATA_DIR ==="
echo "Next step: Run 02_QC_normalization.R for each dataset"
