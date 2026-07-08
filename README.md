# Cross-dataset validation of cell-cell communication networks at the maternal-fetal interface reveals dysregulated fibronectin-mediated signaling and druggable targets in preeclampsia

**Xiong Zhu, Yan Zhu, Yiteng Tang, Xin Qi, Jian Huo**

---

## Overview

This repository contains the analysis code for a cross-cohort single-cell RNA sequencing (scRNA-seq) study of the human maternal-fetal interface (MFI) in preeclampsia (PE). We integrate two independent public datasets (102,101 high-quality cells total) and apply a directional concordance filter to identify 8,175 robust ligand-receptor (L-R) communication changes reproducible across both cohorts.

**Key findings:**
- The FN1–PLAUR/CD44/ITGB1 axis is the most consistently activated communication network in PE
- A novel IFN-stimulated trophoblast subpopulation (CTB_IFN) is enriched in PE
- MIF–CD74 and S100A8/S100A9 immunoregulatory signaling is suppressed in PE
- Drug target prioritization identifies EGFR inhibitors and metformin as top repurposing candidates

---

## Datasets

All data are publicly available from NCBI Gene Expression Omnibus (GEO):

| Cohort | Accession | Samples | Cells (post-QC) |
|--------|-----------|---------|-----------------|
| Cohort 1 | [GSE173193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173193) | 8 (2 PE, 2 Control, 2 GDM, 2 Elderly GDM) | 51,041 |
| Cohort 2 | [GSE298119](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298119) + [GSE282038](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282038) | 4 (3 PE, 1 Control) | 51,060 |

---

## Repository Structure

```
.
├── scripts/
│   ├── 00_setup_environment.R       # Package installation and version check
│   ├── 01_download_GEO.sh           # Download raw data from GEO
│   ├── 02_QC_normalization.R        # Quality control and normalization
│   ├── 03_clustering_annotation.R   # PCA, UMAP, Louvain clustering
│   ├── 03b_manual_annotation_GSE173193.R  # Manual cell-type annotation (Cohort 1)
│   ├── 04_integration_harmony.R     # Harmony batch correction
│   ├── 04_manual_annotation.R       # Finalize cell-type labels
│   ├── 05_DEG_pathway.R             # Pseudo-bulk DESeq2 analysis
│   ├── 06_LR_scoring.R              # Ligand-receptor interaction scoring
│   ├── 06b_robust_LR_crossvalidation.R  # Cross-cohort concordance filter
│   ├── 06c_drug_target_discovery.R  # Drug target prioritization
│   └── figures/
│       ├── fig00_extract_metadata.R # Export UMAP + metadata for plotting
│       ├── fig_main.R               # Main figures 1–3
│       ├── fig4_only.R              # Figure 4 (drug targets + network)
│       └── fig_supplemental.R       # Supplementary figures S1–S3
├── figures/
│   ├── Figure1_overview.png
│   ├── Figure2_annotation.png
│   ├── Figure3_LR_crossvalidation.png
│   ├── Figure4_drug_targets.png
│   ├── FigureS1_QC.png
│   ├── FigureS2_DEG.png
│   └── FigureS3_robust_LR_landscape.png
└── results/
    └── tables/
        ├── drug_targets_priority.csv    # Drug target priority scores
        ├── drug_targets_curated.csv     # Curated drug-target annotations
        └── robust_LR_pairs.csv          # 8,175 concordant L-R pairs
```

---

## Dependencies

### R packages

| Package | Version | Purpose |
|---------|---------|---------|
| Seurat | 5.5.0 | scRNA-seq processing, clustering |
| Harmony | 1.2.0 | Batch correction |
| DESeq2 | 1.46.0 | Pseudo-bulk differential expression |
| ggplot2 | 3.5.1 | Visualization |
| patchwork | 1.3.0 | Figure assembly |
| dplyr | — | Data manipulation |
| tidyr | — | Data reshaping |
| scales | — | Plot scales |
| ggrepel | — | Non-overlapping labels |

Install all dependencies by running:
```r
source("scripts/00_setup_environment.R")
```

### System requirements
- R ≥ 4.6.0
- ~32 GB RAM recommended (for 102,101 cells)
- ~50 GB disk space for raw + processed data

---

## How to Reproduce

Run scripts in numbered order:

```bash
# 1. Download raw data from GEO
bash scripts/01_download_GEO.sh

# 2–6. Run R scripts in sequence
Rscript scripts/02_QC_normalization.R
Rscript scripts/03_clustering_annotation.R
Rscript scripts/03b_manual_annotation_GSE173193.R
Rscript scripts/04_integration_harmony.R
Rscript scripts/04_manual_annotation.R
Rscript scripts/05_DEG_pathway.R
Rscript scripts/06_LR_scoring.R
Rscript scripts/06b_robust_LR_crossvalidation.R
Rscript scripts/06c_drug_target_discovery.R

# 7. Generate publication figures
Rscript scripts/figures/fig00_extract_metadata.R
Rscript scripts/figures/fig_main.R
Rscript scripts/figures/fig4_only.R
Rscript scripts/figures/fig_supplemental.R
```

**Expected runtimes** (on a 32-core server):
- QC + normalization: ~20 min per cohort
- Harmony integration: ~10 min
- DESeq2 (all cell types): ~30 min
- L-R scoring: ~15 min
- Figure generation: ~5 min

---

## L-R Interaction Scoring Method

Ligand-receptor scores are computed using a geometric mean approach:

```
Score(L→R, s→r) = √[ μ(L, s) × μ(R, r) ]
```

where μ(L, s) is the trimmed mean (10% trim) expression of ligand L in sender cell type s, and μ(R, r) is the trimmed mean of receptor R in receiver cell type r.

The **NicheNet** human L-R network (4,986 curated pairs) was used as the reference database. Robust pairs were defined as those with:
1. |ΔScore| > 0.001 in both cohorts
2. Same direction of change (both UP or both DOWN in PE)

---

## Results Tables

| File | Description | Rows |
|------|-------------|------|
| `results/tables/robust_LR_pairs.csv` | All 8,175 concordant L-R pairs with scores | 8,175 |
| `results/tables/drug_targets_priority.csv` | Drug target genes ranked by priority score | 36 |
| `results/tables/drug_targets_curated.csv` | Drug-gene annotations with clinical phase | 36 |

---

## Citation

> Zhu X, Zhu Y, Tang Y, Qi X, Huo J. Cross-dataset validation of cell-cell communication networks at the maternal-fetal interface reveals dysregulated fibronectin-mediated signaling and druggable targets in preeclampsia. *Cells* (under review), 2026.

---

## Data Availability

Raw scRNA-seq data are publicly available from NCBI GEO:
- GSE173193: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173193
- GSE298119: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298119
- GSE282038: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282038

---

## License

This code is released under the MIT License. See [LICENSE](LICENSE) for details.

---

## Contact

Xiong Zhu — zhux@uestc.edu.cn  
Department of Prenatal Diagnosis, Chengdu Women's and Children's Central Hospital,  
School of Medicine, University of Electronic Science and Technology of China
