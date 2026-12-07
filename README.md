# Models of CD8+ T cell exhaustion and their relevance to human cancer

Code repository for the transcriptomic benchmarking analysis.

---

## Overview

This repository contains the R code used to compare exhausted CD8+ T cell transcriptomes across 12 published datasets (mouse models, in vitro systems, and human tumors). All mouse genes are harmonized to human (HGNC) space via `babelgene`. Pairwise similarity is quantified by Spearman rank correlation; systematic differences between model types are identified by rank-shift analysis and gene set enrichment analysis (GSEA).

---

## Scripts

| Script | Description |
|---|---|
| `01_pseudobulk_pauken.R` | Pseudobulks the Pauken et al. MC38 Seurat object. **Run once** before `02_analysis.R`. Requires `Seurat`. |
| `02_analysis.R` | Master analysis script. Loads all 12 datasets, harmonizes gene symbols, runs all analyses, and generates all figures and export tables. |

### Run order

```r
# Step 1 (once, requires Seurat):
source("01_pseudobulk_pauken.R")

# Step 2 (main analysis):
source("02_analysis.R")
```

Set the working directory to the repository root before sourcing.

### Reproducibility note

GSEA p-values are estimated by random permutation (`fgsea`) and will vary slightly between runs. NES values and significance calls for strong pathways are stable; marginal p-values may differ. The script sets `set.seed(42)` immediately before all GSEA calls to ensure reproducibility. Note that this seed was chosen for reproducibility purposes — the exact seed used in the original analysis is unknown, so p-values may differ slightly from the published figures, but NES values and pathway directions will match.

---

## Datasets (12)

| Display name | Reference | Species | Model |
|---|---|---|---|
| LCMV | Hudson et al., Immunity 2019 | Mouse | LCMV clone 13, CD101+Tim3+ Tex, day 45 |
| Mouse in vitro (+TGFβ) | Yousif et al., JCI Insight 2025 | Mouse | P14 dysfunctional (chronic TCR stim + TGFβ), day 19 |
| B16 melanoma | Miller et al., Nat Immunol 2019 | Mouse | B16 melanoma, Slamf6− tetramer+ Tex |
| TRAMPC1 prostate | Prokhnevska et al., Immunity 2023 | Mouse | TRAMPC1 prostate, Tim3+ Tex |
| Autochthonous liver | Philip et al., Nature 2017 | Mouse | Autochthonous liver tumor, day 60 |
| MC38 colon | Pauken et al., JEM 2021 | Mouse | MC38 colon (pseudobulk from scRNA-seq) |
| Mouse in vitro | Wu et al., Sci Immunol 2023 | Mouse | In vitro chronic stimulation, day 7 |
| Human in vitro | Saadey et al., Nat Immunol 2023 | Human | In vitro chronic TCR stimulation |
| Human HNSCC | McCord et al., Science Immunology 2026 | Human | HNSCC TILs, exhausted cluster (clusters 13 and 14 in the original paper) |
| Human brain metastases | Sudmeier et al., Cell Rep Med 2022 | Human | Brain metastases TILs, exhausted cluster (metacluster A in the original paper) |
| Human kidney cancer | Jansen et al., Nature 2019 | Human | RCC TILs, effector/terminal Tex |
| Human bladder cancer | Jansen et al., Nature 2019 | Human | Bladder TILs, effector/terminal Tex |

---

## Data directory structure

Raw and processed input data are organized under `data/` by first author. The Seurat object for Pauken (MC38) is required only for `01_pseudobulk_pauken.R`. Other inputs include normalized count matrices from GEO, pre-computed pseudobulk expression summaries, and DESeq2-normalized count files.

```
data/
├── Hudson_Immunity/
│   └── Hudson_d45.txt
├── Yousif_JCIinsight/
│   └── GSE304671_RNAseq_P14_DESEQ2_NormalizedCount.txt
├── Miller_NI/
│   ├── GSE123235_normalizedCount_cleaned_merged.txt
│   └── miller_metadata.txt
├── Prokhnevska_Immunity/
│   └── GSE216731_Prokhnevska_MouseRNA_Counts.csv
├── Philip_Nature/
│   ├── GSM2365791_RNA_L60_1_normalizedCounts.txt
│   └── GSM2365792_RNA_L60_2_normalizedCounts.txt
├── Pauken_JEM/
│   ├── GSE158520_MouseIntegratedTumor.rds   ← required for 01_pseudobulk_pauken.R only
│   └── pseudobulk_mc38.txt                  ← output of 01_pseudobulk_pauken.R
├── Wu_SI/
│   ├── GSE211014_JWu_RNA_normcounts.txt
│   └── wu_metadata.txt
├── Saadey_NI/
│   ├── GSE217072_RNAseq_DESEQ2_NormalizedExpression.txt
│   └── saadey_metadata.txt
├── McCord_SI/
│   └── pseudobulk.txt
├── Sudmeier_CRM/
│   └── pseudobulk_brainmets_full.txt
├── Jansen_Nature/
│   ├── GSE140430_counts.csv
│   └── GSE140430_bladder_counts.csv
└── other_signatures/
    └── Park_supplement.xlsx                 ← Park et al. supplementary table, sheet UP_TRM_or_TR_TEX_vs_TCIRCM
```

---

## Outputs

### Figures (`figures/`)

| File | Figure | Description |
|---|---|---|
| `correlation_heatmap.pdf` | Fig 2d | Pairwise Spearman ρ heatmap, all 12 datasets |
| `fig2e_park_nes.pdf` | Fig 2e | NES of the Park TR-Tex-only and shared signatures in each dataset's expression ranking; the 12 datasets of Fig 2d, in the same row order |
| `fig2e_park_nes_no_labels.pdf` | Fig 2e | Same, without row labels or legend, for placing beside the Fig 2d heatmap |
| `correlation_with_human.pdf` | Fig 2c | Each non-human dataset's ρ vs. 4 human datasets |
| `fig3a_hnscc_vs_brainmets.pdf` | Fig 3a | Rank-rank plot: Human HNSCC vs. brain metastases |
| `fig3b_b16_vs_hnscc.pdf` | Fig 3b | Rank-rank plot: B16 melanoma vs. HNSCC |
| `fig3c_lcmv_vs_hnscc.pdf` | Fig 3c | Rank-rank plot: LCMV vs. HNSCC |
| `fig3d_mouse_invitro_vs_human_invitro.pdf` | Fig 3d | Rank-rank plot: Mouse in vitro vs. Human in vitro |
| `fig3e_signature_heatmap.pdf` | Fig 3e | Exhaustion gene signature heatmap, all 12 datasets (two-panel) |
| `fig4a_pathway_count_bar.pdf` | Fig 4a | Significant pathway counts, 8 individual models vs. human |
| `fig4b_nes_bubble_plot.pdf` | Fig 4b | NES bubble plot (Hallmark + GO:BP, 3 group comparisons) |
| `fig4c_nes_bars.pdf` | Fig 4c | Per-model NES bars for 4 key pathways, 7 models |

### Export tables (`export/`)

| File | Description |
|---|---|
| `pairwise_correlations.txt` | All pairwise Spearman ρ values |
| `supplementary_rank_table.txt` | **Supplementary Table**: gene rank in each of the 12 datasets, delta and consistency for all 6 key group comparisons |
| `mouse_vs_human_rank_shifts.txt` | Mouse in vivo vs. human tumor rank shifts |
| `mouse_tumor_vs_human_rank_shifts.txt` | Mouse tumor vs. human rank shifts |
| `invitro_vs_human_rank_shifts.txt` | In vitro (Wu + Saadey) vs. human rank shifts |
| `lcmv_vs_human_rank_shifts.txt` | LCMV vs. human rank shifts |
| `transplant_vs_chronic_rank_shifts.txt` | Transplantable vs. chronic rank shifts |
| `yousif_vs_human_rank_shifts.txt` | Mouse in vitro (+TGFβ) vs. human rank shifts |
| `pathway_counts_grouped.txt` | Significant pathway counts, individual models vs. human |
| `nes_by_model.txt` | NES values per model for 4 key pathways |
| `signature_percentile_ranks.txt` | Percentile ranks for curated signature genes |
| `park_signature_gsea.txt` | Park signature GSEA per dataset: NES, p, padj, set size, leading edge |

### GSEA results (`export/gsea/`)

All GSEA output files are written to `export/gsea/`. Files follow the naming pattern `gsea_<comparison>_hallmark.txt` and `gsea_<comparison>_gobp.txt` for MSigDB Hallmark and GO Biological Process gene sets, respectively.

| Comparison | Files |
|---|---|
| Mouse in vivo vs. human | `gsea_mouse_vs_human_*` |
| Mouse tumor vs. human | `gsea_mouse_tumor_vs_human_*` |
| In vitro vs. human | `gsea_invitro_vs_human_*` |
| LCMV vs. human | `gsea_lcmv_vs_human_*` |
| Transplantable vs. chronic | `gsea_transplant_vs_chronic_*` |
| Mouse in vitro (+TGFβ) vs. human | `gsea_yousif_vs_human_*` |
| Individual models vs. human | `gsea_<model>_vs_human_*` (8 models × 2 gene set collections = 16 files) |

---

## Key conventions

**Rank direction:** Rank 1 = highest expression. Lower rank = higher expression.

**Delta (rank shift):** `delta = median_rank_groupA − median_rank_groupB`. Positive delta = gene ranks higher (more expressed) in group B.

**Consistency:** Fraction of all pairwise cross-group comparisons agreeing on direction of rank shift. Range 0–1.

**GSEA:** Uses `delta` as the ranking statistic. Positive NES = pathway enriched in group B (human). Negative NES = enriched in group A (model).

**Heatmap values:** Each gene's rank within a dataset (rank 1 = highest expression) is divided by 10,000 (a fixed denominator chosen for cross-dataset comparability) and multiplied by 100. These are scaled ranks, not conventional percentile ranks; a value of 5 means the gene falls in the top 5% of the 10,000 most-expressed genes in that dataset. Values above 100 (gene ranked outside the top 10,000) are clamped to the dark-blue end of the color scale.

**Primary mouse in vivo group:** LCMV, B16 melanoma, TRAMPC1 prostate, autochthonous liver, and MC38 colon. The Mouse in vitro (+TGFβ) dataset (Yousif) is excluded from this group — it is an in vitro chronic-stimulation system and is analyzed as a separate comparison throughout.

**In vitro group (GSEA, Fig 4b):** Mouse in vitro (Wu) + Human in vitro (Saadey) only. Yousif is not pooled into this group either; it appears as a separate bar in Fig 4a.

**Chronic group (transplantable vs. chronic comparison):** LCMV + autochthonous liver only (in vivo chronic models). Yousif is excluded.

**Park signature GSEA (Fig 2e):** Park et al. (Nature Immunology 2025) genes up in small-intestine TR-Tex vs. Arm circulating memory, split into TR-Tex only and shared with TRM (TRM-only genes not used), mapped to human with `babelgene` (`min_support = 3`, `top = TRUE`). Genes are restricted to those measured in all 12 datasets and in the top 10,000 of at least 3 of the 4 human tumors. Each dataset is ranked by expression percentile within those genes (stat = percentile − 50), so positive NES means the signature genes sit toward the top of that dataset's expression ranking. padj is across the 2 signatures within a dataset.

**Exhausted cluster pre-selection:** For Sudmeier (brain metastases) and McCord (HNSCC), the exhausted T cell population was pre-selected from the original paper's clustering rather than re-derived here — metacluster A for Sudmeier, and clusters 13 and 14 for McCord.

---

## Color scheme

- Mouse in vivo: `#FAB066`
- Mouse in vitro: `#F4D4A5`
- Mouse in vitro (+TGFβ): `#C8A8E0`
- Human in vitro: `#A8C8F0`
- Human: `#589DF2`

---

## R packages required

```r
install.packages(c("babelgene", "ggplot2", "ggrepel", "reshape2", "cowplot", "readxl", "ggtext", "patchwork"))

# Bioconductor
if (!requireNamespace("BiocManager")) install.packages("BiocManager")
BiocManager::install("fgsea")

# CRAN
install.packages("msigdbr")

# Seurat (for 01_pseudobulk_pauken.R only)
install.packages("Seurat")
```
