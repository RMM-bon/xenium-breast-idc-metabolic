# Analysis code: niche-associated metabolic heterogeneity of breast cancer epithelial states (Xenium)

Code for the revised manuscript submitted to *Functional & Integrative Genomics*. It reproduces the cell-type annotation, spatial niches, block-level statistics, sensitivity analyses and figure/table inputs from the public 10x Genomics Xenium datasets listed below. No raw data are stored in this repository.

## Data

| Folder name used by the scripts | Dataset | Source |
| --- | --- | --- |
| `data/raw/idc_130/` | Main dataset: Xenium FFPE Human Breast with Custom Add-on Panel, IDC add-on output `Xenium_V1_FFPE_Human_Breast_IDC_With_Addon_outs`, Xenium Onboard Analysis 1.3.0, 380 gene targets | https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-with-custom-add-on-panel-1-standard |
| `data/raw/rep1/` | Additional dataset: In Situ Sample 1, Replicate 1 (Xenium Onboard Analysis 1.0.1, 313-gene panel) | https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast |

Each folder must contain `cell_feature_matrix.h5` and `cells.csv.gz`. The data are provided by 10x Genomics under CC BY 4.0. To keep the data elsewhere, set the environment variable `XENIUM_DATA_DIR`.

## Software

The scripts in `scripts/` were run with R 4.6.1, Seurat 5.5.1, SeuratObject 5.4.0, RANN 2.6.3, ggplot2 4.0.3, RColorBrewer 1.1.3 and data.table 1.18.6.1 (the versions are also recorded in `out/<dataset>/run_info_01.txt` by script 01). Figures not produced by these scripts come from the earlier analysis archived in `v1_original/` (R 4.5.1; session information in `v1_original/reference/R_session_information.txt`). R scripts use the random seed 123 (`config.R`). The resolVI sensitivity analysis uses Python with scvi-tools 1.4.2 and its own random seed (0; 100 epochs). All parameters (QC thresholds, 300 variable features, 50,000-cell sketch, 15 PCs, resolution 0.5, 8 niches, 500-µm blocks) are set in `scripts/config.R`.

## Running

Run from the repository root; results are written to `out/<dataset>/` (git-ignored).

```sh
Rscript scripts/01_cluster_sketch.R idc_130   # QC, normalisation, sketch clustering, projection to all cells
Rscript scripts/02_annotate.R idc_130         # cluster -> cell type (scripts/annotation_idc_130.csv)
Rscript scripts/03_niches.R idc_130           # 20-neighbour compartment fractions, k-means niches, core / interface labels
Rscript scripts/04_block_stats.R idc_130      # block-level paired tests (500-µm blocks, >=10 cells per class)
```

Run the same steps with `rep1` for the additional dataset. Cluster numbers are specific to one run: the Rep1 cluster-to-cell-type table is inside `02_annotate.R`; the IDC table is `scripts/annotation_idc_130.csv`.

## Scripts

| Script | Purpose |
| --- | --- |
| `00_inspect_inputs.R` | Cell counts, panel size and QC pass rate of a dataset before running the pipeline |
| `01_cluster_sketch.R` | QC, normalisation, variable features, leverage-score sketch, PCA, clustering, projection |
| `02_annotate.R` | Cluster-to-cell-type annotation and compartment labels |
| `03_niches.R` | Spatial niches and epithelial core / interface-related labels |
| `04_block_stats.R` | Primary inference: paired Wilcoxon signed-rank test across 500-µm blocks, Benjamini-Hochberg correction, block bootstrap interval (Fig. 3D, Supplementary Table S3) |
| `06_niche_k_and_purity.R`, `16_niche_k_sensitivity.R` | Number of niches and block purity; block tests at k = 6, 8, 10 (Supplementary Table S2) |
| `07_cluster_sensitivity.R` | Sensitivity to clustering parameters (Supplementary Table S1) |
| `08_dotplot_full.R` | Dot plots from all cells (Fig. 1C, Fig. 3A) and the balanced-sample version (Supplementary Fig. S3) |
| `13_fig3BC_full.R`, `14_fig3D_block.R` | Fig. 3B/3C from all epithelial cells; Fig. 3D from the block-level test |
| `09_neighbor_heatmap.R`, `10_repeat_sampling.R`, `knn_common.R` | Neighbour-composition analysis; 1,000 repeated draws of 250 gene-positive and 250 gene-negative query cells (Fig. 4C, Supplementary Figs. S1-S2, Supplementary Table S4) |
| `11_export_for_resolvi.R`, `12_resolvi_run.py`, `15_resolvi_corrected_counts.py`, `18_resolvi_block_compare.py` | resolVI sensitivity analysis of the main dataset (Supplementary Table S6); see below |
| `17_export_figures_panelsize.R` | Exports figure panels from the saved result tables |
| `config.R`, `fig_style.R` | Shared parameters and plotting style |

## resolVI sensitivity analysis (Supplementary Table S6)

Whole section of the main dataset (552,011 cells), run from the repository root after steps 01-04 of `idc_130`:

```sh
# R, in an R session with working directory scripts/: export the whole section (the default is a 4,000-um window, so set the window first)
#   DATASET <- "idc_130"; WIN_X0 <- 0; WIN_Y0 <- 0; WIN_W <- 20000; TAG <- "resolvi_full"; source("11_export_for_resolvi.R")
python scripts/12_resolvi_run.py idc_130 100 resolvi_full           # train resolVI (semi-supervised with the cell-type labels, 100 epochs)
python scripts/15_resolvi_corrected_counts.py idc_130 resolvi_full  # count-preserving corrected counts: observed count x G/(G+R)
python scripts/18_resolvi_block_compare.py idc_130 resolvi_full     # block-level tests on observed vs corrected counts (Supplementary Table S6)
```

`18_resolvi_block_compare.py` applies the same rules as `04_block_stats.R` (500-µm blocks, at least 10 cells per class, paired Wilcoxon signed-rank test, Benjamini-Hochberg correction; on observed counts it reproduces the results of `04_block_stats.R` to within 1e-14). The model is run once; the corrected values are used only for this sensitivity analysis.

## `v1_original/`

Code and archived objects of the original (first-version) analysis, kept unchanged for the record: scripts recovered from the original R console history, a replay of the first-version bootstrap, the archived session objects and the R session information (R 4.5.1). The revised analysis above reproduces the 552,011 post-QC cells of this archive and the cell numbers of the three populations recorded in it (Luminal epithelial 1, 164,181; Fibroblast/CAF, 59,619; Luminal epithelial 2, 57,648). The first-version bootstrap is not used for the revised statistics.
