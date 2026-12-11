# Xenium-Based Spatial Profiling Reveals Niche-Associated Metabolic Heterogeneity among Breast Cancer Epithelial States

GitHub review draft for the manuscript `Spatial_Transcriptomics_V1.pdf`. The dataset contains 576,963 detected cells and 552,011 cells after quality control. The manuscript describes 15 cell populations, eight spatial niches and five main figures.

## Data availability

Source dataset from 10x Genomics, *Xenium FFPE Human Breast with Custom Add-on Panel*, Xenium Onboard Analysis 1.3.0. Select the IDC add-on output `Xenium_V1_FFPE_Human_Breast_IDC_With_Addon_outs`. The Human Breast v1 panel and custom add-on comprise 380 gene targets in this sample. The original data are licensed under CC BY 4.0. The retained statistics and the cell subset used for Figure 3D are derived from these data.

- [10x Genomics dataset and download page](https://www.10xgenomics.com/datasets/xenium-ffpe-human-breast-with-custom-add-on-panel-1-standard)
- [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Running the scripts

Run from the repository root. The manuscript analysis used R 4.5.1, Seurat 5.5.1, SeuratObject 5.4.0, RANN 2.6.3 and data.table 1.18.6.1. The archived R session is saved in `reference/R_session_information.txt`.

The upstream entry point requires `cell_feature_matrix.h5` and `cells.csv.gz` under `data/raw/` or in the directory set by `XENIUM_DATA_DIR`. An existing projected Seurat object can be supplied with `XENIUM_PROJECTED_RDS`. The script checks the reported counts and final epithelial niche percentages before writing to `results/`. A clean run from the full 10x input remains pending.

```sh
Rscript --vanilla scripts/01_build_atlas_and_niches.R
```

The checkpoint verification uses the supplied publication object and base R. It replays the 1,000-iteration spatial block bootstrap for 77 comparisons using the 18,864 archived cells. The replay computes counts once per block and fixes the block order to match the archived Windows session, preserving the seed-123 draws across system locales. It checks the published counts and niche percentages and calculates the fine-cell-type neighbourhood differences from the archived group proportions.

```sh
Rscript --vanilla scripts/02_verify_figure_statistics.R
```

The checkpoint replay passed on R 4.6.0. It matched all 77 archived effect sizes and intervals and all 15 effects shown in the robust-major summary.

## Source coverage

| Manuscript | Material available in this draft | Material needed for full figure regeneration |
| --- | --- | --- |
| Figure 1 | QC, sketch, annotation map and projection workflow plus the saved atlas counts. | Final UMAP, marker dot plot, spatial map and layout commands. |
| Figure 2 | Five-compartment 20-neighbour k-means workflow and saved epithelial niche percentages. | Final plot and layout commands. |
| Figure 3 | Core/interface table, original 500-µm block-bootstrap code, archived sample and figure statistics. | Exact original code that selected the balanced sample, and final dot plot, gene maps and layout. |
| Figure 4 | Saved positive and negative six-neighbour group proportions and reproducible contrasts. | Original query-cell selection, neighbour retrieval and plotting scripts. |
| Figure 5 | The manuscript identifies it as the conceptual summary. | Final diagram production source. |

`R/recovered/` records source ranges in each file header. QC, sketch annotation and block-bootstrap excerpts come from the saved R console histories. The projection and niche excerpts come from the assembled `xenium_reproducible_analysis.R`. The entry points in `scripts/` were written for this draft.

The earliest recorded import used `min.cells = 1`. The submitted Methods and the assembled workflow report `min.cells = 0`. The upstream entry point follows the submitted setting, with exact cell-count and niche-output checks. The original final raw import should be reconciled before a public release.
