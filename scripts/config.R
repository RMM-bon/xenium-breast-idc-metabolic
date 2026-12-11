# config.R -- one place for datasets and parameters (sourced by every script).
# Run scripts from R with:  Rscript 01_cluster_sketch.R rep1
# Parameters mirror the V1 Methods (Seurat 5.5.1); change them here for sensitivity analyses.

# Repository root = parent of this scripts/ folder (override with XENIUM_REPO).
# `script_dir` is defined by the calling script before it sources this file.
repo_root <- Sys.getenv("XENIUM_REPO", unset = normalizePath(file.path(script_dir, ".."), mustWork = FALSE))
out_root  <- file.path(repo_root, "out")                    # all results (git-ignored)
data_root <- Sys.getenv("XENIUM_DATA_DIR", unset = file.path(repo_root, "data", "raw"))  # git-ignored

# Put the unzipped 10x output folders (cell_feature_matrix.h5, cells.csv.gz, ...) in
#   data/raw/idc_130/   Xenium FFPE Human Breast with Custom Add-on Panel, IDC (Onboard Analysis 1.3.0, 380 genes) = main dataset
#   data/raw/rep1/      Xenium In Situ Sample 1, Replicate 1 (Onboard Analysis 1.0.1, 313 genes)              = replication dataset
datasets <- list(
  rep1    = list(label = "10x Xenium FFPE Human Breast Cancer Rep1 (Onboard Analysis 1.0.1, 313 genes)",
                 dir = file.path(data_root, "rep1")),
  idc_130 = list(label = "10x Xenium FFPE Human Breast IDC With Add-on (1.3.0, 380 genes)",
                 dir = file.path(data_root, "idc_130"))
)

cfg <- list(
  seed = 123,
  # QC (V1 Methods)
  qc = list(min_transcripts = 25, min_genes = 20,
            cell_area = c(15, 600), nucleus_area = c(5, 150),
            nuc_cell_ratio = c(0.03, 0.90), max_control_fraction = 0.05),
  # Clustering (V1 Methods)
  n_variable = 300,       # number of highly variable genes; capped at the panel size
  sketch_cells = 50000,   # leverage-score sketch
  n_pcs_compute = 30,
  n_pcs_use = 15,
  resolution = 0.5,
  # Niches / blocks (used by later scripts)
  niche_k_neighbors = 20, niche_k = 8, niche_train = 100000,
  niche_core_min = 0.90,   # epithelial fraction for 'Epithelial core' (V1: only the ~0.97 niche; 0.70 put the ~0.78 niche in core)
  block_um = 500,
  metabolic_genes = c("LDHA", "LDHB", "FASN", "SCD", "CD36", "SQLE", "LPL", "PLIN1",
                      "PPARG", "ALDH1A3", "CAV1")
)

get_dataset <- function(name) {
  if (is.na(name) || !name %in% names(datasets))
    stop("Dataset must be one of: ", paste(names(datasets), collapse = ", "))
  ds <- datasets[[name]]
  ds$name <- name
  ds$out <- file.path(out_root, name)
  dir.create(ds$out, recursive = TRUE, showWarnings = FALSE)
  ds
}

# Load the Xenium cell-feature matrix (gene expression only) and the cell table.
load_xenium_inputs <- function(ds) {
  suppressPackageStartupMessages({ library(Seurat); library(data.table) })
  h5 <- file.path(ds$dir, "cell_feature_matrix.h5")
  csv <- file.path(ds$dir, "cells.csv.gz")
  stopifnot(file.exists(h5), file.exists(csv))
  counts <- Read10X_h5(h5)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  cells <- as.data.frame(fread(csv))
  cells$cell_id <- as.character(cells$cell_id)
  rownames(cells) <- cells$cell_id
  common <- intersect(colnames(counts), cells$cell_id)
  list(counts = counts[, common, drop = FALSE], cells = cells[common, , drop = FALSE],
       n_matrix = ncol(counts), n_table = nrow(cells))
}
