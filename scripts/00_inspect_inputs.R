# 00_inspect_inputs.R -- quick check of one dataset before the real run.
# Usage:  Rscript 00_inspect_inputs.R rep1      (also: idc_130)
# Prints cell counts, column names, panel size, the 11 metabolic genes, and how many cells
# pass the V1 QC thresholds.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 && exists("DATASET")) args <- DATASET   # interactive use: DATASET <- "rep1"
fa <- grep("--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(fa) > 0) dirname(normalizePath(sub("--file=", "", fa[1]))) else getwd()
source(file.path(script_dir, "config.R"))
ds <- get_dataset(args[1])
cat("Dataset:", ds$name, "-", ds$label, "\nFolder:", ds$dir, "\n\n")

x <- load_xenium_inputs(ds)
cat("cells in matrix:", x$n_matrix, "| cells in cells.csv.gz:", x$n_table, "| shared:", ncol(x$counts), "\n")
cat("genes (Gene Expression):", nrow(x$counts), "\n")
cat("cells.csv.gz columns:", paste(names(x$cells), collapse = ", "), "\n")
need <- c("x_centroid", "y_centroid", "transcript_counts", "control_probe_counts",
          "control_codeword_counts", "total_counts", "cell_area", "nucleus_area")
missing_cols <- setdiff(need, names(x$cells))
if (length(missing_cols)) cat("MISSING COLUMNS needed for QC:", paste(missing_cols, collapse = ", "), "\n")

genes <- rownames(x$counts)
cat("\nMetabolic genes present:\n")
print(sapply(cfg$metabolic_genes, function(g) g %in% genes))

if (!length(missing_cols)) {
  q <- cfg$qc
  m <- x$cells
  n_feat <- Matrix::colSums(x$counts > 0)
  n_cnt <- Matrix::colSums(x$counts)
  ctrl <- (m$control_probe_counts + m$control_codeword_counts) / pmax(m$total_counts, 1)
  ratio <- m$nucleus_area / m$cell_area
  steps <- list(
    "nCount_RNA >= 25"       = n_cnt >= q$min_transcripts,
    "nFeature_RNA >= 20"     = n_feat >= q$min_genes,
    "cell_area 15-600"       = m$cell_area >= q$cell_area[1] & m$cell_area <= q$cell_area[2],
    "nucleus_area 5-150"     = m$nucleus_area >= q$nucleus_area[1] & m$nucleus_area <= q$nucleus_area[2],
    "nucleus/cell 0.03-0.90" = ratio >= q$nuc_cell_ratio[1] & ratio <= q$nuc_cell_ratio[2],
    "control fraction <= 0.05" = ctrl <= q$max_control_fraction)
  cat("\nCells passing each QC rule alone:\n")
  print(sapply(steps, sum))
  cat("\nPass ALL rules:", sum(Reduce(`&`, steps)), "of", nrow(m), "\n")
  cat("Median transcripts per cell:", median(n_cnt), "| median genes per cell:", median(n_feat), "\n")
}
cat("\nR:", R.version.string, "| Seurat", as.character(packageVersion("Seurat")), "\n")
