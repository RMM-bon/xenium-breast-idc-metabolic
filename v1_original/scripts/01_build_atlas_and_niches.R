# Run from the repository root with the XOA 1.3.0 FFPE breast IDC add-on outputs.
suppressPackageStartupMessages(library(Seurat))

archive <- readRDS("reference/publication_session_objects.rds")
raw_dir <- Sys.getenv("XENIUM_DATA_DIR", unset = "data/raw")
projected <- Sys.getenv("XENIUM_PROJECTED_RDS")
if (nzchar(projected)) {
  xenium_qc <- readRDS(projected)
} else {
  matrix_path <- file.path(raw_dir, "cell_feature_matrix.h5")
  metadata_path <- file.path(raw_dir, "cells.csv.gz")
  if (!all(file.exists(c(matrix_path, metadata_path)))) {
    stop("Set XENIUM_DATA_DIR to the XOA 1.3.0 IDC add-on output directory.")
  }

  counts <- Seurat::Read10X_h5(matrix_path)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  stopifnot(identical(dim(counts), c(380L, 576963L)))

  metadata <- data.table::fread(metadata_path, data.table = FALSE)
  stopifnot(!anyDuplicated(metadata$cell_id), !anyDuplicated(colnames(counts)))
  common <- colnames(counts)[colnames(counts) %in% metadata$cell_id]
  stopifnot(length(common) == 576963L)
  rownames(metadata) <- metadata$cell_id

  # The manuscript and the saved workflow specify zero for both filters.
  xenium <- CreateSeuratObject(counts = counts[, common, drop = FALSE],
                               project = "Xenium_Breast_IDC", assay = "RNA",
                               min.cells = 0L, min.features = 0L)
  xenium <- AddMetaData(xenium, metadata[common, setdiff(names(metadata), "cell_id"), drop = FALSE])
  rm(counts, metadata)
  sys.source("R/recovered/qc_filter.R", envir = environment())
  stopifnot(ncol(xenium_qc) == 552011L)
  rm(xenium)
  invisible(gc())

  sys.source("R/recovered/sketch_and_annotation.R", envir = environment())
  sys.source("R/recovered/full_projection.R", envir = environment())
}

meta <- xenium_qc[[]]
stopifnot(ncol(xenium_qc) == 552011L, "celltype_full" %in% names(meta),
          !anyNA(meta$celltype_full))
composition <- table(meta$celltype_full)
reference <- archive$celltype_summary
stopifnot(setequal(names(composition), reference$Cell_type),
          all(composition[as.character(reference$Cell_type)] == reference$Cell_count))

# The archived niche mapping uses the saved k-means center order.
coords <- as.matrix(meta[, c("x_centroid", "y_centroid")])
stopifnot(all(is.finite(coords)))
sys.source("R/recovered/niche_assignment.R", envir = environment())

niche_reference <- archive$epithelial_niche_percent
selected <- spatial_df$celltype_full %in% rownames(niche_reference)
tab <- table(factor(spatial_df$celltype_full[selected], levels = rownames(niche_reference)),
             factor(spatial_df$spatial_niche[selected], levels = colnames(niche_reference)))
proportions <- as.matrix(prop.table(tab, margin = 1L) * 100)
stopifnot(isTRUE(all.equal(
  as.numeric(proportions), as.numeric(niche_reference), tolerance = 1e-10
)))

dir.create("results", showWarnings = FALSE)
saveRDS(xenium_qc, "results/xenium_full_projected.rds", compress = FALSE)
utils::write.csv(reference, "results/celltype_summary.csv", row.names = FALSE)
utils::write.csv(niche_centers, "results/niche_composition.csv", row.names = FALSE)
utils::write.csv(as.data.frame(proportions), "results/epithelial_niche_percent.csv")
message("Matched the archived Figure 1 counts and Figure 2C niche percentages.")
