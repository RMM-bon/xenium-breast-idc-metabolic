# 01_cluster_sketch.R -- QC, normalization, HVG, sketch, PCA, clustering, projection.
# Re-implements the V1 Methods (Seurat 5.5.1) for any dataset in config.R.
# Usage:  Rscript 01_cluster_sketch.R rep1
# Output (in <repo>/out/<dataset>/):
#   seurat_projected.rds, qc_summary.csv, cluster_sizes.csv, cluster_markers.csv,
#   cluster_marker_means.csv, umap_sketch_clusters.png
# NOTE: cluster numbers are NOT cell types. Cell types are assigned in 02_annotate.R from the
# marker tables, never by cluster number carried over from another dataset.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 && exists("DATASET")) args <- DATASET   # interactive use: DATASET <- "rep1"
fa <- grep("--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(fa) > 0) dirname(normalizePath(sub("--file=", "", fa[1]))) else getwd()
source(file.path(script_dir, "config.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
ds <- get_dataset(args[1])
cat("Dataset:", ds$name, "-", ds$label, "\n")
set.seed(cfg$seed)

# ---- load and QC -------------------------------------------------------------
x <- load_xenium_inputs(ds)
xenium <- CreateSeuratObject(counts = x$counts, project = ds$name, assay = "RNA",
                             min.cells = 0, min.features = 0)
xenium <- AddMetaData(xenium, x$cells[colnames(xenium), setdiff(names(x$cells), "cell_id"), drop = FALSE])
rm(x); invisible(gc())

q <- cfg$qc
xenium$control_fraction <- (xenium$control_probe_counts + xenium$control_codeword_counts) /
  pmax(xenium$total_counts, 1)
xenium$nucleus_cell_ratio <- xenium$nucleus_area / xenium$cell_area
xenium$qc_pass <- with(xenium[[]],
  nCount_RNA >= q$min_transcripts & nFeature_RNA >= q$min_genes &
  cell_area >= q$cell_area[1] & cell_area <= q$cell_area[2] &
  nucleus_area >= q$nucleus_area[1] & nucleus_area <= q$nucleus_area[2] &
  nucleus_cell_ratio >= q$nuc_cell_ratio[1] & nucleus_cell_ratio <= q$nuc_cell_ratio[2] &
  control_fraction <= q$max_control_fraction)
n_all <- ncol(xenium)
xenium_qc <- subset(xenium, cells = colnames(xenium)[xenium$qc_pass])
rm(xenium); invisible(gc())
cat("Cells:", n_all, "-> after QC:", ncol(xenium_qc), "\n")
write.csv(data.frame(dataset = ds$name, cells_detected = n_all, cells_after_qc = ncol(xenium_qc),
                     genes = nrow(xenium_qc)),
          file.path(ds$out, "qc_summary.csv"), row.names = FALSE)

# ---- normalize, variable features, sketch ------------------------------------
xenium_qc <- NormalizeData(xenium_qc, normalization.method = "LogNormalize",
                           scale.factor = 10000, verbose = FALSE)
n_var <- min(cfg$n_variable, nrow(xenium_qc))
xenium_qc <- FindVariableFeatures(xenium_qc, selection.method = "vst",
                                  nfeatures = n_var, verbose = FALSE)
cat("Variable features:", length(VariableFeatures(xenium_qc)), "of", nrow(xenium_qc), "genes\n")
cat("Metabolic genes among variable features:\n")
print(sapply(cfg$metabolic_genes, function(g) g %in% VariableFeatures(xenium_qc)))

DefaultAssay(xenium_qc) <- "RNA"
set.seed(cfg$seed)
n_sketch <- min(cfg$sketch_cells, ncol(xenium_qc))
xenium_qc <- SketchData(object = xenium_qc, ncells = n_sketch, method = "LeverageScore",
                        sketched.assay = "sketch")
DefaultAssay(xenium_qc) <- "sketch"
xenium_qc <- ScaleData(xenium_qc, features = VariableFeatures(xenium_qc), verbose = FALSE)
set.seed(cfg$seed)
xenium_qc <- RunPCA(xenium_qc, features = VariableFeatures(xenium_qc),
                    npcs = cfg$n_pcs_compute, verbose = FALSE)
dims <- 1:cfg$n_pcs_use
xenium_qc <- FindNeighbors(xenium_qc, reduction = "pca", dims = dims, verbose = FALSE)
set.seed(cfg$seed)
xenium_qc <- FindClusters(xenium_qc, resolution = cfg$resolution,
                          cluster.name = "sketch_clusters", verbose = FALSE)
set.seed(cfg$seed)
xenium_qc <- RunUMAP(xenium_qc, reduction = "pca", dims = dims,
                     reduction.name = "umap.sketch", reduction.key = "UMAPsketch_",
                     return.model = TRUE, verbose = FALSE)
cat("Clusters on sketch:", length(unique(xenium_qc$sketch_clusters)), "\n")

# ---- markers to annotate clusters (sketch cells only) -------------------------
Idents(xenium_qc) <- "sketch_clusters"
mk <- FindAllMarkers(xenium_qc, assay = "sketch", only.pos = TRUE, min.pct = 0.25,
                     logfc.threshold = 0.25, max.cells.per.ident = 1000,
                     random.seed = cfg$seed, verbose = FALSE)
write.csv(mk, file.path(ds$out, "cluster_markers.csv"), row.names = FALSE)
avg <- AverageExpression(xenium_qc, assays = "sketch", layer = "data",
                         group.by = "sketch_clusters")$sketch
write.csv(as.data.frame(avg), file.path(ds$out, "cluster_marker_means.csv"))
write.csv(as.data.frame(table(cluster = xenium_qc$sketch_clusters)),
          file.path(ds$out, "cluster_sizes.csv"), row.names = FALSE)

# ---- project to all cells ----------------------------------------------------
xenium_qc <- ProjectData(object = xenium_qc, assay = "RNA", full.reduction = "pca.full",
                         sketched.assay = "sketch", sketched.reduction = "pca",
                         umap.model = "umap.sketch", dims = dims,
                         refdata = list(cluster_full = "sketch_clusters"))
DefaultAssay(xenium_qc) <- "RNA"
cat("Projected cluster sizes (all cells):\n"); print(table(xenium_qc$cluster_full))

p <- DimPlot(xenium_qc, reduction = "umap.sketch", group.by = "sketch_clusters", label = TRUE) + NoLegend()
ggsave(file.path(ds$out, "umap_sketch_clusters.png"), p, width = 7, height = 6, dpi = 200)
saveRDS(xenium_qc, file.path(ds$out, "seurat_projected.rds"), compress = FALSE)
writeLines(c(paste("dataset:", ds$name), paste("R:", R.version.string),
             paste("Seurat:", as.character(packageVersion("Seurat"))),
             paste("seed:", cfg$seed), paste("date:", Sys.time())),
           file.path(ds$out, "run_info_01.txt"))
cat("Done. Output folder:", ds$out, "\n")
