# xenium_console_history.Rhistory, lines 214-225
xenium_qc <- NormalizeData(
xenium_qc,
normalization.method = "LogNormalize",
scale.factor = 10000,
verbose = TRUE
)
xenium_qc <- FindVariableFeatures(
xenium_qc,
selection.method = "vst",
nfeatures = 300,
verbose = TRUE
)

# xenium_console_history.Rhistory, lines 228-229
DefaultAssay(xenium_qc) <- "RNA"
set.seed(123)

# xenium_console_history.Rhistory, lines 233-238
xenium_qc <- SketchData(
object = xenium_qc,
ncells = 50000,
method = "LeverageScore",
sketched.assay = "sketch"
)

# xenium_console_history.Rhistory, lines 241-253
DefaultAssay(xenium_qc) <- "sketch"
xenium_qc <- ScaleData(
xenium_qc,
features = VariableFeatures(xenium_qc),
verbose = TRUE
)
set.seed(123)
xenium_qc <- RunPCA(
xenium_qc,
features = VariableFeatures(xenium_qc),
npcs = 30,
verbose = TRUE
)

# xenium_console_history.Rhistory, lines 258-280
xenium_qc <- FindNeighbors(
xenium_qc,
reduction = "pca",
dims = 1:15,
verbose = TRUE
)
set.seed(123)
xenium_qc <- FindClusters(
xenium_qc,
resolution = 0.5,
cluster.name = "sketch_clusters",
verbose = TRUE
)
set.seed(123)
xenium_qc <- RunUMAP(
xenium_qc,
reduction = "pca",
dims = 1:15,
reduction.name = "umap.sketch",
reduction.key = "UMAPsketch_",
return.model = TRUE,
verbose = TRUE
)

# xenium_console_history.Rhistory, lines 358-379
cluster_to_type <- c(
"0"  = "Luminal epithelial 1",
"1"  = "Cytotoxic T/NK",
"2"  = "Myeloid",
"3"  = "Endothelial",
"4"  = "Fibroblast/CAF",
"5"  = "Luminal epithelial 2",
"6"  = "Basal epithelial",
"7"  = "Secretory epithelial",
"8"  = "B cell",
"9"  = "Proliferating epithelial",
"10" = "Mast cell",
"11" = "Adipocyte",
"12" = "Luminal epithelial 3",
"13" = "GABRP+ epithelial",
"14" = "Plasma cell"
)
xenium_qc$celltype_sketch <- unname(
cluster_to_type[
as.character(xenium_qc$sketch_clusters)
]
)
