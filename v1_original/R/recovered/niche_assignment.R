# xenium_reproducible_analysis.R, lines 220-255
spatial_df <- xenium_qc[[]][,
  c("x_centroid", "y_centroid", "celltype_full"),
  drop = FALSE
]

broad_map <- c(
  "Adipocyte" = "Adipocyte",
  "B cell" = "Immune",
  "Basal epithelial" = "Epithelial",
  "Cytotoxic T/NK" = "Immune",
  "Endothelial" = "Endothelial",
  "Fibroblast/CAF" = "Fibroblast/CAF",
  "GABRP+ epithelial" = "Epithelial",
  "Luminal epithelial 1" = "Epithelial",
  "Luminal epithelial 2" = "Epithelial",
  "Luminal epithelial 3" = "Epithelial",
  "Mast cell" = "Immune",
  "Myeloid" = "Immune",
  "Plasma cell" = "Immune",
  "Proliferating epithelial" = "Epithelial",
  "Secretory epithelial" = "Epithelial"
)

spatial_df$broad_celltype <- unname(
  broad_map[as.character(spatial_df$celltype_full)]
)
xenium_qc$broad_celltype <- spatial_df$broad_celltype

broad_levels <- c(
  "Epithelial", "Immune", "Fibroblast/CAF", "Endothelial", "Adipocyte"
)

spatial_df$broad_celltype <- factor(
  spatial_df$broad_celltype,
  levels = broad_levels
)

# xenium_reproducible_analysis.R, lines 382-436
knn_niche <- RANN::nn2(data = coords, query = coords, k = 21)
niche_neighbor_idx <- knn_niche$nn.idx[, -1, drop = FALSE]

broad_code <- as.integer(factor(spatial_df$broad_celltype, levels = broad_levels))
neighbor_code_matrix <- matrix(
  broad_code[niche_neighbor_idx],
  nrow = nrow(niche_neighbor_idx),
  ncol = 20
)

niche_composition <- sapply(
  seq_along(broad_levels),
  function(code) rowMeans(neighbor_code_matrix == code)
)
colnames(niche_composition) <- broad_levels
rownames(niche_composition) <- rownames(spatial_df)

set.seed(123)
training_cells <- sample(
  seq_len(nrow(niche_composition)),
  min(100000, nrow(niche_composition))
)

niche_fit <- kmeans(
  niche_composition[training_cells, , drop = FALSE],
  centers = 8,
  nstart = 20,
  iter.max = 100
)

niche_id <- RANN::nn2(
  data = niche_fit$centers,
  query = niche_composition,
  k = 1
)$nn.idx[, 1]

niche_names <- c(
  "1" = "Mixed epithelial-stromal",
  "2" = "Epithelial interface",
  "3" = "Immune core",
  "4" = "Epithelial-immune interface",
  "5" = "Epithelial core",
  "6" = "Vascular niche",
  "7" = "CAF-rich niche",
  "8" = "Immune-stromal niche"
)

spatial_df$spatial_niche <- unname(niche_names[as.character(niche_id)])
xenium_qc$spatial_niche <- spatial_df$spatial_niche

niche_centers <- aggregate(
  niche_composition,
  by = list(Spatial_niche = spatial_df$spatial_niche),
  FUN = mean
)
