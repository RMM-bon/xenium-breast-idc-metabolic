# knn_common.R -- shared helpers for 09/10 (neighbour-composition analysis)
# Re-implements the V1 Methods "Fine-scale k-nearest-neighbor analysis":
#   * neighbours searched among ALL cells (all 15 types) from x-y centroids, RANN::nn2, k = 7, self removed -> 6 neighbours
#   * gene-positive = log-normalised expression > 0
#   * composition = pooled share of the 6 neighbour slots of each query group; difference = positive - negative (percentage points)
suppressPackageStartupMessages({library(data.table); library(RANN)})

KNN_K <- 7L                       # 7 entries incl. self -> 6 neighbours (V1)

knn_setup <- function(ds_name) {
  out_dir <- file.path(out_root, ds_name)
  genes <- cfg$metabolic_genes
  meta <- fread(file.path(out_dir, "cell_meta_niche.csv"), colClasses = list(character = "cell"))
  stopifnot(all(c("cell","x","y","cell_type","compartment","niche_class") %in% names(meta)))
  types <- sort(unique(meta$cell_type))
  code  <- match(meta$cell_type, types)

  # ---- 6 nearest neighbours of every cell (cached) ----
  f_nn <- file.path(out_dir, "knn6_cache.rds")
  if (file.exists(f_nn)) { nb <- readRDS(f_nn) } else {
    cat("nn2 on", nrow(meta), "cells (k =", KNN_K, ") ...\n")
    nn <- nn2(as.matrix(meta[, .(x, y)]), k = KNN_K)$nn.idx
    self <- nn == seq_len(nrow(nn))
    has  <- rowSums(self) > 0
    cat("rows whose self-match is not in column 1 (duplicate coordinates):", sum(self[, 1] == FALSE & has),
        "| rows with no self-match at all:", sum(!has), "\n")
    drop_col <- ifelse(has, max.col(self, ties.method = "first"), KNN_K)
    keep <- matrix(TRUE, nrow(nn), KNN_K); keep[cbind(seq_len(nrow(nn)), drop_col)] <- FALSE
    nb <- matrix(t(nn)[t(keep)], ncol = KNN_K - 1L, byrow = TRUE)
    saveRDS(nb, f_nn)
  }
  tc <- matrix(code[nb], ncol = ncol(nb))              # neighbour type codes

  epi <- which(meta$compartment == "epithelial")
  C <- sapply(seq_along(types), function(k) rowSums(tc[epi, , drop = FALSE] == k))   # epi cells x types (counts of 6)
  colnames(C) <- types

  # ---- log-normalised expression of the panel genes in epithelial cells (cached) ----
  f_e <- file.path(out_dir, "epi_expr_cache.rds")
  if (file.exists(f_e)) { E <- readRDS(f_e) } else {
    suppressPackageStartupMessages(library(Seurat))
    obj <- readRDS(file.path(out_dir, "seurat_annotated.rds"))
    gg <- genes[genes %in% rownames(obj)]
    m <- tryCatch(LayerData(obj, assay = "RNA", layer = "data")[gg, meta$cell[epi], drop = FALSE], error = function(e) NULL)
    if (is.null(m) || sum(m) == 0) {
      cnt <- LayerData(obj, assay = "RNA", layer = "counts")[gg, meta$cell[epi], drop = FALSE]
      m <- log1p(sweep(as.matrix(cnt), 2, obj$nCount_RNA[meta$cell[epi]], "/") * 1e4)
    }
    E <- t(as.matrix(m)); rm(obj); gc()
    saveRDS(E, f_e)
  }
  stopifnot(nrow(E) == length(epi))
  list(meta = meta[epi], C = C, E = E, types = types, genes = colnames(E), k_nb = ncol(nb), out_dir = out_dir)
}

# percentage-point difference (positive - negative) of neighbour-type shares
nb_diff <- function(S, pos, neg) {
  100 * (colSums(S$C[pos, , drop = FALSE]) / (S$k_nb * length(pos)) -
         colSums(S$C[neg, , drop = FALSE]) / (S$k_nb * length(neg)))
}

# query pool for one state x environment x gene
query_pool <- function(S, state, env, gene) {
  pool <- which(S$meta$cell_type == state & S$meta$niche_class == env)
  pos <- pool[S$E[pool, gene] > 0]; neg <- pool[S$E[pool, gene] == 0]
  list(pos = pos, neg = neg)
}
draw <- function(v, n) if (length(v) > n) sample(v, n) else v    # random draw without replacement; all if fewer
