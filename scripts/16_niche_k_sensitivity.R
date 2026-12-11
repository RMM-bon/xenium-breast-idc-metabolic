# 16_niche_k_sensitivity.R -- does the core-vs-interface block test depend on the number of niches k?
# Re-defines the niches with k-means at k = 6, 8 (control: must reproduce the existing labels) and 10, using exactly the
# procedure of 03_niches.R (20-NN compartment fractions, same training subset, seed and naming rule), then repeats the
# block-level paired Wilcoxon of 04_block_stats.R (500 um blocks, >= 10 cells per class, BH over all state x gene tests).
# Usage: setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("16_niche_k_sensitivity.R")
# (same with "rep1").  Optional BEFORE source(): K_LIST <- c(6, 8, 10)
# Outputs in out/<dataset>/: niche_k_sensitivity_tests.csv (all tests), niche_k_sensitivity_summary.csv, niche_k_sensitivity_SCD.csv
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(data.table); library(RANN)})

ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)
KS   <- if (exists("K_LIST")) K_LIST else c(6, 8, 10)
B    <- cfg$block_um; MINC <- 10

meta <- fread(file.path(out_dir, "cell_meta_niche.csv"), colClasses = list(character = "cell"))
E <- readRDS(file.path(out_dir, "epi_expr_cache.rds"))                 # epithelial cells x panel genes, log-normalised
epi_cells <- meta$cell[meta$compartment == "epithelial"]
if (is.null(rownames(E))) rownames(E) <- epi_cells
stopifnot(all(rownames(E) %in% meta$cell))
genes <- colnames(E)
cat("cells:", nrow(meta), "| epithelial:", nrow(E), "| genes:", paste(genes, collapse = " "), "\n")

# ---- 20-NN compartment fractions, as in 03_niches.R ----
kn <- cfg$niche_k_neighbors
nn <- nn2(as.matrix(meta[, .(x, y)]), k = kn + 1)$nn.idx[, -1]
comps <- sort(unique(meta$compartment))
if (setequal(comps, c("epithelial","immune","fibroblast","endothelial","adipocyte")))
  comps <- c("epithelial","immune","fibroblast","endothelial","adipocyte")
cf <- sapply(comps, function(cp) rowMeans(matrix(meta$compartment[nn] == cp, nrow = nrow(nn))))
colnames(cf) <- comps
rm(nn)

assign_nearest <- function(X, C) {
  d <- sapply(seq_len(nrow(C)), function(i) rowSums((X - matrix(C[i,], nrow(X), ncol(C), byrow = TRUE))^2))
  max.col(-d, ties.method = "first")
}
name_niche <- function(r) {                                                # same rule as 03_niches.R
  g <- function(n) if (n %in% names(r)) r[[n]] else 0
  e <- g("epithelial"); i <- g("immune"); s <- g("stromal") + g("fibroblast") + g("adipocyte"); v <- g("endothelial")
  if (e >= cfg$niche_core_min) "Epithelial core"
  else if (e >= 0.35) { if (i >= s + v) "Epithelial-immune interface" else "Epithelial interface" }
  else { z <- c("Immune-rich" = i, "Stromal-rich" = s, "Vascular-rich" = v); names(z)[which.max(z)] }
}
niche_class_for_k <- function(k) {
  set.seed(cfg$seed)
  tr <- sample(nrow(cf), min(cfg$niche_train, nrow(cf)))
  km <- kmeans(cf[tr, ], centers = k, nstart = 20, iter.max = 100)
  id <- assign_nearest(cf, km$centers)
  comp_tab <- aggregate(cf, list(niche_id = id), mean)
  base <- apply(comp_tab, 1, function(r) name_niche(as.list(as.numeric(r)) |> setNames(names(r))))
  cls <- ifelse(base == "Epithelial core", "core", ifelse(grepl("^Epithelial", base), "interface", "non-epithelial"))
  list(cls = cls[match(id, comp_tab$niche_id)], n_core_niches = sum(cls == "core"), n_interface_niches = sum(cls == "interface"),
       core_eps = comp_tab$epithelial[cls == "core"], int_eps = comp_tab$epithelial[cls == "interface"])
}

# ---- block-level paired Wilcoxon (identical to 04_block_stats.R) ----
base_dt <- cbind(meta[match(rownames(E), meta$cell), .(cell, x, y, state = cell_type)], as.data.table(E))
base_dt[, block := paste(floor(x / B), floor(y / B))]
cls_all <- NULL
test_k <- function(cls_vec) {
  d <- copy(base_dt); d[, cls := cls_vec[match(cell, meta$cell)]]; d <- d[cls %in% c("core", "interface")]
  agg <- d[, c(list(n = .N), lapply(.SD, mean)), by = .(state, block, cls), .SDcols = genes]
  out <- list()
  for (s in sort(unique(agg$state))) {
    a <- agg[state == s]; ac <- a[cls == "core" & n >= MINC]; ai <- a[cls == "interface" & n >= MINC]
    if (nrow(ac) == 0 || nrow(ai) == 0) next
    pr <- merge(ac[, c("block", genes), with = FALSE], ai[, c("block", genes), with = FALSE], by = "block", suffixes = c(".c", ".i"))
    for (g in genes) {
      mc <- pr[[paste0(g, ".c")]]; mi <- pr[[paste0(g, ".i")]]
      p <- if (nrow(pr) >= 5) suppressWarnings(wilcox.test(mi, mc, paired = TRUE, exact = FALSE)$p.value) else NA_real_
      out[[length(out) + 1]] <- data.table(state = s, gene = g, n_blocks = nrow(pr),
        delta_block_median = if (nrow(pr) > 0) median(mi - mc) else NA_real_, p = p)
    }
  }
  R <- rbindlist(out); R[, q := p.adjust(p, "BH")]; R
}

ref <- fread(file.path(out_dir, "block_stats_b500_min10.csv"))[, .(state, gene, ref_delta = delta_block_median, ref_q = q_signed, ref_n = n_blocks_paired)]
all_tests <- list(); summ <- list()
for (k in KS) {
  cat("\n=== k =", k, "===\n"); t0 <- Sys.time()
  nk <- niche_class_for_k(k)
  if (k == cfg$niche_k) {
    same <- mean(nk$cls == meta$niche_class)
    cat(sprintf("control: agreement with the existing niche_class labels = %.4f (should be 1)\n", same))
  }
  isepi <- meta$compartment == "epithelial"
  R <- test_k(nk$cls); R[, k := k]
  R <- merge(R, ref, by = c("state", "gene"), all.x = TRUE)
  tab <- table(nk$cls[isepi])
  sig_ref <- R[!is.na(ref_q) & ref_q < 0.05 & abs(ref_delta) >= 0.05]
  summ[[length(summ) + 1]] <- data.table(k = k,
    core_niches = nk$n_core_niches, interface_niches = nk$n_interface_niches,
    epithelial_fraction_core = paste(round(nk$core_eps, 2), collapse = "/"), epithelial_fraction_interface = paste(round(nk$int_eps, 2), collapse = "/"),
    epi_cells_core = as.integer(tab["core"]), epi_cells_interface = as.integer(tab["interface"]),
    tests = sum(!is.na(R$p)), significant_q05 = sum(R$q < 0.05, na.rm = TRUE),
    ref_sig_and_ge005 = nrow(sig_ref),
    same_sign = sum(sign(sig_ref$delta_block_median) == sign(sig_ref$ref_delta), na.rm = TRUE),
    same_sign_and_q05 = sum(sign(sig_ref$delta_block_median) == sign(sig_ref$ref_delta) & sig_ref$q < 0.05, na.rm = TRUE),
    scd_states_negative_q05 = sum(R$gene == "SCD" & R$delta_block_median < 0 & R$q < 0.05, na.rm = TRUE),
    scd_states_tested = sum(R$gene == "SCD" & !is.na(R$p)))
  all_tests[[length(all_tests) + 1]] <- R
  cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
  print(summ[[length(summ)]])
}
T <- rbindlist(all_tests); S <- rbindlist(summ)
fwrite(T, file.path(out_dir, "niche_k_sensitivity_tests.csv"))
fwrite(S, file.path(out_dir, "niche_k_sensitivity_summary.csv"))
scd <- dcast(T[gene == "SCD"], state ~ k, value.var = c("delta_block_median", "q", "n_blocks"))
fwrite(scd, file.path(out_dir, "niche_k_sensitivity_SCD.csv"))
cat("\n--- summary ---\n"); print(S)
cat("\n--- SCD (block-median difference, interface minus core, and BH q) ---\n"); print(scd)
cat("\nDone. Files in", out_dir, "\n")
