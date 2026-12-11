# 09_neighbor_heatmap.R -- full neighbour-composition heatmap: every epithelial state x {core, interface} x 11 genes
# Usage: setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("09_neighbor_heatmap.R")
# Optional BEFORE source(): N_QUERY <- 250 ; MIN_QUERY <- 30
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R")); source(file.path(script_dir,"fig_style.R")); source(file.path(script_dir,"knn_common.R"))
suppressPackageStartupMessages({library(ggplot2)})
ds_name <- args[1]
NQ  <- if (exists("N_QUERY"))   N_QUERY   else 250
MINQ <- if (exists("MIN_QUERY")) MIN_QUERY else 30
S <- knn_setup(ds_name); out_dir <- S$out_dir
cat("epithelial cells:", nrow(S$meta), "| neighbours per query:", S$k_nb, "| neighbour types:", length(S$types), "\n")
pref <- c("Luminal epithelial 1","Luminal epithelial 2","Luminal epithelial 3","Basal epithelial","GABRP+ epithelial","Secretory epithelial","Proliferating epithelial")
states <- unique(S$meta$cell_type); states <- c(intersect(pref, states), setdiff(sort(states), pref))

set.seed(cfg$seed)
rows <- list()
for (g in S$genes) for (s in states) for (e in c("core","interface")) {
  q <- query_pool(S, s, e, g)
  npos <- length(q$pos); nneg <- length(q$neg); ok <- npos >= MINQ && nneg >= MINQ
  base <- data.table(state = s, env = e, gene = g, n_pos_all = npos, n_neg_all = nneg, n_pos_used = min(npos, NQ), n_neg_used = min(nneg, NQ),
                     sufficient = ok, pct_pos = 100 * npos / max(npos + nneg, 1))
  if (ok) {
    ds <- nb_diff(S, draw(q$pos, NQ), draw(q$neg, NQ)); da <- nb_diff(S, q$pos, q$neg)
  } else { ds <- da <- rep(NA_real_, length(S$types)) }
  rows[[length(rows) + 1]] <- cbind(base[rep(1, length(S$types))], neighbor = S$types, diff_sample = ds, diff_all = da)
}
res <- rbindlist(rows)
fwrite(res, file.path(out_dir, "neighbor_diff_full.csv"))
sm <- unique(res[, .(state, env, gene, n_pos_all, n_neg_all, n_pos_used, n_neg_used, sufficient)])
fwrite(sm, file.path(out_dir, "neighbor_diff_full_counts.csv"))
cat(sprintf("combinations: %d | sufficient (>=%d gene+ and gene- query cells): %d | insufficient: %d\n", nrow(sm), MINQ, sum(sm$sufficient), sum(!sm$sufficient)))

plot_hm <- function(val, ttl, file) {
  d <- copy(res); d[, v := get(val)]
  d[, row := factor(paste(state, env), levels = rev(paste(rep(states, each = 2), c("core","interface"))))]
  d[, neighbor := factor(neighbor, levels = S$types)]; d[, gene := factor(gene, levels = S$genes)]
  lim <- 30; d[, vv := pmax(pmin(v, lim), -lim)]
  p <- ggplot(d, aes(neighbor, row, fill = vv)) + geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(data = d[sufficient == FALSE & neighbor == S$types[1]], aes(label = "n<min"), colour = "grey30", size = 2.2, hjust = 0) +
    scale_fill_gradient2(low = col_low, mid = col_mid, high = col_high, midpoint = 0, limits = c(-lim, lim), na.value = "grey90",
                         name = "Difference\n(% points)") +
    facet_wrap(~ gene, ncol = 3) + labs(x = "Neighbor cell type", y = "Query epithelial state and environment", title = "Fine cell-type composition around metabolism-defined epithelial cells", subtitle = sub_ds(ttl, ds_name)) + theme_v1(9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title.y = element_text(size = 12), axis.title.x = element_text(size = 12),
          panel.border = element_blank(), panel.spacing = unit(1, "lines"), strip.text = element_text(face = "bold", size = 11))
  ggsave(file.path(out_dir, paste0(file, ".png")), p, width = 24, height = 28, dpi = 150)
  ggsave(file.path(out_dir, paste0(file, ".pdf")), p, width = 24, height = 28)
}
plot_hm("diff_sample", sprintf("Positive minus negative query cells, random draw of %d + %d (seed %d); grey: fewer than %d per group", NQ, NQ, cfg$seed, MINQ), "Fig4C_full_sample")
plot_hm("diff_all",    "Positive minus negative query cells, all query cells (no sampling)", "Fig4C_full_allcells")
cat("\nDone. Files in", out_dir, "\n")
