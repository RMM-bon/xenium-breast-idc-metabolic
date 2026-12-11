# 10_repeat_sampling.R -- repeat the 250+/250- query-cell draw: how much do the Fig 4C values depend on the random draw?
# Usage: setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("10_repeat_sampling.R")
# Optional BEFORE source(): N_REP <- 1000 ; N_QUERY <- 250 ; ALL_COMBOS <- TRUE (all 154 combinations instead of the 8 in Fig 4C)
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R")); source(file.path(script_dir,"knn_common.R")); source(file.path(script_dir,"fig_style.R"))
suppressPackageStartupMessages({library(ggplot2)})
ds_name <- args[1]
NR  <- if (exists("N_REP"))   N_REP   else 1000
NQ  <- if (exists("N_QUERY")) N_QUERY else 250
ALL <- if (exists("ALL_COMBOS")) ALL_COMBOS else FALSE
S <- knn_setup(ds_name); out_dir <- S$out_dir
states_all <- unique(S$meta$cell_type)
find_state <- function(pat) { m <- states_all[grepl(pat, states_all, ignore.case = TRUE)]; if (length(m) != 1) stop("state pattern '", pat, "' matches: ", paste(m, collapse = ";")); m }

# The 8 comparisons shown in V1 Fig 4C (Methods, "Fine-scale k-nearest-neighbor analysis")
sel <- data.table(pat = c("^basal","luminal epithelial 1","secretory","proliferating","^basal","luminal epithelial 2","gabrp","secretory"),
                  gene = c("SCD","SCD","SCD","SCD","CAV1","CAV1","LDHB","SQLE"),
                  env  = c(rep("core",4), rep("interface",4)))
# Rep1 has its own state names (no "Luminal epithelial 1/2/3", "GABRP+", "Secretory"): the analogous comparisons are used instead
# (SCD in core of the Rep1 states where it differs; CAV1/LDHB at the interface of Basal and Luminal ER+). Patterns must match one state each.
if (ds_name == "rep1") sel <- data.table(
  pat  = c("^basal","luminal epithelial \\(er","esr1-low","progenitor","^basal","^basal","luminal epithelial \\(er","luminal epithelial \\(er"),
  gene = c("SCD","SCD","SCD","SCD","CAV1","LDHB","CAV1","LDHB"),
  env  = c(rep("core",4), rep("interface",4)))
combos <- if (ALL) CJ(state = states_all, env = c("core","interface"), gene = S$genes, sorted = FALSE) else
  sel[, .(state = sapply(pat, find_state), env, gene)]
combos <- combos[gene %in% S$genes]

set.seed(cfg$seed)
out <- list(); first <- list()
for (i in seq_len(nrow(combos))) {
  s <- combos$state[i]; e <- combos$env[i]; g <- combos$gene[i]
  q <- query_pool(S, s, e, g); npos <- length(q$pos); nneg <- length(q$neg)
  if (npos < 30 || nneg < 30) { cat(sprintf("skip %s | %s | %s: %d pos / %d neg\n", s, e, g, npos, nneg)); next }
  D <- t(replicate(NR, nb_diff(S, draw(q$pos, NQ), draw(q$neg, NQ))))           # NR x types
  da <- nb_diff(S, q$pos, q$neg)
  out[[length(out) + 1]] <- data.table(state = s, env = e, gene = g, n_pos_all = npos, n_neg_all = nneg, neighbor = S$types,
    mean_draw = colMeans(D), sd_draw = apply(D, 2, sd), q025 = apply(D, 2, quantile, 0.025), q975 = apply(D, 2, quantile, 0.975),
    frac_positive = colMeans(D > 0), first_draw = D[1, ], diff_all_cells = da)
  cat(sprintf("%s | %s | %s: %d+ / %d- query cells available; %d draws done\n", s, e, g, npos, nneg, NR))
}
res <- rbindlist(out)
res[, analysis := paste(state, env, gene)]
res[, sign_stable := (q025 > 0 & q975 > 0) | (q025 < 0 & q975 < 0)]
fwrite(res, file.path(out_dir, sprintf("neighbor_diff_repeat%d%s.csv", NR, if (ALL) "_all" else "")))
# summary per analysis: how large is the draw-to-draw noise relative to the effect?
sm <- res[, .(max_abs_mean_diff = max(abs(mean_draw)), median_sd_draw = median(sd_draw),
              max_sd_draw = max(sd_draw), n_types_sign_stable = sum(sign_stable & abs(mean_draw) >= 5),
              n_types_abs_ge5 = sum(abs(mean_draw) >= 5),
              max_gap_mean_vs_allcells = max(abs(mean_draw - diff_all_cells))), by = .(analysis, n_pos_all, n_neg_all)]
print(sm); fwrite(sm, file.path(out_dir, sprintf("neighbor_diff_repeat%d_summary.csv", NR)))

if (!ALL) {
  d <- copy(res); d[, neighbor := factor(neighbor, levels = rev(S$types))]
  p <- ggplot(d, aes(mean_draw, neighbor)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_segment(aes(x = q025, xend = q975, yend = neighbor), colour = "grey40") + geom_point(size = 1.3, colour = "#b2182b") +
    geom_point(aes(x = diff_all_cells), shape = 4, colour = "#2166ac", size = 1.5) +
    facet_wrap(~ analysis, ncol = 4, scales = "free_x") +
    labs(x = "Gene-positive minus gene-negative neighbor fraction (percentage points)", y = NULL,
         title = "Neighboring cell types of gene-positive epithelial cells",
         subtitle = sub_ds(sprintf("Mean (red) and 2.5-97.5%% range (bar) over %s random draws of %d gene-positive and %d gene-negative query cells; blue cross: all query cells", format(NR, big.mark = ","), NQ, NQ), ds_name)) +
    theme_v1(10) + theme(axis.text.x = element_text(angle = 0, hjust = 0.5), panel.border = element_rect(colour = "grey50", fill = NA),
                         panel.grid.major = element_line(colour = "grey93"), strip.background = element_rect(fill = "grey92", colour = NA))
  ggsave(file.path(out_dir, "Fig4C_repeat_sampling.png"), p, width = 18, height = 10, dpi = 150)
  ggsave(file.path(out_dir, "Fig4C_repeat_sampling.pdf"), p, width = 18, height = 10)
}
if (!ALL) {
  # V1-style Fig 4C: heatmap of the mean difference over the random draws (numbers printed); intervals are in neighbor_diff_repeat*.csv
  short <- function(x) trimws(sub(" epithelial", "", sub("GABRP\\+", "GABRP", x)))   # keeps "+" in names such as "(ER+)"
  hm <- copy(res)[, .(state, env, gene, neighbor, mean_draw)]
  hm[, row := sprintf("%s %s %s", short(state), env, gene)]
  hm[, row := factor(row, levels = rev(unique(row)))]; hm[, neighbor := factor(neighbor, levels = S$types)]
  lim <- 9
  ph <- ggplot(hm, aes(neighbor, row, fill = pmax(pmin(mean_draw, lim), -lim))) + geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = ifelse(abs(mean_draw) < 0.05, "0.0", sprintf("%+.1f", mean_draw)), colour = abs(mean_draw) >= 4), size = 3.4, fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim), name = "Difference\n(% points)") +
    labs(x = "Neighbor cell type", y = "Query epithelial state and gene", title = "Fine cell-type composition around metabolism-defined epithelial cells",
         subtitle = sub_ds("Neighbor proportion in gene-positive minus gene-negative query cells", ds_name)) + theme_v1(13)
  ggsave(file.path(out_dir, "Fig4C_repeat_heatmap.png"), ph, width = 11, height = 8.5, dpi = 200)
  ggsave(file.path(out_dir, "Fig4C_repeat_heatmap.pdf"), ph, width = 11, height = 8.5)
}
cat("\nThe interval reflects only the randomness of the 250+/250- draw (not a significance test); the blue x is the estimate from all available query cells.\nDone. Files in", out_dir, "\n")
