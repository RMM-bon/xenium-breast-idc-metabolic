# 13_fig3BC_full.R -- Fig 3B/3C recomputed from ALL epithelial cells (no balanced subsampling)
# Percentage of gene-positive cells (log-normalised expression > 0) in epithelial core vs interface-related cells,
# per epithelial state x gene; delta = interface - core in percentage points (V1 definition).
# Also reports the V1-style balanced version (<=3000 cells per state, seed 123) for comparison.
# Usage (R console): setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("13_fig3BC_full.R")
# Outputs in out/<dataset>/: fig3BC_full_stats.csv, fig3BC_full_vs_balanced_summary.csv, Fig3B_full.png/pdf, Fig3C_full.png/pdf
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(fa) > 0) dirname(normalizePath(sub("--file=", "", fa[1]))) else getwd()
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "fig_style.R"))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)

meta <- fread(file.path(out_dir, "cell_meta_niche.csv"), colClasses = list(character = "cell"))
epi  <- meta[compartment == "epithelial"]
E    <- readRDS(file.path(out_dir, "epi_expr_cache.rds"))          # epithelial cells x panel genes (log-normalised), made by 09/10
stopifnot(nrow(E) == nrow(epi))
if (!is.null(rownames(E))) stopifnot(all(rownames(E) == epi$cell))
genes <- colnames(E)
states <- c(intersect(c("Luminal epithelial 1","Luminal epithelial 2","Luminal epithelial 3","Basal epithelial",
                        "GABRP+ epithelial","Secretory epithelial","Proliferating epithelial"), unique(epi$cell_type)),
            setdiff(sort(unique(epi$cell_type)), c("Luminal epithelial 1","Luminal epithelial 2","Luminal epithelial 3","Basal epithelial",
                        "GABRP+ epithelial","Secretory epithelial","Proliferating epithelial")))
use <- which(epi$niche_class %in% c("core", "interface"))          # other niches excluded (V1)

stats_for <- function(idx) {
  rbindlist(lapply(states, function(s) {
    ic <- idx[epi$cell_type[idx] == s & epi$niche_class[idx] == "core"]
    ii <- idx[epi$cell_type[idx] == s & epi$niche_class[idx] == "interface"]
    rbindlist(lapply(genes, function(g) {
      pc <- if (length(ic)) 100 * mean(E[ic, g] > 0) else NA_real_
      pi <- if (length(ii)) 100 * mean(E[ii, g] > 0) else NA_real_
      data.table(state = s, gene = g, n_core = length(ic), n_int = length(ii), pct_core = pc, pct_int = pi,
                 delta_pp = pi - pc, reliable = (!is.na(pc) && !is.na(pi) && (pc >= 5 || pi >= 5)))
    }))
  }))
}
full <- stats_for(use)

set.seed(cfg$seed)                                                  # V1-style balanced sample per state
bidx <- unlist(lapply(states, function(s) { i <- use[epi$cell_type[use] == s]; if (length(i) > 3000) sample(i, 3000) else i }))
bal <- stats_for(bidx)
cmp <- merge(full, bal[, .(state, gene, pct_core_bal = pct_core, pct_int_bal = pct_int, delta_bal = delta_pp)], by = c("state", "gene"))
cmp[, d_delta := delta_bal - delta_pp]
fwrite(cmp, file.path(out_dir, "fig3BC_full_stats.csv"))
rel <- cmp[reliable == TRUE]
summ <- data.table(n_rows = nrow(cmp), n_reliable = nrow(rel),
                   max_abs_d_delta_reliable = max(abs(rel$d_delta), na.rm = TRUE),
                   median_abs_d_delta_reliable = median(abs(rel$d_delta), na.rm = TRUE),
                   sign_agree_reliable = mean(sign(rel$delta_pp) == sign(rel$delta_bal), na.rm = TRUE),
                   spearman_delta = cor(rel$delta_pp, rel$delta_bal, method = "spearman", use = "complete.obs"))
fwrite(summ, file.path(out_dir, "fig3BC_full_vs_balanced_summary.csv")); print(summ)

# ---- Fig 3B: % gene-positive cells by environment (V1 layout: Core | Interface, values printed) ----
long <- melt(full, id.vars = c("state", "gene"), measure.vars = c("pct_core", "pct_int"), variable.name = "env", value.name = "pct")
long[, env := factor(ifelse(env == "pct_core", "Core", "Interface"), levels = c("Core", "Interface"))]
long[, `:=`(state = factor(state, levels = rev(states)), gene = factor(gene, levels = genes))]
pB <- ggplot(long, aes(gene, state, fill = pct)) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(is.na(pct), "", sprintf("%.1f", pct)), colour = !is.na(pct) & pct >= 70), size = 3.6, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  facet_wrap(~ env) +
  scale_fill_gradient(low = "#FFF5F0", high = "#B71C1C", limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), name = "Positive\ncells (%)") +
  labs(x = "Gene", y = "Epithelial state", title = "Metabolism-related gene positivity in epithelial core and interface",
       subtitle = sub_ds("Values indicate the percentage of gene-positive cells", ds_name)) +
  theme_v1(13) + theme(strip.background = element_rect(fill = "grey90", colour = "grey50"), strip.text = element_text(face = "bold", size = 14),
                       panel.spacing = unit(0.3, "cm"))
ggsave(file.path(out_dir, "Fig3B_full.png"), pB, width = 13, height = 6.5, dpi = 200); ggsave(file.path(out_dir, "Fig3B_full.pdf"), pB, width = 13, height = 6.5)

# ---- Fig 3C: interface minus core (percentage points). * = block-level paired test q < 0.05 with |block-median difference| >= 0.05;
#      grey text = fewer than 5% gene-positive cells in both environments ----
blk <- fread(file.path(out_dir, "block_stats_b500_min10.csv"))[, .(state, gene, q_signed, dmed = delta_block_median)]
full <- merge(full, blk, by = c("state", "gene"), all.x = TRUE)
full[, star := !is.na(q_signed) & q_signed < 0.05 & abs(dmed) >= 0.05]
full[, lab := sprintf("%+.1f%s", delta_pp, ifelse(star, "*", ""))]
full[, tcol := ifelse(!reliable, "grey55", ifelse(abs(delta_pp) >= 10, "white", "black"))]
full[, `:=`(state = factor(state, levels = rev(states)), gene = factor(gene, levels = genes))]
pC <- ggplot(full, aes(gene, state, fill = delta_pp)) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, colour = tcol), size = 3.6, fontface = "bold", show.legend = FALSE) + scale_colour_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-20, 20), oob = scales::squish,
                       breaks = seq(-20, 20, 10), name = "Interface \u2212 core\n(% points)") +
  labs(x = "Gene", y = "Epithelial state", title = "Interface-associated change in metabolism-related gene positivity",
       subtitle = sub_ds("Difference in positive-cell percentage: interface minus epithelial core\n* block-level q < 0.05 and |median| \u2265 0.05; grey: <5% positive in both environments", ds_name)) +
  theme_v1(13)
ggsave(file.path(out_dir, "Fig3C_full.png"), pC, width = 10.5, height = 6.2, dpi = 200); ggsave(file.path(out_dir, "Fig3C_full.pdf"), pC, width = 10.5, height = 6.2)
cat("\nDone. Files in", out_dir, "\n")
