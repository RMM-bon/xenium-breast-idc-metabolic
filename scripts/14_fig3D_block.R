# 14_fig3D_block.R -- Fig 3D redrawn from the block-level paired test + Supplementary Table S3
# Reads out/<dataset>/block_stats_b500_min10.csv made by 04_block_stats.R (500-um blocks, >=10 cells per class, paired Wilcoxon, BH).
# Usage (R console): setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("14_fig3D_block.R")
# Outputs in out/<dataset>/: Fig3D_block_paired.png/pdf, Supplementary_Table_S3_block_tests.csv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(fa) > 0) dirname(normalizePath(sub("--file=", "", fa[1]))) else getwd()
source(file.path(script_dir, "config.R")); source(file.path(script_dir, "fig_style.R"))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)

b <- fread(file.path(out_dir, "block_stats_b500_min10.csv"))
pref <- c("Luminal epithelial 1","Luminal epithelial 2","Luminal epithelial 3","Basal epithelial",
          "GABRP+ epithelial","Secretory epithelial","Proliferating epithelial")
states <- c(intersect(pref, unique(b$state)), setdiff(sort(unique(b$state)), pref))
genes  <- c(intersect(cfg$metabolic_genes, unique(b$gene)), setdiff(unique(b$gene), cfg$metabolic_genes))

nb <- b[, .(n = max(n_blocks_paired)), by = state]
b[, lab_state := paste0(state, " (n=", nb$n[match(state, nb$state)], ")")]
b[, `:=`(star = ifelse(q_signed < 0.001, "***", ifelse(q_signed < 0.01, "**", ifelse(q_signed < 0.05, "*", ""))))]
b[, `:=`(txt = ifelse(star == "", sprintf("%+.2f", delta_block_median), sprintf("%+.2f\n%s", delta_block_median, star)),
         sig = q_signed < 0.05,
         state_f = factor(lab_state, levels = rev(unique(lab_state[match(states, state)]))),
         gene_f = factor(gene, levels = genes))]

b[, tcol := ifelse(!sig | abs(delta_block_median) < 0.05, "grey55", ifelse(abs(delta_block_median) >= 0.3, "white", "black"))]
p <- ggplot(b, aes(gene_f, state_f, fill = delta_block_median)) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt, colour = tcol), size = 3.4, fontface = "bold", lineheight = 0.8, show.legend = FALSE) + scale_colour_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.6, 0.6), oob = scales::squish,
                       name = "Block-median\ndifference") +
  labs(x = "Gene", y = "Epithelial state (n = paired blocks)", title = "Spatial robustness of core\u2013interface metabolic differences",
       subtitle = sub_ds("Paired comparison in 500-\u00b5m blocks; Wilcoxon signed-rank test\n* q < 0.05, ** q < 0.01, *** q < 0.001; grey: not significant or |median| < 0.05", ds_name)) +
  theme_v1(13)
ggsave(file.path(out_dir, "Fig3D_block_paired.png"), p, width = 11.5, height = 6.4, dpi = 220)
ggsave(file.path(out_dir, "Fig3D_block_paired.pdf"), p, width = 11.5, height = 6.4)

tab <- b[order(factor(state, levels = states), factor(gene, levels = genes)),
         .(`Epithelial state` = state, Gene = gene, `Cells (core)` = n_core, `Cells (interface-related)` = n_int,
           `Paired blocks` = n_blocks_paired, `Block-median difference (interface - core)` = delta_block_median,
           `p (signed-rank)` = p_signed, `q (BH, signed-rank)` = q_signed,
           `p (rank-sum, unpaired)` = p_ranksum, `q (BH, rank-sum)` = q_ranksum,
           `Bootstrap 2.5%` = boot_lo, `Bootstrap 97.5%` = boot_hi)]
fwrite(tab, file.path(out_dir, "Supplementary_Table_S3_block_tests.csv"))
cat(sprintf("%d comparisons, %d with q < 0.05\nDone. Files in %s\n", nrow(b), sum(b$sig), out_dir))
