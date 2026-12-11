# 08_dotplot_full.R -- dot plots WITHOUT subsampling + corrected axes
# Usage (R console): setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("08_dotplot_full.R")
# Outputs in out/<dataset>/: dotplot_stats_*.csv, Fig1C_markers_full.png/pdf, Fig3A_full.png/pdf, Fig3A_balanced3000.png/pdf, Fig3A_full_vs_balanced.csv
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R")); source(file.path(script_dir,"fig_style.R"))
suppressPackageStartupMessages({library(Seurat); library(data.table); library(ggplot2)})
ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)

# Seurat-DotPlot convention: percent = % cells with normalised expression > 0;
# colour = z-score (across groups, per gene) of log1p(mean(expm1(expr))), clipped to [-2.5, 2.5].
dot_stats <- function(E, grp) {
  grp <- factor(grp)
  res <- rbindlist(lapply(levels(grp), function(g) {
    x <- E[grp == g, , drop = FALSE]
    data.table(group = g, gene = colnames(E), n_cells = nrow(x),
               pct = 100 * colMeans(x > 0), avg = log1p(colMeans(expm1(x))))
  }))
  res[, scaled := { z <- as.numeric(scale(avg)); z[is.na(z)] <- 0; pmax(pmin(z, 2.5), -2.5) }, by = gene]
  res
}
dot_plot <- function(st, gene_order, group_order, title, subtitle = NULL, ytitle = NULL, xtitle = "Gene", bottom_legend = FALSE) {
  st[, gene := factor(gene, levels = gene_order)]; st[, group := factor(group, levels = group_order)]   # first state at the bottom, as in V1
  ggplot(st, aes(gene, group, size = pct, colour = scaled)) + geom_point() +
    scale_size_continuous(range = c(0.2, 9), limits = c(0, 100), breaks = c(0, 25, 50, 75), name = "Percent Expressed") +
    scale_colour_gradient2(low = col_low, mid = col_mid, high = col_high, midpoint = 0, limits = c(-2.5, 2.5),
                           breaks = c(-2, -1, 0, 1, 2), name = "Average Expression") +
    labs(x = xtitle, y = ytitle, title = title, subtitle = subtitle) + theme_v1(13) +
    { if (bottom_legend) theme(legend.position = "bottom", legend.box = "horizontal", legend.title = element_text(face = "bold")) else NULL } +
    { if (bottom_legend) guides(size = guide_legend(title.position = "top", title.hjust = 0.5), colour = guide_colourbar(title.position = "top", title.hjust = 0.5)) else NULL }
}

obj  <- readRDS(file.path(out_dir, "seurat_annotated.rds"))
meta <- fread(file.path(out_dir, "cell_meta_niche.csv"), colClasses = list(character = "cell"))
stopifnot(all(meta$cell %in% colnames(obj)))
get_E <- function(genes, cells) {
  genes <- genes[genes %in% rownames(obj)]
  m <- tryCatch(LayerData(obj, assay = "RNA", layer = "data")[genes, cells, drop = FALSE], error = function(e) NULL)
  if (is.null(m) || sum(m) == 0) {
    cnt <- LayerData(obj, assay = "RNA", layer = "counts")[genes, cells, drop = FALSE]
    m <- log1p(sweep(as.matrix(cnt), 2, obj$nCount_RNA[cells], "/") * 1e4)
  }
  t(as.matrix(m))
}

# ---------- Fig 1C: lineage markers listed in V1 Methods, all cells, no subsampling ----------
markers <- c("ADIPOQ","PLIN1","CD79A","MS4A1","KRT5","KRT14","CD3E","NKG7","GNLY","PECAM1","VWF","PDGFRA","PDGFRB","CXCL12",
             "TPSAB1","KIT","LYZ","FCER1G","CD68","MZB1","MKI67","TOP2A","CENPF","GABRP")
mk_missing <- setdiff(markers, rownames(obj)); if (length(mk_missing)) cat("markers not on panel:", mk_missing, "\n")
mk <- markers[markers %in% rownames(obj)]
E1 <- get_E(mk, meta$cell); st1 <- dot_stats(E1, meta$cell_type)
fwrite(st1, file.path(out_dir, "dotplot_stats_fig1C_full.csv"))
ord_ct <- meta[, .N, by = cell_type][order(-N)]$cell_type
p1 <- dot_plot(copy(st1), mk, ord_ct, "Selected marker expression across annotated cell types", sub_ds("Dot plot calculated from all cells", ds_name), "Cell type", "Marker gene", TRUE)
ggsave(file.path(out_dir, "Fig1C_markers_full.png"), p1, width = 11, height = 6, dpi = 200)
ggsave(file.path(out_dir, "Fig1C_markers_full.pdf"), p1, width = 11, height = 6); rm(E1)

# ---------- Fig 3A: 11 metabolic genes x epithelial states ----------
epi <- meta[compartment == "epithelial"]
genes <- cfg$metabolic_genes[cfg$metabolic_genes %in% rownames(obj)]
cat("genes plotted (", length(genes), "):", genes, "\n")
E3 <- get_E(genes, epi$cell)
pref <- c("Luminal epithelial 1","Luminal epithelial 2","Luminal epithelial 3","Basal epithelial","GABRP+ epithelial","Secretory epithelial","Proliferating epithelial")
st_order <- c(intersect(pref, unique(epi$cell_type)), setdiff(sort(unique(epi$cell_type)), pref))
cat("epithelial states:", paste0(st_order, " (n=", epi[, .N, by = cell_type][match(st_order, cell_type)]$N, ")"), sep = "\n  ")

full <- dot_stats(E3, epi$cell_type)                                   # (a) every epithelial cell
set.seed(cfg$seed)                                                     # (b) V1-style balanced sample, <=3000 per state
idx <- unlist(lapply(st_order, function(s) { i <- which(epi$cell_type == s); if (length(i) > 3000) sample(i, 3000) else i }))
bal  <- dot_stats(E3[idx, , drop = FALSE], epi$cell_type[idx])
fwrite(full, file.path(out_dir, "dotplot_stats_fig3A_full.csv")); fwrite(bal, file.path(out_dir, "dotplot_stats_fig3A_balanced3000.csv"))
cmp <- merge(full[, .(group, gene, n_full = n_cells, pct_full = pct, scaled_full = scaled)],
             bal[,  .(group, gene, n_bal = n_cells, pct_bal = pct, scaled_bal = scaled)], by = c("group","gene"))
cmp[, `:=`(d_pct = pct_bal - pct_full, d_scaled = scaled_bal - scaled_full)]
fwrite(cmp, file.path(out_dir, "Fig3A_full_vs_balanced.csv"))
cat(sprintf("full vs balanced: max |d_pct| = %.2f pp, max |d_scaled| = %.2f, Spearman(scaled) = %.3f\n",
            max(abs(cmp$d_pct)), max(abs(cmp$d_scaled)), cor(cmp$scaled_full, cmp$scaled_bal, method = "spearman")))
pA <- dot_plot(copy(full), genes, st_order, "Metabolism-related gene expression across epithelial states", sub_ds("Selected metabolism-related genes available in the targeted Xenium panel", ds_name), "Epithelial state")
pB <- dot_plot(copy(bal),  genes, st_order, "Metabolism-related gene expression across epithelial states", sub_ds(sprintf("Balanced sample, up to 3,000 cells per state (seed %d)", cfg$seed), ds_name), "Epithelial state")
ggsave(file.path(out_dir, "Fig3A_full.png"), pA, width = 9, height = 5, dpi = 200); ggsave(file.path(out_dir, "Fig3A_full.pdf"), pA, width = 9, height = 5)
ggsave(file.path(out_dir, "Fig3A_balanced3000.png"), pB, width = 9, height = 5, dpi = 200); ggsave(file.path(out_dir, "Fig3A_balanced3000.pdf"), pB, width = 9, height = 5)
cat("\nDone. Files in", out_dir, "\n")
