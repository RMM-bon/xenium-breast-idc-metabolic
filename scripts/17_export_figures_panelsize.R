# 17_export_figures_panelsize.R -- export every replacement figure at the exact size of the ORIGINAL panel on the Figures.pptx slide
# (shown size after crop, inches). Reads only existing CSV outputs; no Seurat object / no re-computation.
# Usage (R console):
#   setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("17_export_figures_panelsize.R")
# Needs in out/idc_130/ : dotplot_stats_fig3A_full.csv, fig3BC_full_stats.csv, block_stats_b500_min10.csv,
#                         neighbor_diff_repeat1000.csv, dotplot_stats_fig1C_full_v2.csv (copy the file I sent you into this folder)
# Outputs in out/idc_130/panelsize/ : Fig1C, Fig3A, Fig3B, Fig3C, Fig3D, Fig4C  (.png 300 dpi + .pdf), plus panel_sizes_check.csv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 && exists("DATASET")) args <- DATASET
if (length(args) == 0) args <- "idc_130"
fa <- grep("--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(fa) > 0) dirname(normalizePath(sub("--file=", "", fa[1]))) else getwd()
source(file.path(script_dir, "config.R")); source(file.path(script_dir, "fig_style.R"))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
ds_name <- args[1]; in_dir <- file.path(out_root, ds_name); out_dir <- file.path(in_dir, "panelsize"); dir.create(out_dir, showWarnings = FALSE)

# ---- target sizes (inches) = original panel size on the slide; orig_w = width of the previous R export (used only to scale text) ----
SZ <- list(
  Fig1C = c(w = 7.095, h = 6.713, orig_w = 8.0),
  Fig3A = c(w = 6.350, h = 3.655, orig_w = 7.5),
  Fig3B = c(w = 6.778, h = 3.902, orig_w = 8.0),
  Fig3C = c(w = 6.644, h = 3.605, orig_w = 7.8),
  Fig3D = c(w = 6.050, h = 3.902, orig_w = 7.2),
  Fig4C = c(w = 6.773, h = 5.652, orig_w = 6.6))
need <- function(f) { p <- file.path(in_dir, f); if (!file.exists(p)) stop("missing input: ", p); fread(p) }
chk <- function(d, cols, nm) if (!all(cols %in% names(d))) stop(nm, ": expected columns ", paste(cols, collapse = ", "), "; found ", paste(names(d), collapse = ", "))
save2 <- function(p, nm) {
  s <- SZ[[nm]]
  ggsave(file.path(out_dir, paste0(nm, ".png")), p, width = s["w"], height = s["h"], dpi = 300, units = "in")
  ggsave(file.path(out_dir, paste0(nm, ".pdf")), p, width = s["w"], height = s["h"], units = "in")
  cat(sprintf("%s: %.3f x %.3f in\n", nm, s["w"], s["h"]))
}
sc  <- function(nm) unname(SZ[[nm]]["w"] / SZ[[nm]]["orig_w"])      # text scale factor
txt <- function(nm, size) max(1.9, size * sc(nm))                    # geom_text size (mm)
th  <- function(nm) theme_v1(13 * sc(nm)) + theme(plot.title = element_text(size = 13 * sc(nm) * 1.05, face = "bold"),
                                                  plot.subtitle = element_text(size = 13 * sc(nm) * 0.8),
                                                  plot.margin = margin(3, 4, 3, 3))
epi_pref <- c("Luminal epithelial 1", "Luminal epithelial 2", "Luminal epithelial 3", "Basal epithelial", "GABRP+ epithelial", "Secretory epithelial", "Proliferating epithelial")

# ---- dot plot (size = % cells with normalised expression > 0; colour = per-gene z-score, clipped) ----
dot_csv <- function(D, genes, groups, nm, title, subtitle, xlab, ylab, clim, cbreaks, grp_levels) {
  D <- copy(D)[gene %in% genes]
  D[, `:=`(gene = factor(gene, levels = genes), group = factor(group, levels = grp_levels))]
  D[, z := pmax(pmin(scaled, clim[2]), clim[1])]
  s <- sc(nm)
  ggplot(D, aes(gene, group)) + geom_point(aes(size = pct, colour = z)) +
    scale_size_continuous(range = c(0.15, if (nm == "Fig1C") 5.2 else 9 * s * 1.15), limits = c(0, 100), breaks = c(0, 25, 50, 75), name = "Percent\nExpressed") +
    scale_colour_gradient2(low = col_low, mid = col_mid, high = col_high, midpoint = 0, limits = clim, breaks = cbreaks, name = "Average\nExpression") +
    labs(title = title, subtitle = subtitle, x = xlab, y = ylab) + th(nm) +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1), legend.position = "bottom", legend.box = "horizontal", legend.title = element_text(face = "bold", size = 8.5),
          legend.text = element_text(size = 8.5), legend.spacing.x = unit(0.5, "cm")) +
    guides(colour = guide_colourbar(title.position = "top", barwidth = unit(3, "cm"), barheight = unit(0.25, "cm")),
           size = guide_legend(title.position = "top", nrow = 1))
}

# ===== Fig 1C : 32 markers x 15 cell types (alphabetical, Adipocyte bottom / Secretory top), colour range -1..2 =====
D1 <- need("dotplot_stats_fig1C_full_v2.csv"); chk(D1, c("group", "gene", "pct", "scaled"), "Fig1C")
g1c <- c("ADIPOQ","PLIN1","CD79A","MS4A1","KRT5","KRT14","CD3E","NKG7","GNLY","PECAM1","VWF","PDGFRA","PDGFRB","CXCL12",
         "GABRP","KRT23","ESR1","PGR","FOXA1","KRT8","ERBB2","TPSAB1","KIT","LYZ","FCER1G","CD68","MZB1","MKI67","TOP2A","CENPF","MUC1","SCGB2A1")
stopifnot(all(g1c %in% D1$gene))
p1 <- dot_csv(D1, g1c, NULL, "Fig1C", "Selected marker expression across annotated cell types", "Dot plot calculated from all cells",
              "Marker gene", "Cell type", c(-1, 2), c(-1, 0, 1, 2), sort(unique(D1$group)))
save2(p1, "Fig1C")

# ===== Fig 3A : 11 metabolism genes x epithelial states (all epithelial cells) =====
D3 <- need("dotplot_stats_fig3A_full.csv"); chk(D3, c("group", "gene", "pct", "scaled"), "Fig3A")
g3 <- cfg$metabolic_genes[cfg$metabolic_genes %in% D3$gene]
st3 <- c(intersect(epi_pref, unique(D3$group)), setdiff(sort(unique(D3$group)), epi_pref))
lim3 <- c(-2.5, 2.5)
p3a <- dot_csv(D3, g3, NULL, "Fig3A", "Metabolism-related gene expression across epithelial states", sub_ds("Selected metabolism-related genes in the Xenium panel", ds_name),
               "Gene", "Epithelial state", lim3, c(-2, -1, 0, 1, 2), rev(st3))
p3a <- p3a + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save2(p3a, "Fig3A")

# ===== Fig 3B / 3C : % gene-positive cells (core | interface) and interface - core (pp) =====
S <- need("fig3BC_full_stats.csv"); chk(S, c("state", "gene", "pct_core", "pct_int", "delta_pp", "reliable"), "Fig3B/C")
genes <- cfg$metabolic_genes[cfg$metabolic_genes %in% S$gene]
stt <- c(intersect(epi_pref, unique(S$state)), setdiff(sort(unique(S$state)), epi_pref))
S <- S[gene %in% genes]
long <- melt(S, id.vars = c("state", "gene"), measure.vars = c("pct_core", "pct_int"), variable.name = "env", value.name = "pct")
long[, env := factor(ifelse(env == "pct_core", "Core", "Interface"), levels = c("Core", "Interface"))]
long[, `:=`(state = factor(state, levels = rev(stt)), gene = factor(gene, levels = genes))]
p3b <- ggplot(long, aes(gene, state, fill = pct)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(is.na(pct), "", sprintf("%.0f", pct)), colour = !is.na(pct) & pct >= 70), size = txt("Fig3B", 3.6), show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + facet_wrap(~ env) +
  scale_fill_gradient(low = "#FFF5F0", high = "#B71C1C", limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), name = "Positive\ncells (%)") +
  labs(x = "Gene", y = "Epithelial state", title = "Metabolism-related gene positivity in epithelial core and interface",
       subtitle = sub_ds("Values indicate the percentage of gene-positive cells (rounded)", ds_name)) +
  th("Fig3B") + theme(strip.background = element_rect(fill = "grey90", colour = "grey50"), strip.text = element_text(face = "bold"),
                      panel.spacing = unit(0.15, "cm"), axis.text.x = element_text(angle = 45, hjust = 1))
save2(p3b, "Fig3B")

blk <- need("block_stats_b500_min10.csv"); chk(blk, c("state", "gene", "q_signed", "delta_block_median"), "block stats")
setnames(blk, "delta_block_median", "dmed")
C <- merge(S, blk[, .(state, gene, q_signed, dmed)], by = c("state", "gene"), all.x = TRUE)
C[, star := !is.na(q_signed) & q_signed < 0.05 & abs(dmed) >= 0.05]
C[, lab := sprintf("%+.1f%s", delta_pp, ifelse(star, "*", ""))]
C[, tcol := ifelse(!reliable, "grey55", ifelse(abs(delta_pp) >= 10, "white", "black"))]
C[, `:=`(state = factor(state, levels = rev(stt)), gene = factor(gene, levels = genes))]
p3c <- ggplot(C, aes(gene, state, fill = delta_pp)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = lab, colour = tcol), size = txt("Fig3C", 3.1), fontface = "bold", show.legend = FALSE) + scale_colour_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-20, 20), oob = scales::squish,
                       breaks = seq(-20, 20, 10), name = "Interface \u2212 core\n(% points)") +
  labs(x = "Gene", y = "Epithelial state", title = "Interface-associated change in metabolism-related gene positivity",
       subtitle = sub_ds("Interface minus epithelial core (percentage points)\n* block-level q < 0.05 and |median| \u2265 0.05; grey: <5% positive in both", ds_name)) +
  th("Fig3C") + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save2(p3c, "Fig3C")

# ===== Fig 3D : same content as 14_fig3D_block.R (block-level paired test; *, **, *** = q<0.05/0.01/0.001; n = paired blocks) =====
bb <- need("block_stats_b500_min10.csv"); chk(bb, c("state", "gene", "q_signed", "delta_block_median", "n_blocks_paired"), "Fig3D")
st_d <- c(intersect(epi_pref, unique(bb$state)), setdiff(sort(unique(bb$state)), epi_pref))
g_d  <- c(intersect(cfg$metabolic_genes, unique(bb$gene)), setdiff(unique(bb$gene), cfg$metabolic_genes))
nb <- bb[, .(n = max(n_blocks_paired)), by = state]
bb[, lab_state := paste0(state, " (n=", nb$n[match(state, nb$state)], ")")]
bb[, star := ifelse(q_signed < 0.001, "***", ifelse(q_signed < 0.01, "**", ifelse(q_signed < 0.05, "*", "")))]
bb[, `:=`(txt = ifelse(star == "", sprintf("%.2f", delta_block_median), sprintf("%.2f\n%s", delta_block_median, star)),
          sig = q_signed < 0.05,
          state_f = factor(lab_state, levels = rev(unique(lab_state[match(st_d, state)]))), gene_f = factor(gene, levels = g_d))]
bb[, tcol := ifelse(!sig | abs(delta_block_median) < 0.05, "grey55", ifelse(abs(delta_block_median) >= 0.3, "white", "black"))]
p3d <- ggplot(bb, aes(gene_f, state_f, fill = delta_block_median)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = txt, colour = tcol), size = 2.5, fontface = "bold", lineheight = 0.8, show.legend = FALSE) + scale_colour_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.6, 0.6), oob = scales::squish, name = "Block-median\ndifference") +
  labs(x = "Gene", y = "Epithelial state (n = paired blocks)", title = "Spatial robustness of core\u2013interface metabolic differences",
       subtitle = sub_ds("Paired comparison in 500-\u00b5m blocks; Wilcoxon signed-rank test\n* q < 0.05, ** q < 0.01, *** q < 0.001; grey: not significant or |median| < 0.05", ds_name)) +
  th("Fig3D") + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title = element_text(size = 9.5))
save2(p3d, "Fig3D")

# ===== Fig 4C : mean neighbour-fraction difference over 1,000 random 250+/250- draws =====
R <- need("neighbor_diff_repeat1000.csv"); chk(R, c("state", "env", "gene", "neighbor", "mean_draw"), "Fig4C")
short <- function(x) trimws(sub(" epithelial", "", sub("GABRP\\+", "GABRP", x)))
R[, row := sprintf("%s %s %s", short(state), env, gene)]
want <- c("Basal core SCD", "Luminal 1 core SCD", "Proliferating core SCD", "Secretory core SCD",
          "Basal interface CAV1", "GABRP interface LDHB", "Luminal 2 interface CAV1", "Secretory interface SQLE")   # row order of the original Fig 4C
rows <- c(intersect(want, unique(R$row)), setdiff(unique(R$row), want)); types <- unique(R$neighbor)
R[, `:=`(row = factor(row, levels = rev(rows)), neighbor = factor(neighbor, levels = types))]
lim4 <- 6
p4 <- ggplot(R, aes(neighbor, row, fill = pmax(pmin(mean_draw, lim4), -lim4))) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(abs(mean_draw) < 0.05, "0.0", sprintf("%+.1f", mean_draw)), colour = abs(mean_draw) >= 4), size = 2.3, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim4, lim4), breaks = c(-4, 0, 4), name = "Difference\n(% points)") +
  labs(x = "Neighbor cell type", y = "Query epithelial state and gene") +      # no title/subtitle, as in the original panel
  theme_v1(9) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5), axis.text.y = element_text(size = 8),
                      axis.title = element_text(size = 10), legend.title = element_text(size = 8), legend.text = element_text(size = 8),
                      legend.key.width = unit(0.3, "cm"), legend.key.height = unit(0.9, "cm"), plot.margin = margin(3, 3, 3, 3))
save2(p4, "Fig4C")

fwrite(data.table(figure = names(SZ), width_in = sapply(SZ, `[`, "w"), height_in = sapply(SZ, `[`, "h")), file.path(out_dir, "panel_sizes_check.csv"))
cat("\nDone. Files in", out_dir, "\n")
