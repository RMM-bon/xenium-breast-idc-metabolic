# fig_style.R -- common figure style, close to the V1 figures: white background, axis lines on the left and bottom only,
# no grid or panel frame, bold centred title with a plain subtitle, black axis text.
# Sourced by 08, 09, 10, 13 and 14. For the main dataset (idc_130) no dataset label is printed; Rep1 and ILC get one in the subtitle.
suppressPackageStartupMessages(library(ggplot2))
ds_label <- function(ds) switch(ds, idc_130 = "", rep1 = "Rep1", ilc = "ILC", ds)
sub_ds   <- function(txt, ds) { l <- ds_label(ds); if (nzchar(l)) paste0(txt, " (", l, ")") else txt }
theme_v1 <- function(base = 13) {
  theme_classic(base_size = base) +
    theme(plot.title = element_text(face = "bold", size = base + 4, hjust = 0.5),
          plot.subtitle = element_text(size = base, hjust = 0.5, margin = margin(b = 10)),
          plot.title.position = "plot",
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "black"),
          axis.text.y = element_text(colour = "black"),
          axis.title.y = element_text(size = base + 3),
          axis.line = element_line(colour = "black", linewidth = 0.6),
          legend.title = element_text(size = base), legend.text = element_text(size = base - 1),
          strip.background = element_blank(), strip.text = element_text(face = "bold"))
}
# V1-like diverging colours (light blue - white - red)
col_low <- "#A9C2E6"; col_mid <- "white"; col_high <- "#BE0A1E"
