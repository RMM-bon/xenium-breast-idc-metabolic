# 06_niche_k_and_purity.R -- is k = 8 justified? Are 250/500/1000 um blocks single-niche?
# Usage: setwd("<repo>/scripts"); DATASET <- "rep1"; source("06_niche_k_and_purity.R", echo=FALSE)
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(cluster)})

ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)
meta <- fread(file.path(out_dir,"cell_meta_niche.csv"), colClasses=list(character="cell"))
comps <- intersect(c("endothelial","epithelial","immune","stromal","fibroblast","adipocyte"), names(meta))
cf <- as.matrix(meta[, ..comps])

ari <- function(a, b) { tab <- table(a, b); n <- sum(tab); sc <- function(x) sum(choose(x, 2))
  sa <- sc(rowSums(tab)); sb <- sc(colSums(tab)); sab <- sc(tab); e <- sa*sb/choose(n, 2)
  (sab - e) / (0.5*(sa + sb) - e) }
assign_nearest <- function(X, C) { d <- sapply(seq_len(nrow(C)), function(i) rowSums((X - matrix(C[i,], nrow(X), ncol(C), byrow=TRUE))^2)); max.col(-d, ties.method="first") }

# ================= A. choice of k =================
set.seed(cfg$seed)
ks <- 4:12
tr <- sample(nrow(cf), min(50000, nrow(cf)))
si <- sample(tr, min(5000, length(tr))); Dsi <- dist(cf[si,])
ka <- rbindlist(lapply(ks, function(k) {
  fits <- lapply(1:5, function(i) { set.seed(cfg$seed + i); kmeans(cf[tr,], centers=k, nstart=10, iter.max=100) })
  best <- fits[[which.min(sapply(fits, function(f) f$tot.withinss))]]
  cl <- assign_nearest(cf[si,], best$centers)
  sil <- if (length(unique(cl)) > 1) mean(silhouette(cl, Dsi)[,3]) else NA
  n <- length(tr); wss <- best$tot.withinss
  data.table(k=k, WSS=wss, BIC_kmeans=n*log(wss/n) + k*ncol(cf)*log(n), silhouette=sil,
             ARI_stability=mean(sapply(fits[-1], function(f) ari(fits[[1]]$cluster, f$cluster))))
}))
print(ka, digits=4)
fwrite(ka, file.path(out_dir, "niche_k_selection.csv"))
kl <- melt(ka, id.vars="k")
p <- ggplot(kl, aes(k, value)) + geom_line() + geom_point() + geom_vline(xintercept=cfg$niche_k, linetype=2, colour="#b2182b") +
  facet_wrap(~variable, scales="free_y", nrow=1) + scale_x_continuous(breaks=ks) + theme_bw(base_size=9) +
  labs(subtitle=sprintf("%s: niche k-means on 20-NN compartment fractions (dashed = k=%d). BIC is an approximation (WSS-based).", ds_name, cfg$niche_k))
ggsave(file.path(out_dir, "niche_k_selection.png"), p, width=12, height=3, dpi=150)

# ================= B. block purity =================
purity <- rbindlist(lapply(c(250, 500, 1000), function(bs) {
  d <- copy(meta); d[, blk := paste(floor(x/bs), floor(y/bs))]
  per <- d[, .(n=.N, dom_niche=max(table(niche))/.N, dom_class=max(table(niche_class))/.N), by=blk]
  ok <- per[n >= 20]
  e <- d[compartment=="epithelial" & niche_class %in% c("core","interface")]
  pe <- e[, .(n=.N, f_core=mean(niche_class=="core")), by=blk][n >= 20]
  data.table(block_um=bs, n_blocks_all=nrow(per), n_blocks_ge20cells=nrow(ok), median_cells=median(per$n),
             pct_niche_dom_ge50=100*mean(ok$dom_niche >= 0.5), pct_niche_dom_ge70=100*mean(ok$dom_niche >= 0.7),
             pct_niche_dom_ge90=100*mean(ok$dom_niche >= 0.9), median_niche_dom=median(ok$dom_niche),
             pct_class_dom_ge70=100*mean(ok$dom_class >= 0.7),
             n_epi_blocks=nrow(pe), pct_epi_blocks_pure_core_or_int=100*mean(pe$f_core >= 0.9 | pe$f_core <= 0.1),
             pct_epi_blocks_mixed=100*mean(pe$f_core > 0.1 & pe$f_core < 0.9))
}))
print(purity, digits=3)
fwrite(purity, file.path(out_dir, "block_purity.csv"))
cat("Saved niche_k_selection.* and block_purity.csv in", out_dir, "\n")
