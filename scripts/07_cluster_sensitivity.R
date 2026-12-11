# 07_cluster_sensitivity.R -- R2 (HVG=300 / 15 PCs / resolution 0.5): were other values tested?
# Grid: n HVG x n PCs x resolution, on a random subsample of cells (default 30,000) for speed.
# Reference = HVG 300 (or all genes if fewer), 15 PCs, res 0.5. Reports #clusters, ARI vs reference, ARI vs final annotation.
# Usage: setwd("<repo>/scripts"); DATASET <- "rep1"; source("07_cluster_sensitivity.R", echo=FALSE)
# Optional before source(): N_SUB <- 30000
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(Seurat); library(data.table); library(ggplot2)})

ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)
NS <- if (exists("N_SUB")) N_SUB else 30000
obj <- readRDS(file.path(out_dir, "seurat_annotated.rds"))
set.seed(cfg$seed)
cells <- sample(colnames(obj), min(NS, ncol(obj)))
cnt <- LayerData(obj, assay="RNA", layer="counts")[, cells]
lab <- obj$cell_type[cells]
mg <- cfg$metabolic_genes[cfg$metabolic_genes %in% rownames(cnt)]
ng <- nrow(cnt)

ari <- function(a, b) { tab <- table(a, b); n <- sum(tab); sc <- function(x) sum(choose(x, 2))
  sa <- sc(rowSums(tab)); sb <- sc(colSums(tab)); sab <- sc(tab); e <- sa*sb/choose(n, 2)
  (sab - e) / (0.5*(sa + sb) - e) }

so <- NormalizeData(CreateSeuratObject(counts=cnt), verbose=FALSE)
hvgs <- sort(unique(c(200, min(300, ng), ng)))
pcs  <- c(10, 15, 20, 30)
ress <- c(0.3, 0.5, 0.8)
runs <- list(); store <- list()
for (nf in hvgs) {
  so <- FindVariableFeatures(so, selection.method="vst", nfeatures=nf, verbose=FALSE)
  vf <- VariableFeatures(so)
  so <- ScaleData(so, features=vf, verbose=FALSE)
  so <- RunPCA(so, features=vf, npcs=30, verbose=FALSE)
  for (np in pcs) {
    so <- FindNeighbors(so, reduction="pca", dims=1:np, verbose=FALSE)
    for (r in ress) {
      so <- FindClusters(so, resolution=r, verbose=FALSE)
      cl <- as.character(so$seurat_clusters)
      key <- paste(nf, np, r, sep="_"); store[[key]] <- cl
      runs[[key]] <- data.table(n_hvg=nf, n_pc=np, resolution=r, n_clusters=length(unique(cl)),
                                n_metabolic_in_hvg=sum(mg %in% vf), ARI_vs_annotation=ari(cl, lab))
      cat(sprintf("HVG %d | PC %d | res %.1f -> %d clusters\n", nf, np, r, length(unique(cl))))
    }
  }
}
R <- rbindlist(runs)
refkey <- paste(min(300, ng), 15, 0.5, sep="_")
R[, ARI_vs_reference := sapply(paste(n_hvg, n_pc, resolution, sep="_"), function(k) ari(store[[k]], store[[refkey]]))]
print(R, digits=3, nrows=100)
fwrite(R, file.path(out_dir, "cluster_sensitivity.csv"))

R[, hvg_lab := factor(ifelse(n_hvg==ng, "all genes", paste(n_hvg, "HVG")))]
p <- ggplot(R, aes(factor(n_pc), factor(resolution), fill=ARI_vs_reference)) + geom_tile() +
  geom_text(aes(label=n_clusters), size=3) + facet_wrap(~hvg_lab) +
  scale_fill_viridis_c(limits=c(0, 1), name="ARI vs\nreference") +
  labs(x="number of PCs", y="resolution", subtitle=sprintf("%s (n=%d cells; number = clusters; reference = %d HVG, 15 PCs, res 0.5)", ds_name, length(cells), min(300, ng))) +
  theme_bw(base_size=9)
ggsave(file.path(out_dir, "cluster_sensitivity.png"), p, width=10, height=3.5, dpi=150)
cat("Saved cluster_sensitivity.* in", out_dir, "\n")
