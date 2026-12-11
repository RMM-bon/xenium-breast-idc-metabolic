# 03_niches.R -- spatial niches (20-NN compartment fractions -> k-means) and core/interface labels
# Usage: setwd("<repo>/scripts"); DATASET <- "rep1"; source("03_niches.R", echo=FALSE)
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(Seurat); library(RANN); library(data.table); library(ggplot2)})

ds_name <- args[1]; ds <- get_dataset(ds_name)
out_dir <- file.path(out_root, ds_name)
obj <- readRDS(file.path(out_dir,"seurat_annotated.rds"))

# ---- coordinates ----
cells <- fread(file.path(ds$dir,"cells.csv.gz"))
cells$cell_id <- as.character(cells$cell_id)
meta <- data.frame(cell=colnames(obj), cell_type=obj$cell_type, compartment=obj$compartment,
                   stringsAsFactors=FALSE)
m <- match(meta$cell, cells$cell_id)
stopifnot(!anyNA(m))
meta$x <- cells$x_centroid[m]; meta$y <- cells$y_centroid[m]

# ---- 20-NN compartment fractions (self excluded) ----
k <- cfg$niche_k_neighbors
nn <- nn2(as.matrix(meta[,c("x","y")]), k=k+1)$nn.idx[,-1]
comps <- sort(unique(meta$compartment))
# V1 column order (Epithelial, Immune, Fibroblast/CAF, Endothelial, Adipocyte) when the 5-compartment scheme is used
if (setequal(comps, c("epithelial","immune","fibroblast","endothelial","adipocyte")))
  comps <- c("epithelial","immune","fibroblast","endothelial","adipocyte")
cf <- sapply(comps, function(cp) rowMeans(matrix(meta$compartment[nn]==cp, nrow=nrow(nn))))
colnames(cf) <- comps

# ---- k-means on training subset, assign all cells to nearest centroid ----
set.seed(cfg$seed)
tr <- sample(nrow(cf), min(cfg$niche_train, nrow(cf)))
km <- kmeans(cf[tr,], centers=cfg$niche_k, nstart=20, iter.max=100)
cen <- km$centers
assign_nearest <- function(X, C) {
  d <- sapply(seq_len(nrow(C)), function(i) rowSums((X - matrix(C[i,], nrow(X), ncol(C), byrow=TRUE))^2))
  max.col(-d, ties.method="first")
}
meta$niche_id <- assign_nearest(cf, cen)

# core = epithelial fraction >= cfg$niche_core_min (0.90, as in the original analysis)
# ---- niche names assigned by rule from the mean compartment composition of each niche ----
comp_tab <- aggregate(cf, list(niche_id=meta$niche_id), mean)
comp_tab$n_cells <- as.integer(table(meta$niche_id)[as.character(comp_tab$niche_id)])
name_niche <- function(r) {
  g <- function(n) if (n %in% names(r)) r[[n]] else 0
  e <- g("epithelial"); i <- g("immune"); s <- g("stromal") + g("fibroblast") + g("adipocyte"); v <- g("endothelial")
  if (e >= cfg$niche_core_min) "Epithelial core"
  else if (e >= 0.35) { if (i >= s + v) "Epithelial-immune interface" else "Epithelial interface" }
  else { z <- c("Immune-rich"=i, "Stromal-rich"=s, "Vascular-rich"=v); names(z)[which.max(z)] }
}
base_name <- apply(comp_tab, 1, function(r) name_niche(as.list(as.numeric(r)) |> setNames(names(r))))
# classify on the base name (before de-duplication); duplicated names get " #2", " #3"
comp_tab$niche_class <- ifelse(base_name=="Epithelial core","core",
                        ifelse(grepl("^Epithelial", base_name),"interface","non-epithelial"))
comp_tab$niche <- ave(base_name, base_name, FUN=function(z) if (length(z)==1) z else paste0(z," #",seq_along(z)))
print(comp_tab, digits=2)
meta$niche <- comp_tab$niche[match(meta$niche_id, comp_tab$niche_id)]
meta$niche_class <- comp_tab$niche_class[match(meta$niche_id, comp_tab$niche_id)]
meta <- cbind(meta, round(cf,3))

# ---- epithelial cell types x niche ----
epi <- meta[meta$compartment=="epithelial",]
tb <- table(epi$cell_type, epi$niche_class)
cat("\nEpithelial populations by niche class (counts):\n"); print(tb)
cat("\nRow percentages:\n"); print(round(100*prop.table(tb,1),1))

# ---- validation against the archived V1 table (only meaningful if k-means reproduces V1 numbering) ----
if (ds_name == "idc_130") {
  v1_niche <- c("Mixed epithelial-stromal","Epithelial interface","Immune core","Epithelial-immune interface",
                "Epithelial core","Vascular niche","CAF-rich niche","Immune-stromal niche")
  meta$niche_v1 <- v1_niche[meta$niche_id]
  cat("\nV1-index niche names: all cells:\n"); print(round(100*prop.table(table(meta$niche_v1)),2))
  cat("\nEpithelial cell type x V1-index niche (row %); compare with archived epithelial_niche_percent:\n")
  print(round(100*prop.table(table(epi$cell_type, meta$niche_v1[meta$compartment=="epithelial"]),1),2))
  cat("\nNiche centers (compartment fractions), by niche_id:\n"); print(round(cen,3))
}
write.csv(comp_tab, file.path(out_dir,"niche_composition.csv"), row.names=FALSE)
write.csv(meta, file.path(out_dir,"cell_meta_niche.csv"), row.names=FALSE)

# ---- quick spatial map (downsampled) ----
set.seed(cfg$seed)
ss <- meta[sample(nrow(meta), min(80000, nrow(meta))),]
p <- ggplot(ss, aes(x, y, colour=niche)) + geom_point(size=0.1) + coord_equal() +
  scale_y_reverse() + theme_void() + guides(colour=guide_legend(override.aes=list(size=3)))
ggsave(file.path(out_dir,"spatial_niches.png"), p, width=9, height=6, dpi=150)
cat("Saved: niche_composition.csv, cell_meta_niche.csv, spatial_niches.png in", out_dir, "\n")
