# 11_export_for_resolvi.R -- export a spatial window (all cell types, raw counts, 380 genes) for resolVI (Python)
# Usage: setwd("<repo>/scripts"); commandArgs <- function(trailingOnly=FALSE) "idc_130"; source("11_export_for_resolvi.R")
# Optional BEFORE source(): WIN_X0 <- 3500; WIN_Y0 <- 1000; WIN_W <- 4000 (um); TAG <- "resolvi" (output sub-folder name)
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(Seurat); library(data.table); library(Matrix)})
ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)
X0 <- if (exists("WIN_X0")) WIN_X0 else 3500; Y0 <- if (exists("WIN_Y0")) WIN_Y0 else 1000; W <- if (exists("WIN_W")) WIN_W else 4000
meta <- fread(file.path(out_dir, "cell_meta_niche.csv"), colClasses=list(character="cell"))
win <- meta[x >= X0 & x < X0 + W & y >= Y0 & y < Y0 + W]
cat("window cells:", nrow(win), "| epithelial core:", win[compartment=="epithelial" & niche_class=="core", .N],
    "| epithelial interface:", win[compartment=="epithelial" & niche_class=="interface", .N], "\n")
obj <- readRDS(file.path(out_dir, "seurat_annotated.rds"))
cnt <- LayerData(obj, assay="RNA", layer="counts")[, win$cell]
stopifnot(all(cnt@x == round(cnt@x)))                       # raw integer counts
TAGN <- if (exists("TAG")) TAG else "resolvi"; rd <- file.path(out_dir, TAGN); dir.create(rd, showWarnings=FALSE)
writeMM(cnt, file.path(rd, "counts.mtx"))                   # genes x cells
writeLines(rownames(cnt), file.path(rd, "genes.txt"))
fwrite(win[, .(cell, cell_type, compartment, niche_class, x, y)], file.path(rd, "cells.csv"))
cat("written to", rd, "| genes:", nrow(cnt), "| cells:", ncol(cnt), "\n")
