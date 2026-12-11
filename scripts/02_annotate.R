# 02_annotate.R  -- cluster annotation (marker-based): the Rep1 table below, or annotation_<dataset>.csv for other datasets
# Usage (interactive): setwd("<repo>/scripts"); DATASET <- "rep1"; source("02_annotate.R", echo=FALSE)
# NOTE: cluster numbers are specific to one clustering run. Do not reuse a map for another dataset or a new run;
#       derive it from out/<dataset>/cluster_markers.csv (written by script 01) and edit the table below.

args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})

ds_name <- args[1]
out_dir <- file.path(out_root, ds_name)
obj <- readRDS(file.path(out_dir, "seurat_projected.rds"))

# ---- Rep1: cluster -> label, assigned from the cluster marker means (markers noted per row) ----
ann <- data.frame(
  cluster = as.character(0:13),
  cell_type = c(
    "T cell",                              # 0
    "Luminal epithelial (proliferating, ESR1-low)", # 1  MKI67/TOP2A/CENPF high
    "Macrophage/myeloid",                  # 2
    "Endothelial",                         # 3  CAV1, PPARG high
    "Fibroblast/CAF",                      # 4
    "Luminal epithelial (ER+)",            # 5  ESR1/FOXA1 high
    "Cytotoxic T/NK",                      # 6
    "Basal/myoepithelial",                 # 7  KRT5/KRT14 high
    "Luminal epithelial (proliferating, ELF5+)", # 8
    "Plasma cell",                         # 9
    "B cell",                              # 10
    "Luminal progenitor (KIT+/KRT15+)",    # 11 ELF5/KIT/PIGR/ALDH1A3
    "Plasmacytoid DC",                     # 12
    "Mast cell"),                          # 13 KIT very high, EPCAM low
  compartment = c("immune","epithelial","immune","endothelial","stromal","epithelial",
                  "immune","epithelial","epithelial","immune","immune","epithelial",
                  "immune","immune"),
  stringsAsFactors = FALSE)
# ------------------------------------------------------------------------------
# For any other dataset, provide analysis/annotation_<dataset>.csv (columns: cluster,cell_type,compartment);
# it replaces the Rep1 table above.
csv <- file.path(script_dir, paste0("annotation_", ds_name, ".csv"))
if (file.exists(csv)) { ann <- read.csv(csv, stringsAsFactors=FALSE, colClasses="character"); cat("Using", csv, "\n") }
if (ds_name != "rep1" && !file.exists(csv)) stop("No annotation file for ", ds_name, ": ", csv)

cl_col <- if ("cluster_full" %in% colnames(obj@meta.data)) "cluster_full" else "sketch_clusters"
cl <- as.character(obj[[cl_col]][,1])
stopifnot(all(unique(cl) %in% ann$cluster))
obj$cell_type   <- ann$cell_type[match(cl, ann$cluster)]
obj$compartment <- ann$compartment[match(cl, ann$cluster)]

tab <- as.data.frame(table(cell_type=obj$cell_type, compartment=obj$compartment))
tab <- tab[tab$Freq>0,]
print(tab)
write.csv(ann, file.path(out_dir,"cluster_annotation.csv"), row.names=FALSE)
write.csv(tab, file.path(out_dir,"cell_type_counts.csv"), row.names=FALSE)

# metabolic-gene presence + HVG membership
mg <- cfg$metabolic_genes
present <- mg[mg %in% rownames(obj)]
cat("Metabolic genes in panel:", paste(present, collapse=", "), "\n")
cat("Missing from panel:", paste(setdiff(mg, present), collapse=", "), "\n")
hv <- tryCatch(VariableFeatures(obj[["RNA"]]), error=function(e) character(0))
cat("In HVG:", paste(intersect(present, hv), collapse=", "), "\n")
cat("Not in HVG:", paste(setdiff(present, hv), collapse=", "), "\n")

saveRDS(obj, file.path(out_dir,"seurat_annotated.rds"))
cat("Saved annotated object and tables to", out_dir, "\n")
