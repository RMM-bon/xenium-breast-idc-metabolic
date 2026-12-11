# 04_block_stats.R -- core vs interface, block-level statistics
# Usage: setwd("<repo>/scripts"); DATASET <- "rep1"; source("04_block_stats.R", echo=FALSE)
# Optional overrides BEFORE source(): BLOCK_UM <- 500; MIN_CELLS <- 10; N_BOOT <- 1000
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0 && exists("DATASET")) args <- DATASET
fa <- grep("--file=", commandArgs(FALSE), value=TRUE)
script_dir <- if (length(fa)>0) dirname(normalizePath(sub("--file=","",fa[1]))) else getwd()
source(file.path(script_dir,"config.R"))
suppressPackageStartupMessages({library(Seurat); library(data.table); library(ggplot2)})

ds_name <- args[1]; out_dir <- file.path(out_root, ds_name)
B   <- if (exists("BLOCK_UM")) BLOCK_UM else cfg$block_um
MINC <- if (exists("MIN_CELLS")) MIN_CELLS else 10
NB  <- if (exists("N_BOOT")) N_BOOT else 1000
tag <- sprintf("b%d_min%d", B, MINC)

obj  <- readRDS(file.path(out_dir,"seurat_annotated.rds"))
meta <- fread(file.path(out_dir,"cell_meta_niche.csv"), colClasses=list(character="cell"))  # keep IDs as text
meta <- meta[compartment=="epithelial" & niche_class %in% c("core","interface")]
genes <- cfg$metabolic_genes[cfg$metabolic_genes %in% rownames(obj)]
cat("cells in meta:", nrow(meta), "| found in object:", sum(meta$cell %in% colnames(obj)),
    "| layers:", paste(Layers(obj[["RNA"]]), collapse=","), "\n")
stopifnot(all(meta$cell %in% colnames(obj)))

# ---- log-normalised expression for the epithelial cells ----
get_expr <- function() {
  m <- tryCatch(LayerData(obj, assay="RNA", layer="data")[genes, meta$cell, drop=FALSE], error=function(e) NULL)
  if (is.null(m) || sum(m)==0) {
    cnt <- LayerData(obj, assay="RNA", layer="counts")[genes, meta$cell, drop=FALSE]
    m <- log1p(sweep(as.matrix(cnt), 2, obj$nCount_RNA[meta$cell], "/") * 1e4)
  }
  as.matrix(m)
}
E <- t(get_expr())                                   # cells x genes
dt <- cbind(meta[, .(cell, x, y, state=cell_type, cls=niche_class)], as.data.table(E))
dt[, block := paste(floor(x/B), floor(y/B))]

# ---- block availability at several block sizes (block purity / sparsity) ----
avail <- rbindlist(lapply(c(250,500,1000), function(bs) {
  d <- copy(dt); d[, blk := paste(floor(x/bs), floor(y/bs))]
  rbindlist(lapply(unique(d$state), function(s) {
    t <- dcast(d[state==s, .N, by=.(blk,cls)], blk ~ cls, value.var="N", fill=0)
    if (!"core" %in% names(t)) t$core <- 0L; if (!"interface" %in% names(t)) t$interface <- 0L
    data.table(block_um=bs, state=s, n_blocks=nrow(t),
      both_ge5=sum(t$core>=5 & t$interface>=5), both_ge10=sum(t$core>=10 & t$interface>=10),
      both_ge20=sum(t$core>=20 & t$interface>=20))
  }))
}))
print(avail)
fwrite(avail, file.path(out_dir,"block_availability.csv"))

# ---- statistics per state x gene ----
set.seed(cfg$seed)
res <- list()
for (s in sort(unique(dt$state))) {
  d <- dt[state==s]
  agg <- d[, c(list(n=.N), lapply(.SD, sum)), by=.(block,cls), .SDcols=genes]
  nc <- agg[cls=="core"]; ni <- agg[cls=="interface"]
  allb <- union(agg$block, character())
  Sc <- Si <- matrix(0, length(allb), length(genes), dimnames=list(allb, genes))
  nvc <- nvi <- setNames(numeric(length(allb)), allb)
  Sc[nc$block,] <- as.matrix(nc[, ..genes]); nvc[nc$block] <- nc$n
  Si[ni$block,] <- as.matrix(ni[, ..genes]); nvi[ni$block] <- ni$n
  pair <- allb[nvc[allb]>=MINC & nvi[allb]>=MINC]
  # bootstrap over blocks (pooled mean difference interface - core)
  bt <- replicate(NB, { i <- sample(length(allb), length(allb), TRUE)
          colSums(Si[i,,drop=FALSE])/max(sum(nvi[i]),1) - colSums(Sc[i,,drop=FALSE])/max(sum(nvc[i]),1) })
  for (g in genes) {
    xc <- d[cls=="core", get(g)]; xi <- d[cls=="interface", get(g)]
    mc <- Sc[pair,g]/nvc[pair]; mi <- Si[pair,g]/nvi[pair]
    bc <- allb[nvc[allb]>=MINC]; bi <- allb[nvi[allb]>=MINC]
    sg <- if (length(pair)>=5) suppressWarnings(wilcox.test(mi, mc, paired=TRUE, exact=FALSE)$p.value) else NA
    rs <- if (length(bc)>=3 && length(bi)>=3) suppressWarnings(wilcox.test(Si[bi,g]/nvi[bi], Sc[bc,g]/nvc[bc], exact=FALSE)$p.value) else NA
    nv <- if (length(xc)>=5 && length(xi)>=5) suppressWarnings(wilcox.test(xi, xc, exact=FALSE)$p.value) else NA
    res[[length(res)+1]] <- data.table(state=s, gene=g,
      n_core=length(xc), n_int=length(xi), n_blocks_paired=length(pair),
      mean_core=mean(xc), mean_int=mean(xi), delta=mean(xi)-mean(xc),
      delta_block_median=if (length(pair)>0) median(mi-mc) else NA,
      boot_lo=quantile(bt[g,],0.025), boot_hi=quantile(bt[g,],0.975),
      p_signed=sg, p_ranksum=rs, p_naive_cell=nv)
  }
}
R <- rbindlist(res)
for (p in c("p_signed","p_ranksum","p_naive_cell")) R[[sub("p_","q_",p)]] <- p.adjust(R[[p]], "BH")
R[, sig_signed := !is.na(q_signed) & q_signed < 0.05]
fwrite(R, file.path(out_dir, sprintf("block_stats_%s.csv", tag)))
print(R[, .(state, gene, n_core, n_int, n_blocks_paired, delta=round(delta,3),
            boot=sprintf("[%.3f,%.3f]",boot_lo,boot_hi), p_signed=signif(p_signed,2),
            q_signed=signif(q_signed,2), q_naive=signif(q_naive_cell,2))], nrows=200)

# ---- figure: effect (interface - core) with block-level significance ----
R[, lab := ifelse(sig_signed, "*", "")]
p <- ggplot(R, aes(gene, state, fill=delta)) + geom_tile() + geom_text(aes(label=lab), size=6) +
  scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0, name="interface - core\n(mean log-norm)") +
  labs(x=NULL, y=NULL, subtitle=sprintf("%s: %d um blocks, >=%d cells/block/class; * = BH q<0.05 (paired Wilcoxon on blocks)", ds_name, B, MINC)) +
  theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave(file.path(out_dir, sprintf("core_vs_interface_%s.png", tag)), p, width=9, height=4, dpi=150)
cat("Saved block_stats, block_availability and figure in", out_dir, "\n")
