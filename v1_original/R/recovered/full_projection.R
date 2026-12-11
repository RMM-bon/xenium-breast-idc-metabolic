# xenium_reproducible_analysis.R, lines 181-192
  xenium_qc <- ProjectData(
    object = xenium_qc,
    assay = "RNA",
    full.reduction = "pca.full",
    sketched.assay = "sketch",
    sketched.reduction = "pca",
    umap.model = "umap.sketch",
    dims = 1:15,
    refdata = list(celltype_full = "celltype_sketch")
  )

  DefaultAssay(xenium_qc) <- "RNA"
