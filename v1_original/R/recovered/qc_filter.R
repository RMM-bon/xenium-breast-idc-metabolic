# xenium_console_history.Rhistory, lines 54-58
xenium$control_fraction <- (
xenium$control_probe_counts +
xenium$control_codeword_counts
) / pmax(xenium$total_counts, 1)
xenium$nucleus_cell_ratio <- xenium$nucleus_area / xenium$cell_area

# xenium_console_history.Rhistory, lines 135-146
xenium$qc_pass <- with(
xenium[[]],
nCount_RNA >= 25 &
nFeature_RNA >= 20 &
cell_area >= 15 &
cell_area <= 600 &
nucleus_area >= 5 &
nucleus_area <= 150 &
nucleus_cell_ratio >= 0.03 &
nucleus_cell_ratio <= 0.90 &
control_fraction <= 0.05
)

# xenium_console_history.Rhistory, lines 202-205
xenium_qc <- subset(
xenium,
cells = colnames(xenium)[xenium$qc_pass]
)
