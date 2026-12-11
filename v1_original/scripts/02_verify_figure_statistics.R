# Verify the manuscript's saved quantitative results from the publication checkpoint.
checkpoint <- readRDS("reference/publication_session_objects.rds")
atlas <- checkpoint$celltype_summary
niche_percent <- checkpoint$epithelial_niche_percent
bootstrap_cell_data <- checkpoint$bootstrap_cell_data
metabolic_environment_difference <- checkpoint$metabolic_environment_difference
epithelial_types <- unique(checkpoint$spatial_bootstrap_results$Population)
metabolism_genes <- unique(checkpoint$spatial_bootstrap_results$Gene)

stopifnot(
  sum(atlas$Cell_count) == 552011L, nrow(atlas) == 15L,
  atlas$Cell_count[atlas$Cell_type == "Luminal epithelial 1"] == 164181L,
  atlas$Cell_count[atlas$Cell_type == "Fibroblast/CAF"] == 59619L,
  atlas$Cell_count[atlas$Cell_type == "Luminal epithelial 2"] == 57648L,
  identical(dim(niche_percent), c(7L, 8L)),
  all(abs(rowSums(niche_percent) - 100) < 1e-10),
  all(round(niche_percent["Luminal epithelial 2", c(
    "Epithelial core", "Epithelial interface", "Mixed epithelial-stromal",
    "Epithelial-immune interface"
  )], 1L) == c(17.9, 43.3, 25.5, 8.8)),
  length(metabolism_genes) == 11L, length(epithelial_types) == 7L,
  !anyDuplicated(bootstrap_cell_data$Cell_ID),
  all(table(bootstrap_cell_data$Population) <= 3000L),
  all(bootstrap_cell_data$Spatial_block == with(bootstrap_cell_data,
    paste(floor(x_centroid / 500), floor(y_centroid / 500), sep = "_")))
)

# The replay uses the archived sample and exactly the original block resampling order.
source("R/replay_bootstrap.R")
spatial_bootstrap_results <- replay_block_bootstrap(
  bootstrap_cell_data, epithelial_types, metabolism_genes
)
major <- spatial_bootstrap_results[
  spatial_bootstrap_results$Robust & abs(spatial_bootstrap_results$Difference) >= 3, ]
robust_major_results <- major[order(abs(major$Difference), decreasing = TRUE), ]
stopifnot(isTRUE(all.equal(spatial_bootstrap_results, checkpoint$spatial_bootstrap_results,
                          tolerance = 1e-10)),
          isTRUE(all.equal(robust_major_results, checkpoint$robust_major_results,
                          tolerance = 1e-10)))

keys <- c("Population", "Gene")
core_interface <- merge(spatial_bootstrap_results, metabolic_environment_difference, by = keys)
stopifnot(nrow(core_interface) == 77L,
          all(abs(core_interface$Difference - core_interface$Percent_difference) < 1e-10),
          identical(core_interface$Reliable_signal,
                    pmax(core_interface$Core_percent, core_interface$Interface_percent) >= 5))

fine <- checkpoint$fine_neighbor_difference
fine$Difference <- with(fine, Neighbor_percent_positive - Neighbor_percent_negative)
stopifnot(nrow(fine) == 120L, length(unique(fine$Analysis)) == 8L,
          all(table(fine$Analysis) == 15L),
          isTRUE(all.equal(fine$Difference, checkpoint$fine_neighbor_difference$Difference,
                           tolerance = 1e-10)))
basal <- fine[fine$Analysis == "Basal core SCD", ]
stopifnot(round(basal$Difference[basal$Neighbor_celltype == "Basal epithelial"], 1L) == -6.9)

dir.create("results", showWarnings = FALSE)
outputs <- list(
  figure1b_atlas_counts = atlas, figure2c_epithelial_niche_fractions = checkpoint$epithelial_niche_df,
  figure3b_c_core_interface_comparisons = metabolic_environment_difference,
  figure3d_block_bootstrap = spatial_bootstrap_results,
  figure3d_robust_major_effects = robust_major_results,
  figure4c_neighbor_composition_difference = fine
)
for (name in names(outputs)) {
  utils::write.csv(outputs[[name]], file.path("results", paste0(name, ".csv")), row.names = FALSE)
}
message("Verified Figure 1B, Figure 2C, Figure 3B-D and Figure 4C checkpoint results.")
