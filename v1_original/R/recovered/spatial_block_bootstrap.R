# xenium_console_history_latest(1).Rhistory, lines 19-166
spatial_bootstrap_one <- function(
population_name,
gene_name,
n_boot = 1000
) {
current_data <- bootstrap_cell_data[
bootstrap_cell_data$Population == population_name,
]
block_indices <- split(
seq_len(nrow(current_data)),
current_data$Spatial_block
)
observed_core <- mean(
current_data[
current_data$Environment == "Epithelial core",
gene_name
] > 0
) * 100
observed_interface <- mean(
current_data[
current_data$Environment == "Interface-related",
gene_name
] > 0
) * 100
observed_difference <-
observed_interface - observed_core
bootstrap_differences <- replicate(
n_boot,
{
sampled_blocks <- sample(
seq_along(block_indices),
size = length(block_indices),
replace = TRUE
)
sampled_indices <- unlist(
block_indices[sampled_blocks],
use.names = FALSE
)
sampled_data <- current_data[
sampled_indices,
]
sampled_core <- sampled_data[
sampled_data$Environment == "Epithelial core",
gene_name
]
sampled_interface <- sampled_data[
sampled_data$Environment == "Interface-related",
gene_name
]
if (
length(sampled_core) == 0 ||
length(sampled_interface) == 0
) {
return(NA_real_)
}
mean(sampled_interface > 0) * 100 -
mean(sampled_core > 0) * 100
}
)
confidence_interval <- stats::quantile(
bootstrap_differences,
probs = c(0.025, 0.975),
na.rm = TRUE
)
data.frame(
Population = population_name,
Gene = gene_name,
Core_percent = observed_core,
Interface_percent = observed_interface,
Difference = observed_difference,
CI_low = confidence_interval[1],
CI_high = confidence_interval[2],
Bootstrap_iterations =
sum(!is.na(bootstrap_differences)),
stringsAsFactors = FALSE
)
}
set.seed(123)
spatial_bootstrap_results <- do.call(
rbind,
lapply(
epithelial_types,
function(current_population) {
message(
"Running: ",
current_population
)
do.call(
rbind,
lapply(
metabolism_genes,
function(current_gene) {
spatial_bootstrap_one(
population_name =
current_population,
gene_name =
current_gene,
n_boot = 1000
)
}
)
)
}
)
)
rownames(spatial_bootstrap_results) <- NULL
dim(
spatial_bootstrap_results
)
head(
spatial_bootstrap_results,
12
)
bootstrap_comparison <- merge(
spatial_bootstrap_results,
metabolic_environment_difference[
,
c(
"Population",
"Gene",
"Percent_difference"
)
],
by = c("Population", "Gene")
)
max(
abs(
bootstrap_comparison$Difference -
bootstrap_comparison$Percent_difference
)
)
spatial_bootstrap_results$Robust <- with(
spatial_bootstrap_results,
CI_low > 0 | CI_high < 0
)
table(
spatial_bootstrap_results$Robust
)
robust_major_results <- spatial_bootstrap_results[
spatial_bootstrap_results$Robust &
abs(spatial_bootstrap_results$Difference) >= 3,
]
robust_major_results <- robust_major_results[
order(
abs(robust_major_results$Difference),
decreasing = TRUE
),
]
