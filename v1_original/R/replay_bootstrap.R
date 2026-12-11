# Reuse block totals while preserving the saved population, gene and draw order.
replay_block_bootstrap <- function(cells, populations, genes, iterations = 1000L) {
  set.seed(123)
  results <- lapply(populations, function(population) {
    data <- cells[cells$Population == population, ]
    by_block <- split(seq_len(nrow(data)), data$Spatial_block)
    # Match the archived Windows block order with underscores before digits.
    block_order <- order(gsub("_", " ", names(by_block), fixed = TRUE), method = "radix")
    by_block <- by_block[block_order]
    core <- data$Environment == "Epithelial core"
    interface <- data$Environment == "Interface-related"
    positive <- as.matrix(data[genes]) > 0
    stopifnot(all(core | interface), !anyNA(positive))
    n_blocks <- length(by_block)

    do.call(rbind, lapply(genes, function(gene) {
      positive_gene <- positive[, gene]
      counts <- t(vapply(by_block, function(i) {
        c(sum(core[i]), sum(interface[i]), sum(core[i] & positive_gene[i]),
          sum(interface[i] & positive_gene[i]))
      }, numeric(4L)))
      totals <- colSums(counts)
      core_pct <- 100 * (totals[3L] / totals[1L])
      interface_pct <- 100 * (totals[4L] / totals[2L])
      null <- vapply(seq_len(iterations), function(i) {
        draw <- sample(seq_len(n_blocks), size = n_blocks, replace = TRUE)
        sampled <- colSums(counts[draw, , drop = FALSE])
        if (any(sampled[1:2] == 0)) return(NA_real_)
        100 * (sampled[4L] / sampled[2L]) - 100 * (sampled[3L] / sampled[1L])
      }, numeric(1L))
      interval <- stats::quantile(null, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
      data.frame(Population = population, Gene = gene,
                 Core_percent = core_pct, Interface_percent = interface_pct,
                 Difference = interface_pct - core_pct,
                 CI_low = interval[1L], CI_high = interval[2L],
                 Bootstrap_iterations = sum(!is.na(null)),
                 Robust = interval[1L] > 0 | interval[2L] < 0)
    }))
  })
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  out
}
