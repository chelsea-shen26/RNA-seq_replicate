# Reproduce Supplementary Figure 3: lane scatterplots and MA plots.

count_file <- "data/publisher/SupplementaryTable2.txt"
selected_lanes <- c("R1L1Kidney", "R2L2Kidney", "R1L4Liver", "R2L3Liver")

counts <- read.delim(count_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(selected_lanes %in% names(counts))) {
  stop("Supplementary Figure 3 requires the four selected RNA-seq lanes.")
}

count_matrix <- as.matrix(counts[, selected_lanes])
storage.mode(count_matrix) <- "numeric"
tested <- rowSums(count_matrix) > 0
log_count <- log2(count_matrix[tested, , drop = FALSE] + 1)

pair_summary <- do.call(rbind, lapply(combn(selected_lanes, 2, simplify = FALSE), function(pair) {
  data.frame(
    lane_1 = pair[1],
    lane_2 = pair[2],
    pearson_correlation = cor(log_count[, pair[1]], log_count[, pair[2]]),
    stringsAsFactors = FALSE
  )
}))

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  pair_summary,
  "results/supplementary_figure3_lane_correlations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

png("figures/supplementary_figure3.png", width = 2400, height = 2400, res = 300)
par(
  mfrow = c(4, 4),
  mar = c(1.6, 1.6, 0.8, 0.8),
  oma = c(1.5, 1.5, 1.5, 1.5),
  las = 1,
  cex.axis = 0.65
)

for (row in seq_along(selected_lanes)) {
  for (column in seq_along(selected_lanes)) {
    if (row == column) {
      plot.new()
      box()
      text(0.5, 0.5, selected_lanes[row], cex = 0.9)
    } else if (row > column) {
      plot(
        log_count[, column], log_count[, row],
        pch = ".",
        xlim = c(0, 16), ylim = c(0, 16),
        xlab = "", ylab = "", axes = FALSE
      )
      axis(1, at = c(0, 5, 10, 15), labels = row == length(selected_lanes))
      axis(2, at = c(0, 5, 10, 15), labels = column == 1)
      box()
    } else {
      average <- (log_count[, column] + log_count[, row]) / 2
      difference <- log_count[, row] - log_count[, column]
      plot(
        average, difference,
        pch = ".",
        xlim = c(0, 16), ylim = c(-6, 6),
        xlab = "", ylab = "", axes = FALSE
      )
      abline(h = 0, lty = 2, col = "grey50")
      axis(3, at = c(0, 5, 10, 15), labels = row == 1)
      axis(4, at = c(-5, 0, 5), labels = column == length(selected_lanes))
      box()
    }
  }
}
dev.off()
