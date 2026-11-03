# Reproduce Figure 2C/D: goodness-of-fit across five 3 pM kidney lanes.
library(ggplot2)

count_file <- "data/publisher/SupplementaryTable2.txt"
design_file <- "data/processed/rna_lane_design.tsv"

counts <- read.delim(
  count_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
lane_design <- read.delim(design_file, stringsAsFactors = FALSE)

kidney_lanes <- lane_design$lane[
  lane_design$tissue == "kidney" & lane_design$concentration_pM == 3
]
if (
  length(kidney_lanes) != 5 ||
    !all(kidney_lanes %in% names(counts))
) {
  stop("Figure 2C/D requires five 3 pM kidney lanes present in both input files.")
}

lane_counts <- as.matrix(counts[, kidney_lanes, drop = FALSE])
storage.mode(lane_counts) <- "numeric"

# Under the Poisson model with no lane effect, each gene's total count is
# divided across lanes in proportion to their library sizes.
lane_totals <- colSums(lane_counts)
gene_totals <- rowSums(lane_counts)
tested <- gene_totals > 0
observed <- lane_counts[tested, , drop = FALSE]
expected <- outer(gene_totals[tested], lane_totals / sum(lane_totals))

# Pearson's goodness-of-fit statistic has four degrees of freedom because
# counts are compared across five lanes.
gof_statistic <- rowSums((observed - expected)^2 / expected)
gof_p_value <- pchisq(gof_statistic, df = 4, lower.tail = FALSE)

gof_results <- data.frame(
  gene = counts$EnsemblGeneID[tested],
  goodness_of_fit_statistic = gof_statistic,
  p_value = gof_p_value,
  stringsAsFactors = FALSE
)

sorted_statistic <- sort(gof_results$goodness_of_fit_statistic)
sorted_p_value <- pchisq(sorted_statistic, df = 4, lower.tail = FALSE)
qq_data <- data.frame(
  expected = qchisq(ppoints(length(sorted_statistic)), df = 4),
  observed = sorted_statistic
)
qq_data$colour <- ifelse(
  sorted_p_value < 0.005,
  "#2C2C8C",
  ifelse(sorted_p_value < 0.05, "#D55E00", "#000000")
)

base_plot <- ggplot(qq_data, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.35) +
  geom_point(aes(colour = colour), size = 0.55, show.legend = FALSE) +
  scale_colour_identity() +
  labs(
    x = "Chi-squared quantiles (df = 4)",
    y = "Goodness of fit statistic"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4)
  )

figure_2c <- base_plot +
  coord_cartesian(xlim = c(0, 28), ylim = c(0, 410), expand = FALSE) +
  labs(title = "C  Multiple lanes, same concentration")

figure_2d <- base_plot +
  coord_cartesian(xlim = c(0, 28), ylim = c(0, 31), expand = FALSE) +
  labs(title = "D  Multiple lanes, same concentration (zoomed)")

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  gof_results,
  "results/figure2cd_goodness_of_fit.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
ggsave("figures/figure2c.png", figure_2c, width = 4, height = 4.2, units = "in", dpi = 300)
ggsave("figures/figure2d.png", figure_2d, width = 4, height = 4.2, units = "in", dpi = 300)
