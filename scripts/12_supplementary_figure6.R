# Reproduce Supplementary Figure 6: liver goodness-of-fit QQ plots at two scales.
library(ggplot2)

count_file <- "data/publisher/SupplementaryTable2.txt"
design_file <- "data/processed/rna_lane_design.tsv"

counts <- read.delim(count_file, check.names = FALSE, stringsAsFactors = FALSE)
lane_design <- read.delim(design_file, stringsAsFactors = FALSE)

liver_lanes <- lane_design$lane[
  lane_design$tissue == "liver" & lane_design$concentration_pM == 3
]
if (length(liver_lanes) != 5 || !all(liver_lanes %in% names(counts))) {
  stop("Supplementary Figure 6 requires five 3 pM liver lanes.")
}

lane_counts <- as.matrix(counts[, liver_lanes, drop = FALSE])
storage.mode(lane_counts) <- "numeric"
lane_totals <- colSums(lane_counts)
gene_totals <- rowSums(lane_counts)
tested <- gene_totals > 0
observed <- lane_counts[tested, , drop = FALSE]
expected <- outer(gene_totals[tested], lane_totals / sum(lane_totals))

# Counts are compared across five lanes, so the goodness-of-fit statistic has
# four degrees of freedom under the Poisson model used in the paper.
gof_statistic <- rowSums((observed - expected)^2 / expected)
gof_p_value <- pchisq(gof_statistic, df = 4, lower.tail = FALSE)
gof_results <- data.frame(
  gene = counts$EnsemblGeneID[tested],
  goodness_of_fit_statistic = gof_statistic,
  p_value = gof_p_value,
  stringsAsFactors = FALSE
)

sorted_statistic <- sort(gof_statistic)
sorted_p_value <- pchisq(sorted_statistic, df = 4, lower.tail = FALSE)
qq_data <- data.frame(
  expected = qchisq(ppoints(length(sorted_statistic)), df = 4),
  observed = sorted_statistic,
  colour = ifelse(
    sorted_p_value < 0.005,
    "#0000FF",
    ifelse(sorted_p_value < 0.05, "#FF0000", "#000000")
  )
)

base_plot <- ggplot(qq_data, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.35) +
  geom_point(aes(colour = colour), size = 0.55, show.legend = FALSE) +
  scale_colour_identity() +
  labs(
    x = "Quantiles from Chi-squared distribution with four degrees of freedom",
    y = "Goodness of fit statistic"
  ) +
  theme_classic(base_size = 8) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 9),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4)
  )

figure_a <- base_plot +
  coord_cartesian(xlim = c(0, 28), ylim = c(-1, 270), expand = FALSE) +
  labs(title = "(a) Liver: Chi-squared goodness of fit plot")

figure_b <- base_plot +
  coord_cartesian(xlim = c(0, 28), ylim = c(-1, 31), expand = FALSE) +
  labs(title = "(b) Liver: Zoomed Chi-squared goodness of fit plot")

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  gof_results,
  "results/supplementary_figure6_goodness_of_fit.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

png("figures/supplementary_figure6.png", width = 2550, height = 1650, res = 300)
grid::grid.newpage()
layout <- grid::grid.layout(nrow = 1, ncol = 2)
grid::pushViewport(grid::viewport(layout = layout))
print(figure_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(figure_b, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
grid::popViewport()
dev.off()
