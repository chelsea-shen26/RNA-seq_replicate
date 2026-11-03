# Reproduce Figure 2B: a different-concentration comparison of two kidney lanes.
library(ggplot2)

count_file <- "data/publisher/SupplementaryTable2.txt"
design_file <- "data/processed/rna_lane_design.tsv"
selected_lanes <- c("R1L1Kidney", "R2L4Kidney")

counts <- read.delim(
  count_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
lane_design <- read.delim(design_file, stringsAsFactors = FALSE)

selected_design <- lane_design[match(selected_lanes, lane_design$lane), ]
if (
  anyNA(selected_design$lane) ||
    !all(selected_design$tissue == "kidney") ||
    !identical(sort(selected_design$concentration_pM), c(1.5, 3)) ||
    !all(selected_lanes %in% names(counts))
) {
  stop("Figure 2B requires one 3 pM and one 1.5 pM kidney lane present in both input files.")
}

lane_1 <- counts[[selected_lanes[1]]]
lane_2 <- counts[[selected_lanes[2]]]
tested <- lane_1 + lane_2 > 0

# Under no lane effect, a gene's lane-1 count follows a hypergeometric
# distribution conditional on its total count across the two lanes.
total_1 <- sum(lane_1)
total_2 <- sum(lane_2)
gene_total <- lane_1[tested] + lane_2[tested]
observed_1 <- lane_1[tested]

# Randomization makes the discrete one-sided hypergeometric P values uniform
# under the null. The seed makes this reconstruction repeatable.
set.seed(42)
mass <- dhyper(observed_1, total_1, total_2, gene_total)
random_part <- runif(length(observed_1))
lower_tail <- phyper(observed_1 - 1, total_1, total_2, gene_total) + random_part * mass
upper_tail <- phyper(observed_1, total_1, total_2, gene_total, lower.tail = FALSE) + (1 - random_part) * mass
two_sided_p <- pmin(1, 2 * pmin(lower_tail, upper_tail))

pvalues <- data.frame(
  gene = counts$EnsemblGeneID[tested],
  lane_1_count = observed_1,
  lane_2_count = lane_2[tested],
  p_value = two_sided_p,
  stringsAsFactors = FALSE
)

sorted_p <- sort(pvalues$p_value)
qq_data <- data.frame(
  expected = -log(ppoints(length(sorted_p))),
  observed = -log(pmax(sorted_p, .Machine$double.xmin))
)
qq_data$colour <- ifelse(
  sorted_p < 0.005,
  "#2C2C8C",
  ifelse(sorted_p < 0.05, "#D55E00", "#000000")
)

figure <- ggplot(qq_data, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.35) +
  geom_point(aes(colour = colour), size = 0.55, show.legend = FALSE) +
  scale_colour_identity() +
  # The paper displays this QQ plot on the 0–30 scale. Values above that
  # range remain in the TSV output but are outside the displayed panel.
  coord_cartesian(xlim = c(0, 11), ylim = c(0, 31), expand = FALSE) +
  labs(
    title = "B  Pair of lanes, different concentrations",
    x = "-log(Uniform quantiles)",
    y = "-log(p values)"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4)
  )

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(pvalues, "results/figure2b_hypergeometric_pvalues.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
ggsave("figures/figure2b.png", figure, width = 4, height = 4.2, units = "in", dpi = 300)
