# Reproduce Supplementary Figure 5: all different-concentration lane-pair QQ plots.
library(ggplot2)

count_file <- "data/publisher/SupplementaryTable2.txt"
design_file <- "data/processed/rna_lane_design.tsv"

counts <- read.delim(count_file, check.names = FALSE, stringsAsFactors = FALSE)
lane_design <- read.delim(design_file, stringsAsFactors = FALSE)

different_concentration_pairs <- function(tissue) {
  lanes_3pM <- lane_design$lane[
    lane_design$tissue == tissue & lane_design$concentration_pM == 3
  ]
  lanes_1_5pM <- lane_design$lane[
    lane_design$tissue == tissue & lane_design$concentration_pM == 1.5
  ]

  expand.grid(
    lane_1 = lanes_3pM,
    lane_2 = lanes_1_5pM,
    stringsAsFactors = FALSE
  ) |>
    transform(tissue = tissue, concentration_1_pM = 3, concentration_2_pM = 1.5)
}

pair_design <- rbind(
  different_concentration_pairs("liver"),
  different_concentration_pairs("kidney")
)
if (!all(table(pair_design$tissue) == c(kidney = 10, liver = 10))) {
  stop("Supplementary Figure 5 requires 10 different-concentration comparisons per tissue.")
}

pair_design$panel_label <- paste0(
  ifelse(pair_design$tissue == "liver", "Liv", "Kid"),
  sub("Kidney|Liver", "", pair_design$lane_1),
  sub("Kidney|Liver", "", pair_design$lane_2)
)
pair_design$panel_label <- factor(pair_design$panel_label, levels = pair_design$panel_label)

set.seed(42)
qq_panels <- list()
pair_summary <- list()
for (pair_number in seq_len(nrow(pair_design))) {
  lane_1 <- counts[[pair_design$lane_1[pair_number]]]
  lane_2 <- counts[[pair_design$lane_2[pair_number]]]
  tested <- lane_1 + lane_2 > 0
  total_1 <- sum(lane_1)
  total_2 <- sum(lane_2)
  gene_total <- lane_1[tested] + lane_2[tested]
  observed_1 <- lane_1[tested]

  mass <- dhyper(observed_1, total_1, total_2, gene_total)
  random_part <- runif(length(observed_1))
  lower_tail <- phyper(observed_1 - 1, total_1, total_2, gene_total) + random_part * mass
  upper_tail <- phyper(observed_1, total_1, total_2, gene_total, lower.tail = FALSE) + (1 - random_part) * mass
  p_value <- pmin(1, 2 * pmin(lower_tail, upper_tail))
  sorted_p_value <- sort(p_value)

  qq_panels[[pair_number]] <- data.frame(
    panel_label = pair_design$panel_label[pair_number],
    expected = -log(ppoints(length(sorted_p_value))),
    observed = -log(pmax(sorted_p_value, .Machine$double.xmin)),
    colour = ifelse(
      sorted_p_value < 0.005,
      "#2C2C8C",
      ifelse(sorted_p_value < 0.05, "#D55E00", "#000000")
    )
  )
  pair_summary[[pair_number]] <- cbind(
    pair_design[pair_number, c("tissue", "concentration_1_pM", "concentration_2_pM", "lane_1", "lane_2")],
    tested_genes = length(p_value),
    p_value_less_than_0.05 = sum(p_value < 0.05),
    p_value_less_than_0.005 = sum(p_value < 0.005)
  )
}

qq_panels <- do.call(rbind, qq_panels)
pair_summary <- do.call(rbind, pair_summary)

figure <- ggplot(qq_panels, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.25) +
  geom_point(aes(colour = colour), size = 0.18, show.legend = FALSE) +
  scale_colour_identity() +
  coord_cartesian(xlim = c(0, 11), ylim = c(0, 31), expand = FALSE) +
  facet_wrap(~panel_label, nrow = 2, axes = "all", axis.labels = "all") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 7) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 4.5, face = "bold"),
    axis.text = element_text(size = 4),
    axis.ticks = element_line(linewidth = 0.25),
    axis.line = element_line(linewidth = 0.25),
    panel.spacing = grid::unit(0.08, "lines"),
    plot.margin = margin(12, 12, 12, 12)
  )

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  pair_summary,
  "results/supplementary_figure5_pair_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
ggsave(
  "figures/supplementary_figure5.png",
  figure,
  width = 8.5,
  height = 11,
  units = "in",
  dpi = 300
)
