# Reproduce Figure 4: liver-versus-kidney fold changes across platforms.
library(limma)
library(qvalue)
library(ggplot2)

count_file <- "data/publisher/SupplementaryTable2.txt"
design_file <- "data/processed/rna_lane_design.tsv"
mapping_file <- "data/publisher/SupplementaryTable3.txt"
microarray_file <- "results/microarray_rma_expression.rds"

counts <- read.delim(count_file, check.names = FALSE, stringsAsFactors = FALSE)
lane_design <- read.delim(design_file, stringsAsFactors = FALSE)
mapping <- read.delim(mapping_file, check.names = FALSE, stringsAsFactors = FALSE)
microarray <- readRDS(microarray_file)

kidney_lanes <- lane_design$lane[
  lane_design$tissue == "kidney" & lane_design$concentration_pM == 3
]
liver_lanes <- lane_design$lane[
  lane_design$tissue == "liver" & lane_design$concentration_pM == 3
]
if (length(kidney_lanes) != 5 || length(liver_lanes) != 5) {
  stop("Figure 4 requires five 3 pM RNA-seq lanes for each tissue.")
}

# RNA-seq: compare liver and kidney totals while accounting for each tissue's
# sequencing depth. The likelihood-ratio statistic has one degree of freedom.
kidney_counts <- rowSums(counts[, kidney_lanes, drop = FALSE])
liver_counts <- rowSums(counts[, liver_lanes, drop = FALSE])
total_counts <- kidney_counts + liver_counts
kidney_library_size <- sum(kidney_counts)
liver_library_size <- sum(liver_counts)
expected_kidney <- total_counts * kidney_library_size /
  (kidney_library_size + liver_library_size)
expected_liver <- total_counts * liver_library_size /
  (kidney_library_size + liver_library_size)

term_kidney <- ifelse(
  kidney_counts > 0,
  kidney_counts * log(kidney_counts / expected_kidney),
  0
)
term_liver <- ifelse(
  liver_counts > 0,
  liver_counts * log(liver_counts / expected_liver),
  0
)
rna_lrt <- pmax(0, 2 * (term_kidney + term_liver))
rna_p_value <- pchisq(rna_lrt, df = 1, lower.tail = FALSE)
detected <- total_counts > 0
rna_q_value <- rep(NA_real_, nrow(counts))
rna_q_value[detected] <- qvalue(rna_p_value[detected])$qvalues
rna_log2_fold_change <- log2(
  (liver_counts / liver_library_size) /
    (kidney_counts / kidney_library_size)
)

# Microarray: limma estimates the liver-minus-kidney log2 fold change across
# the six CEL files, RMA-normalized together.
condition <- factor(
  c(rep("kidney", 3), rep("liver", 3)),
  levels = c("kidney", "liver")
)
microarray_design <- model.matrix(~condition)
microarray_fit <- eBayes(lmFit(microarray, microarray_design))
microarray_log2_fold_change <- microarray_fit$coefficients[, "conditionliver"]
microarray_p_value <- microarray_fit$p.value[, "conditionliver"]
microarray_q_value <- qvalue(microarray_p_value)$qvalues

matched_genes <- match(mapping$EnsemblGeneID, counts$EnsemblGeneID)
matched_probes <- match(mapping[["Affy Probe Set"]], rownames(microarray))

fold_changes <- data.frame(
  gene = mapping$EnsemblGeneID,
  probe_set = mapping[["Affy Probe Set"]],
  rna_kidney_mean = kidney_counts[matched_genes] / length(kidney_lanes),
  rna_liver_mean = liver_counts[matched_genes] / length(liver_lanes),
  rna_log2_fold_change = rna_log2_fold_change[matched_genes],
  rna_p_value = rna_p_value[matched_genes],
  rna_q_value = rna_q_value[matched_genes],
  microarray_log2_fold_change = microarray_log2_fold_change[matched_probes],
  microarray_p_value = microarray_p_value[matched_probes],
  microarray_q_value = microarray_q_value[matched_probes],
  stringsAsFactors = FALSE
)

# Figure 4 shows genes detected in both tissues. Red marks RNA-seq discoveries
# with mean counts above 250 in both tissues; green marks other RNA-seq discoveries.
plot_data <- fold_changes[
  fold_changes$rna_kidney_mean > 0 & fold_changes$rna_liver_mean > 0,
]
plot_data$category <- "Not called differentially expressed"
is_rna_de <- plot_data$rna_q_value < 0.001
high_count <- plot_data$rna_kidney_mean > 250 & plot_data$rna_liver_mean > 250
plot_data$category[is_rna_de & high_count] <- "RNA-seq DE, >250 counts"
plot_data$category[is_rna_de & !high_count] <- "RNA-seq DE, <=250 counts"
plot_data$category <- factor(
  plot_data$category,
  levels = c(
    "Not called differentially expressed",
    "RNA-seq DE, <=250 counts",
    "RNA-seq DE, >250 counts"
  )
)

fold_change_correlation <- data.frame(
  shared_genes = nrow(plot_data),
  spearman_rho = cor(
    plot_data$microarray_log2_fold_change,
    plot_data$rna_log2_fold_change,
    method = "spearman"
  )
)

figure <- ggplot(
  plot_data,
  aes(microarray_log2_fold_change, rna_log2_fold_change, colour = category)
) +
  geom_point(size = 0.3) +
  scale_colour_manual(
    values = c(
      "Not called differentially expressed" = "black",
      "RNA-seq DE, <=250 counts" = "#6FAD43",
      "RNA-seq DE, >250 counts" = "#CC4125"
    )
  ) +
  scale_x_continuous(breaks = c(-5, 0, 5)) +
  scale_y_continuous(breaks = c(-10, -5, 0, 5)) +
  coord_cartesian(xlim = c(-8.5, 8), ylim = c(-10, 9)) +
  labs(
    title = "Comparing fold changes",
    x = "Affymetrix",
    y = "Illumina sequencing",
    colour = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey55", linetype = "dotted", linewidth = 0.3),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
  )

# Check against the authors' published array fold changes (Supplementary Table 3).
figure4_checks <- data.frame(
  check = "Max |limma log2 fold change - authors' Affymetrix log2 fold change|",
  value = max(abs(
    fold_changes$microarray_log2_fold_change -
      mapping[["Affy log2 fold change (liver/kidney)"]]
  ))
)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  fold_changes,
  "results/figure4_fold_changes.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  fold_change_correlation,
  "results/figure4_spearman_correlation.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  figure4_checks,
  "results/figure4_checks.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
ggsave("figures/figure4.png", figure, width = 4.3, height = 4.3, units = "in", dpi = 300)
