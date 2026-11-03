# Reproduce Figure 3: RNA-seq counts versus RMA-normalized microarray intensity.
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
  stop("Figure 3 requires five 3 pM RNA-seq lanes for each tissue.")
}

rna_expression <- data.frame(
  gene = counts$EnsemblGeneID,
  rna_kidney_mean = rowMeans(counts[, kidney_lanes, drop = FALSE]),
  rna_liver_mean = rowMeans(counts[, liver_lanes, drop = FALSE]),
  stringsAsFactors = FALSE
)

matched_probes <- match(mapping[["Affy Probe Set"]], rownames(microarray))
matched_genes <- match(mapping$EnsemblGeneID, rna_expression$gene)

shared_expression <- data.frame(
  gene = mapping$EnsemblGeneID,
  probe_set = mapping[["Affy Probe Set"]],
  rna_kidney_mean = rna_expression$rna_kidney_mean[matched_genes],
  rna_liver_mean = rna_expression$rna_liver_mean[matched_genes],
  microarray_kidney_mean = rowMeans(microarray[matched_probes, 1:3, drop = FALSE]),
  microarray_liver_mean = rowMeans(microarray[matched_probes, 4:6, drop = FALSE]),
  stringsAsFactors = FALSE
)

plot_data <- rbind(
  data.frame(
    tissue = "Kidney: Array intensities vs sequencing counts",
    rna_log2_count = log2(shared_expression$rna_kidney_mean + 1),
    microarray_intensity = shared_expression$microarray_kidney_mean
  ),
  data.frame(
    tissue = "Liver: Array intensities vs sequencing counts",
    rna_log2_count = log2(shared_expression$rna_liver_mean + 1),
    microarray_intensity = shared_expression$microarray_liver_mean
  )
)

correlations <- data.frame(
  tissue = c("Kidney", "Liver"),
  spearman_rho = c(
    cor(
      shared_expression$rna_kidney_mean,
      shared_expression$microarray_kidney_mean,
      method = "spearman"
    ),
    cor(
      shared_expression$rna_liver_mean,
      shared_expression$microarray_liver_mean,
      method = "spearman"
    )
  )
)

figure <- ggplot(plot_data, aes(rna_log2_count, microarray_intensity)) +
  geom_point(size = 0.25, alpha = 0.9) +
  facet_wrap(~tissue, nrow = 1) +
  coord_cartesian(xlim = c(0, 15), ylim = c(2.5, 15)) +
  labs(
    x = "Illumina (log2) counts",
    y = "Affymetrix intensities"
  ) +
  theme_classic(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8)
  )

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  shared_expression,
  "results/figure3_expression.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  correlations,
  "results/figure3_spearman_correlations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
ggsave("figures/figure3.png", figure, width = 6.5, height = 3.4, units = "in", dpi = 300)
