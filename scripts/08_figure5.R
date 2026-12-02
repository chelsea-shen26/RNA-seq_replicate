# Reproduce Figure 5: overlap of RNA-seq and microarray differential-expression calls.
library(limma)
library(ggplot2)
source("scripts/helpers/historical_qvalue.R")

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
  stop("Figure 5 requires five 3 pM RNA-seq lanes for each tissue.")
}

# RNA-seq differential-expression test: liver versus kidney, adjusted for
# the total number of reads in each tissue's five lanes.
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
rna_detected <- total_counts > 0
rna_q_value <- rep(NA_real_, nrow(counts))
rna_q_value[rna_detected] <- historical_qvalue(rna_p_value[rna_detected])
rna_de_genes <- counts$EnsemblGeneID[which(rna_q_value < 0.001)]

# Microarray differential-expression test: limma on the 17,708 probes that
# Supplementary Table 3 maps one-to-one to Ensembl genes.
matched_probes <- match(mapping[["Affy Probe Set"]], rownames(microarray))
mapped_microarray <- microarray[matched_probes, , drop = FALSE]
condition <- factor(
  c(rep("kidney", 3), rep("liver", 3)),
  levels = c("kidney", "liver")
)
microarray_design <- model.matrix(~condition)
microarray_fit <- eBayes(lmFit(mapped_microarray, microarray_design))
microarray_p_value <- microarray_fit$p.value[, "conditionliver"]
microarray_q_value <- historical_qvalue(microarray_p_value)
microarray_de_genes <- mapping$EnsemblGeneID[microarray_q_value < 0.001]

both_de_genes <- intersect(rna_de_genes, microarray_de_genes)
rna_only_genes <- setdiff(rna_de_genes, microarray_de_genes)
microarray_only_genes <- setdiff(microarray_de_genes, rna_de_genes)

gene_sets <- rbind(
  data.frame(gene = rna_only_genes, category = "RNA-seq only"),
  data.frame(gene = both_de_genes, category = "Both technologies"),
  data.frame(gene = microarray_only_genes, category = "Microarray only")
)
overlap <- data.frame(
  category = c("RNA-seq only", "Both technologies", "Microarray only"),
  genes = c(length(rna_only_genes), length(both_de_genes), length(microarray_only_genes))
)

circle_data <- function(x_center, y_center, radius, group) {
  angle <- seq(0, 2 * pi, length.out = 361)
  data.frame(
    x = x_center + radius * cos(angle),
    y = y_center + radius * sin(angle),
    group = group
  )
}

left_circle <- circle_data(0.43, 0.5, 0.31, "RNA-seq")
right_circle <- circle_data(0.67, 0.5, 0.31, "Microarray")

figure <- ggplot() +
  geom_polygon(
    data = left_circle,
    aes(x, y, group = group),
    fill = "#E8897C",
    alpha = 0.75,
    colour = NA
  ) +
  geom_polygon(
    data = right_circle,
    aes(x, y, group = group),
    fill = "#8C96D8",
    alpha = 0.75,
    colour = NA
  ) +
  annotate(
    "text",
    x = 0.29,
    y = 0.52,
    label = paste0("Sequencing\n", format(length(rna_only_genes), big.mark = ",")),
    size = 3.5
  ) +
  annotate(
    "text",
    x = 0.55,
    y = 0.52,
    label = paste0("Both technologies\n", format(length(both_de_genes), big.mark = ",")),
    size = 3.5
  ) +
  annotate(
    "text",
    x = 0.82,
    y = 0.52,
    label = paste0("Array\n", format(length(microarray_only_genes), big.mark = ",")),
    size = 3.5
  ) +
  coord_fixed(xlim = c(0.05, 1.05), ylim = c(0.1, 0.9), expand = FALSE) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )

# Check the historical q-value calls against the authors' published q-values
# (Supplementary Table 3). RNA-seq q-values are computed over all detected
# genes and then counted among the mapped genes, as the authors' table does.
mapped_rna_q_value <- rna_q_value[match(mapping$EnsemblGeneID, counts$EnsemblGeneID)]
figure5_checks <- data.frame(
  check = c(
    "RNA-seq calls among mapped genes (q < 0.001)",
    "Microarray calls (q < 0.001)"
  ),
  this_replication = c(
    sum(mapped_rna_q_value < 0.001, na.rm = TRUE),
    sum(microarray_q_value < 0.001)
  ),
  authors_supplementary_table3 = c(
    sum(mapping[["Illumina qvalue"]] < 0.001, na.rm = TRUE),
    sum(mapping[["Affy qvalue"]] < 0.001)
  )
)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  overlap,
  "results/figure5_overlap.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  gene_sets,
  "results/figure5_gene_sets.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  figure5_checks,
  "results/figure5_checks.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
ggsave("figures/figure5.png", figure, width = 5, height = 3.8, units = "in", dpi = 300)
