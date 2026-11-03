# Reproduce Supplementary Figure 8: within-tissue microarray MA plots.

expression_file <- "results/microarray_rma_expression.rds"
design_file <- "data/processed/microarray_sample_design.tsv"

rma_expression <- readRDS(expression_file)
sample_design <- read.delim(design_file, stringsAsFactors = FALSE)
if (!identical(colnames(rma_expression), sample_design$sample)) {
  stop("RMA expression columns do not match the microarray sample design.")
}

within_tissue_pairs <- function(tissue) {
  samples <- sample_design$sample[sample_design$tissue == tissue]
  pair_indices <- combn(seq_along(samples), 2)
  data.frame(
    tissue = tissue,
    sample_1 = samples[pair_indices[1, ]],
    sample_2 = samples[pair_indices[2, ]],
    label = paste0(tools::toTitleCase(tissue), pair_indices[1, ], " vs ", tools::toTitleCase(tissue), pair_indices[2, ]),
    stringsAsFactors = FALSE
  )
}

pair_design <- rbind(within_tissue_pairs("kidney"), within_tissue_pairs("liver"))
pair_summary <- do.call(rbind, lapply(seq_len(nrow(pair_design)), function(pair_number) {
  sample_1 <- pair_design$sample_1[pair_number]
  sample_2 <- pair_design$sample_2[pair_number]
  difference <- rma_expression[, sample_1] - rma_expression[, sample_2]
  data.frame(
    pair_design[pair_number, ],
    median_absolute_difference = median(abs(difference)),
    pearson_correlation = cor(rma_expression[, sample_1], rma_expression[, sample_2]),
    stringsAsFactors = FALSE
  )
}))

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  pair_summary,
  "results/supplementary_figure8_pair_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

png("figures/supplementary_figure8.png", width = 2400, height = 2400, res = 300)
par(
  mfrow = c(2, 3),
  mar = c(4.8, 4.2, 2.2, 0.8),
  las = 1,
  cex.axis = 0.75,
  cex.lab = 0.65
)
for (pair_number in seq_len(nrow(pair_design))) {
  sample_1 <- pair_design$sample_1[pair_number]
  sample_2 <- pair_design$sample_2[pair_number]
  average <- (rma_expression[, sample_1] + rma_expression[, sample_2]) / 2
  difference <- rma_expression[, sample_1] - rma_expression[, sample_2]
  tissue_label <- tools::toTitleCase(pair_design$tissue[pair_number])
  first_replicate <- sample_design$replicate[match(sample_1, sample_design$sample)]
  second_replicate <- sample_design$replicate[match(sample_2, sample_design$sample)]

  plot(
    average, difference,
    pch = ".",
    xlim = c(1, 15), ylim = c(-2.2, 2.2),
    xlab = paste0("0.5(log2(", tissue_label, first_replicate, "*", tissue_label, second_replicate, "))"),
    ylab = paste0("log2(", tissue_label, first_replicate, "/", tissue_label, second_replicate, ")"),
    main = pair_design$label[pair_number],
    font.main = 2,
    cex.main = 0.9
  )
  abline(h = seq(-2, 2, by = 0.5), lty = 3, col = "grey40")
  box()
}
dev.off()
