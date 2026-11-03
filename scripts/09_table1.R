# Reproduce Table 1: sequencing depth and differential-expression detection.
library(limma)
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
  stop("Table 1 requires five 3 pM RNA-seq lanes for each tissue.")
}

rna_test <- function(selected_kidney, selected_liver, tested_genes) {
  kidney_counts <- rowSums(counts[, selected_kidney, drop = FALSE])
  liver_counts <- rowSums(counts[, selected_liver, drop = FALSE])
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
  statistic <- pmax(0, 2 * (term_kidney + term_liver))
  p_value <- pchisq(statistic, df = 1, lower.tail = FALSE)
  q_value <- rep(NA_real_, nrow(counts))
  q_value[tested_genes] <- historical_qvalue(p_value[tested_genes])

  list(
    q_value = q_value,
    log2_fold_change = log2(
      (liver_counts / liver_library_size) /
        (kidney_counts / kidney_library_size)
    )
  )
}

# The full ten-lane detected-gene universe remains fixed for every depth.
# This makes the five Table 1 rows comparable to each other.
full_detected <- rowSums(counts[, c(kidney_lanes, liver_lanes), drop = FALSE]) > 0
full_result <- rna_test(kidney_lanes, liver_lanes, full_detected)

matched_genes <- match(mapping$EnsemblGeneID, counts$EnsemblGeneID)
matched_probes <- match(mapping[["Affy Probe Set"]], rownames(microarray))
mapped_microarray <- microarray[matched_probes, , drop = FALSE]
condition <- factor(
  c(rep("kidney", 3), rep("liver", 3)),
  levels = c("kidney", "liver")
)
microarray_fit <- eBayes(lmFit(mapped_microarray, model.matrix(~condition)))
microarray_log2_fold_change <- microarray_fit$coefficients[, "conditionliver"]
microarray_q_value <- historical_qvalue(microarray_fit$p.value[, "conditionliver"])

combination_results <- list()
result_number <- 1
for (lanes_per_tissue in 1:5) {
  kidney_combinations <- combn(kidney_lanes, lanes_per_tissue, simplify = FALSE)
  liver_combinations <- combn(liver_lanes, lanes_per_tissue, simplify = FALSE)

  for (selected_kidney in kidney_combinations) {
    for (selected_liver in liver_combinations) {
      result <- rna_test(selected_kidney, selected_liver, full_detected)
      mapped_q_value <- result$q_value[matched_genes]
      valid_fold_change <-
        is.finite(full_result$log2_fold_change[matched_genes]) &
        !is.na(result$log2_fold_change[matched_genes])

      combination_results[[result_number]] <- data.frame(
        lanes_per_tissue = lanes_per_tissue,
        kidney_lanes = paste(selected_kidney, collapse = ","),
        liver_lanes = paste(selected_liver, collapse = ","),
        rna_de_genes = sum(result$q_value < 0.001, na.rm = TRUE),
        overlap_with_array = sum(
          mapped_q_value < 0.001 & microarray_q_value < 0.001,
          na.rm = TRUE
        ),
        fold_change_spearman = cor(
          result$log2_fold_change[matched_genes][valid_fold_change],
          microarray_log2_fold_change[valid_fold_change],
          method = "spearman"
        ),
        stringsAsFactors = FALSE
      )
      result_number <- result_number + 1
    }
  }
}

combination_results <- do.call(rbind, combination_results)
summary_rows <- lapply(
  split(combination_results, combination_results$lanes_per_tissue),
  function(rows) {
    data.frame(
      lanes_per_tissue = rows$lanes_per_tissue[1],
      combinations = nrow(rows),
      rna_de_genes = mean(rows$rna_de_genes),
      overlap_with_array = mean(rows$overlap_with_array),
      fold_change_spearman = mean(rows$fold_change_spearman),
      stringsAsFactors = FALSE
    )
  }
)
table1_replication <- do.call(rbind, summary_rows)
table1_replication$comparison <- c(
  "One vs. one",
  "Two vs. two",
  "Three vs. three",
  "Four vs. four",
  "Five vs. five"
)
table1_replication$paper_rna_de_genes <- c(5670, 7994, 9482, 10580, 11493)
table1_replication$paper_overlap_with_array <- c(4208, 5340, 5909, 6278, 6534)
table1_replication$paper_fold_change_spearman <- c(0.67, 0.70, 0.71, 0.72, 0.73)

# This is the compact, publication-style version of Table 1. The detailed
# averages remain available separately for checking the 251 combinations.
paper_number <- function(value) {
  if (value >= 10000) {
    format(value, big.mark = ",", scientific = FALSE, trim = TRUE)
  } else {
    as.character(value)
  }
}

table1_display <- data.frame(
  `No. of lanes compared` = table1_replication$comparison,
  `Differentially expressed genes` = vapply(
    round(table1_replication$rna_de_genes),
    paper_number,
    character(1)
  ),
  `Overlap with genes called from the array` = round(table1_replication$overlap_with_array),
  `Correlation of fold changes between the sequence data and the array` = sprintf(
    "%.2f",
    table1_replication$fold_change_spearman
  ),
  check.names = FALSE
)

table1_markdown <- c(
  "# Table 1. Power to detect differentially expressed genes depends on the number of lanes used for each sample",
  "",
  "| No. of lanes compared | Differentially expressed genes | Overlap with genes called from the array | Correlation of fold changes between the sequence data and the array |",
  "| --- | ---: | ---: | ---: |",
  vapply(
    seq_len(nrow(table1_display)),
    function(row) paste0(
      "| ", table1_display[row, 1], " | ", table1_display[row, 2],
      " | ", table1_display[row, 3], " | ", table1_display[row, 4], " |"
    ),
    character(1)
  )
)

# Render the report version in the compact layout used by the original Table 1.
draw_table1 <- function(table_data, output_file) {
  png(output_file, width = 2100, height = 900, res = 300)
  grid::grid.newpage()

  text_style <- grid::gpar(fontfamily = "Helvetica", fontsize = 6)
  header_style <- grid::gpar(fontfamily = "Helvetica", fontsize = 5.5, fontface = "bold")
  title_style <- grid::gpar(fontfamily = "Helvetica", fontsize = 6.5, fontface = "bold")

  grid::grid.text("Table 1.", x = 0.04, y = 0.94, just = "left", gp = title_style)
  grid::grid.text(
    "Power to detect differentially expressed genes depends\non the number of lanes used for each sample",
    x = 0.18,
    y = 0.94,
    just = c("left", "top"),
    gp = title_style
  )

  x_positions <- c(0.04, 0.38, 0.60, 0.82)
  grid::grid.text(
    "No. of lanes\ncompared",
    x = x_positions[1],
    y = 0.66,
    just = c("left", "center"),
    gp = header_style
  )
  grid::grid.text(
    "Differentially\nexpressed\ngenes",
    x = x_positions[2],
    y = 0.66,
    just = "center",
    gp = header_style
  )
  grid::grid.text(
    "Overlap\nwith genes\ncalled from\nthe array",
    x = x_positions[3],
    y = 0.66,
    just = "center",
    gp = header_style
  )
  grid::grid.text(
    "Correlation of fold\nchanges between\nthe sequence data\nand the array",
    x = x_positions[4],
    y = 0.66,
    just = "center",
    gp = header_style
  )

  grid::grid.lines(
    x = grid::unit(c(0.04, 0.96), "npc"),
    y = grid::unit(0.54, "npc"),
    gp = grid::gpar(lwd = 0.8)
  )

  row_y <- seq(0.46, 0.14, length.out = nrow(table_data))
  for (row in seq_len(nrow(table_data))) {
    grid::grid.text(table_data[row, 1], x = x_positions[1], y = row_y[row], just = "left", gp = text_style)
    grid::grid.text(table_data[row, 2], x = x_positions[2], y = row_y[row], gp = text_style)
    grid::grid.text(table_data[row, 3], x = x_positions[3], y = row_y[row], gp = text_style)
    grid::grid.text(table_data[row, 4], x = x_positions[4], y = row_y[row], gp = text_style)
  }

  grid::grid.lines(
    x = grid::unit(c(0.04, 0.96), "npc"),
    y = grid::unit(0.04, "npc"),
    gp = grid::gpar(lwd = 0.8)
  )
  dev.off()
}

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write.table(
  combination_results,
  "results/table1_all_combinations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  table1_display,
  "results/table1.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
writeLines(table1_markdown, "results/table1.md")
draw_table1(table1_display, "figures/table1.png")
write.table(
  table1_replication,
  "results/table1_replication.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
