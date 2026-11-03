# Preprocess the six GEO CEL files with RMA for later cross-platform analyses.
library(affy)
library(hgu133plus2cdf)

cel_files <- file.path(
  "data/geo",
  paste0("GSM2790", 60:65, ".CEL.gz")
)

# The tissue labels follow the sample descriptions in GEO accession GSE11045.
sample_design <- data.frame(
  sample = paste0("GSM2790", 60:65),
  tissue = c("kidney", "kidney", "kidney", "liver", "liver", "liver"),
  replicate = c(1, 2, 3, 1, 2, 3),
  stringsAsFactors = FALSE
)

raw_arrays <- ReadAffy(filenames = cel_files)
rma_arrays <- rma(raw_arrays)
rma_expression <- exprs(rma_arrays)
colnames(rma_expression) <- sample_design$sample

dir.create("data/processed", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
write.table(
  sample_design,
  "data/processed/microarray_sample_design.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
saveRDS(rma_expression, "results/microarray_rma_expression.rds")
write.table(
  data.frame(probe_set = rownames(rma_expression), rma_expression, check.names = FALSE),
  "results/microarray_rma_probe_expression.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
