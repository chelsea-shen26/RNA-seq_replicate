# Replication of Marioni et al. (2008)

## Repository contents

- `data/publisher/`: Supplementary Table 2 (14-lane RNA-seq count matrix),
  Supplementary Table 3 (matched cross-platform summaries), and the
  supplementary PDF.
- `data/geo/`: six GEO CEL files—three kidney and three liver microarray
  replicates.
- `data/gilad/`: lane metadata from Supplementary Table 1 and
  `lane_designations.xls`.
- `data/processed/`: analysis-derived lane and microarray sample-design tables.
- `scripts/`: numbered R scripts that reproduce each analysis.
- `results/`: numerical outputs and full result tables.
- `figures/`: recreated main and supplementary figures.

## Run the analysis

The analysis was run with R 4.4.0.

Install the required packages once:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
install.packages("ggplot2")
BiocManager::install(c("affy", "hgu133plus2cdf", "limma", "qvalue"))
```

Then open R, set the working directory to the downloaded repository, and run
the scripts in this order:

```r
setwd("path/to/marioni_replicate")

scripts <- c(
  "scripts/01_prepare_rnaseq.R",
  "scripts/05_prepare_microarray.R",
  "scripts/02_figure2a.R",
  "scripts/03_figure2b.R",
  "scripts/04_figure2cd.R",
  "scripts/06_figure3.R",
  "scripts/07_figure4.R",
  "scripts/08_figure5.R",
  "scripts/09_table1.R",
  "scripts/10_supplementary_figure4.R",
  "scripts/11_supplementary_figure5.R",
  "scripts/12_supplementary_figure6.R",
  "scripts/13_supplementary_figure3.R",
  "scripts/14_supplementary_figure8.R"
)
invisible(lapply(scripts, source))
```
The scripts recreate the derived files in `data/processed/`, numerical outputs in `results/`, and figures in `figures/` from retained processed inputs; raw FASTQ files, alignment outputs, and original junction-level data are outside this replication’s scope.

## Reference

Marioni, J. C., Mason, C. E., Mane, S. M., Stephens, M., & Gilad, Y. (2008).
RNA-seq: An assessment of technical reproducibility and comparison with gene
expression arrays. *Genome Research, 18*(9), 1509–1517.
https://doi.org/10.1101/gr.079558.108
