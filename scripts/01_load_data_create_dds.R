# ============================================================
# 01_load_data_create_dds.R
# Purpose:
#   - Load GEO raw counts matrix
#   - Load sample metadata
#   - Create DESeq2 dataset object (dds)
#
# Outputs (created in environment):
#   - results folder in the working directory
#   - data     (count matrix)
#   - metadata (metadata)
#   - dds      (DESeqDataSet)
# ============================================================


# ---- Sources ----
# Data source: https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE162698
#   - Series RNA-seq raw counts matrix: GSE162698_raw_counts_GRCh38.p13_NCBI.tsv.gz
# Metadata source: Built by the author (Sergey Dadoyan), see the README file for details


# ---- Libraries ----
library(DESeq2)
library(dplyr)
library(readr)
library(tibble)

# ---- Creating results folder ----

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ---- Load counts matrix ----
data <- read_tsv("data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv") %>%
  mutate(GeneID = as.character(GeneID)) %>%
  column_to_rownames("GeneID")


# ---- Load sample metadata ----
metadata <- read.csv("data/GSE162698_metadata.csv") %>%
  column_to_rownames("Sample")


# ---- Validate alignment between metadata and count matrix ----
stopifnot(
  identical(rownames(metadata), colnames(data)),
  !anyDuplicated(rownames(metadata)),
  !anyDuplicated(rownames(data))
)


# ---- Create DESeq2 object ----
metadata$Donor <- factor(metadata$Donor)
metadata$Polarization <- relevel(
  factor(metadata$Polarization),
  ref = "M0"
)

sample_table <- with(
  metadata,
  table(Donor, Polarization)
)

print(sample_table)

stopifnot(
  !anyNA(metadata$Donor),
  !anyNA(metadata$Polarization),
  nrow(sample_table) == 3L,
  ncol(sample_table) == 5L,
  "M1" %in% colnames(sample_table),
  all(sample_table == 1L)
)

dds <- DESeqDataSetFromMatrix(
  countData = data,
  colData = metadata,
  design = ~ Donor + Polarization
)

