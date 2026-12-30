# ============================================================================
# 01 | Which samples came from the same donor?
#
# Inputs
#   data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv
#   data/GSE162698_metadata.csv
#
# Main objects in R
#   raw_counts and metadata contain the measurements and sample labels.
#   sample_table counts samples by donor and condition.
#   dds holds the counts and model design. gene_info holds one row per gene.
#
# Files written
#   None. This step creates the results/ directory.
# ============================================================================

library(DESeq2)
library(dplyr)
library(org.Hs.eg.db)
library(readr)
library(tibble)

# ---- Read the counts and sample labels ----

# Each donor contributed macrophages to all five conditions in GSE162698.
# M1 cells received LPS and interferon gamma. M0 cells received neither.
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698
dir.create("results", showWarnings = FALSE)

# Gene IDs are labels. Only the sample columns contain measurements.
raw_counts <- read_tsv(
  "data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv",
  col_types = cols(GeneID = col_character(), .default = col_double())
) %>%
  column_to_rownames("GeneID") %>%
  as.matrix()

metadata <- read.csv("data/GSE162698_metadata.csv") %>%
  column_to_rownames("Sample")

# ---- Check sample order and counts ----

# A swapped sample would attach the wrong condition to a column of counts.

stopifnot(
  identical(colnames(raw_counts), rownames(metadata)),
  !anyDuplicated(rownames(raw_counts)),
  all(grepl("^[0-9]+$", rownames(raw_counts))),
  all(is.finite(raw_counts)),
  all(raw_counts >= 0),
  all(raw_counts == floor(raw_counts))
)

# ---- Confirm one sample from each donor in each condition ----

conditions <- c("M0", "M1", "M2 (IL10)", "M2 (IL4)", "TAM-like")
metadata$Donor <- factor(metadata$Donor, levels = c("1", "2", "3"))
metadata$Polarization <- factor(metadata$Polarization, levels = conditions)

stopifnot(!anyNA(metadata$Donor), !anyNA(metadata$Polarization))

sample_table <- with(metadata, table(Donor, Polarization))
print(sample_table)

stopifnot(all(sample_table == 1L))

# ---- Set up the paired analysis ----

# Each donor contributed cells to all five conditions. Account for each
# donor's baseline expression when comparing conditions. M0 is the reference.
dds <- DESeqDataSetFromMatrix(
  countData = raw_counts,
  colData = metadata,
  design = ~ Donor + Polarization
)

# ---- Look up gene labels once for scripts 02, 03 and 04 ----

# An Entrez ID can have several annotations. Keep all distinct labels
# together so that joining them to the data never adds extra gene rows.
combine_labels <- function(values) {
  paste(unique(values[!is.na(values)]), collapse = ";")
}

gene_info <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = rownames(dds),
  keytype = "ENTREZID",
  columns = c("ENSEMBL", "SYMBOL", "GENENAME")
) %>%
  group_by(gene_id = ENTREZID) %>%
  summarise(
    ENSEMBL = combine_labels(ENSEMBL),
    SYMBOL = combine_labels(SYMBOL),
    GENENAME = combine_labels(GENENAME),
    .groups = "drop"
  ) %>%
  mutate(SYMBOL_clean = if_else(SYMBOL == "", gene_id, SYMBOL))

# gene_id is the key used for matching. SYMBOL_clean is a display label.

stopifnot(
  !anyDuplicated(gene_info$gene_id),
  setequal(gene_info$gene_id, rownames(dds))
)
