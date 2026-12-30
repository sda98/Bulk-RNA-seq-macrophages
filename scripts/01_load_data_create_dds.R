# ============================================================================
# 01 | Which samples came from the same donor?
#
# Inputs
#   data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv
#   data/GSE162698_metadata.csv
#
# Main objects in R
#   raw_counts     Raw RNA-seq read counts for each gene and sample.
#   metadata       Donor and polarization condition for each sample.
#   sample_table   Number of samples per donor and polarization condition.
#   dds            DESeq2 dataset containing raw counts, sample information
#                  and the statistical model used for differential expression.
#   gene_info      Ensembl IDs, gene symbols and gene names for each Entrez ID.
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

# Read Entrez gene IDs as character strings and raw read counts
# as numeric values. Use Entrez IDs as row names.
raw_counts <- read_tsv(
  "data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv",
  col_types = cols(GeneID = col_character(), .default = col_double())
) %>%
  column_to_rownames("GeneID") %>%
  as.matrix()

metadata <- read.csv("data/GSE162698_metadata.csv") %>%
  column_to_rownames("Sample")

# ---- Check sample order and counts ----

# Verify that sample IDs in the count matrix and metadata match
# in both identity and order.
# Check that gene IDs are unique and read counts are non-negative integers.
stopifnot(
  identical(colnames(raw_counts), rownames(metadata)),
  !anyDuplicated(rownames(raw_counts)),
  all(grepl("^[0-9]+$", rownames(raw_counts))),
  all(is.finite(raw_counts)),
  all(raw_counts >= 0),
  all(raw_counts == floor(raw_counts))
)

# ---- Verify the distribution of samples across donors and conditions ----

# Each of the three donors should have exactly one sample for each
# of the five polarization conditions, giving 15 samples in total.
conditions <- c("M0", "M1", "M2 (IL10)", "M2 (IL4)", "TAM-like")
metadata$Donor <- factor(metadata$Donor, levels = c("1", "2", "3"))
metadata$Polarization <- factor(metadata$Polarization, levels = conditions)

stopifnot(!anyNA(metadata$Donor), !anyNA(metadata$Polarization))

sample_table <- with(metadata, table(Donor, Polarization))
print(sample_table)

stopifnot(all(sample_table == 1L))

# ---- Define the DESeq2 model for differential expression analysis ----

# Macrophages from each donor were exposed to all five conditions.
# Including Donor in the model accounts for differences in gene
# expression between individuals when comparing conditions.
#
# M0 is the reference condition. For each gene, the model estimates
# the log2 fold change in each of the other four conditions relative
# to M0 across the three donors.
dds <- DESeqDataSetFromMatrix(
  countData = raw_counts,
  colData = metadata,
  design = ~ Donor + Polarization
)

# ---- Annotate genes using the human annotation database org.Hs.eg.db ----

# Retrieve Ensembl IDs, gene symbols and full gene names for each Entrez ID.
# When multiple annotations exist for the same Entrez ID, combine distinct
# values within each column using semicolons to preserve one row per gene.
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
# Use the Entrez ID as the gene label when a gene symbol is unavailable.
  mutate(SYMBOL_clean = if_else(SYMBOL == "", gene_id, SYMBOL))

# Verify that the annotation table contains exactly one row
# for every Entrez ID in the DESeq2 dataset.
stopifnot(
  !anyDuplicated(gene_info$gene_id),
  setequal(gene_info$gene_id, rownames(dds))
)
