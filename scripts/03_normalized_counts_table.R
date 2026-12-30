# ============================================================================
# 03 | How to ensure that we can actually compare read counts for the same gene across samples?
#
# Inputs from script 01
#   dds            DESeq2 dataset with raw counts for all 15 samples.
#   gene_info      Ensembl IDs, gene symbols and names for each Entrez ID.
#
# Main objects in R
#   dds_sf                   DESeq2 dataset with one size factor per sample.
#   study_normalized_counts  Matrix of normalized counts, with one row per gene
#                            and one column per sample.
#   norm_counts_tbl          Normalized counts and annotations for each gene.
#
# Files written
#   results/normalized_counts_annotated.csv
# ============================================================================

library(DESeq2)
library(dplyr)
library(tibble)

# ---- Normalize raw read counts across all 15 samples ----

# Samples can differ in the total number of reads and in the fraction of
# reads that come from a few highly expressed genes. DESeq2 estimates a
# size factor for each sample to account for both differences.
dds_sf <- estimateSizeFactors(dds)

# Divide each gene's raw count by the size factor for that sample.
study_normalized_counts <- counts(dds_sf, normalized = TRUE)

# ---- Add gene annotations and export the normalized counts ----

# Use the Entrez ID in each row name to look up the gene's Ensembl IDs,
# symbol and full name. Keep the original sample IDs as column names.
norm_counts_tbl <- as.data.frame(study_normalized_counts) %>%
  rownames_to_column("gene_id") %>%
  left_join(gene_info, by = "gene_id") %>%
  dplyr::select(
    gene_id, ENSEMBL, SYMBOL, GENENAME, SYMBOL_clean,
    all_of(colnames(study_normalized_counts))
  )

# Verify that gene and sample IDs appear in the same order as in dds.
# Also, stop if any normalized count is missing or infinite.
stopifnot(
  identical(norm_counts_tbl$gene_id, rownames(dds)),
  identical(colnames(study_normalized_counts), colnames(dds)),
  all(is.finite(study_normalized_counts))
)

readr::write_csv(norm_counts_tbl, "results/normalized_counts_annotated.csv")
