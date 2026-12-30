# ============================================================================
# 03 | How do counts for the same gene compare across samples?
#
# Inputs
#   01 supplies dds and gene_info.
#
# Main objects in R
#   study_normalized_counts contains normalized counts for script 05.
#   norm_counts_tbl adds gene labels to those counts.
#
# Files written
#   results/normalized_counts_annotated.csv
# ============================================================================

library(DESeq2)
library(dplyr)
library(tibble)

# ---- Normalize counts across samples ----

# Adjust for differences in sequencing depth and library composition.
# Script 05 compares these counts within each donor. Script 04 uses raw counts.
dds_sf <- estimateSizeFactors(dds)
study_normalized_counts <- counts(dds_sf, normalized = TRUE)

# ---- Add labels and save the counts ----

# Keep the gene order and the original sample names.
norm_counts_tbl <- as.data.frame(study_normalized_counts) %>%
  rownames_to_column("gene_id") %>%
  left_join(gene_info, by = "gene_id") %>%
  dplyr::select(
    gene_id, ENSEMBL, SYMBOL, GENENAME, SYMBOL_clean,
    all_of(colnames(study_normalized_counts))
  )

stopifnot(
  identical(norm_counts_tbl$gene_id, rownames(dds)),
  identical(colnames(study_normalized_counts), colnames(dds)),
  all(is.finite(study_normalized_counts))
)

readr::write_csv(norm_counts_tbl, "results/normalized_counts_annotated.csv")
