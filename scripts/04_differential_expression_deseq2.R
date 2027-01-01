# ============================================================================
# 04 | Which genes differ in expression by more than twofold between M1 and M0?
#
# Inputs from script 01
#   dds            DESeq2 dataset with raw counts for all 15 samples.
#   gene_info      Ensembl IDs, gene symbols and names for each Entrez ID.
#
# Main objects in R
#   padj_cutoff    Maximum adjusted P value for selecting a gene.
#   dds_results    DESeq2 dataset with a fitted model for each gene.
#   DESeq_results  M1 vs. M0 log2 fold changes, standard errors, P values
#                  and adjusted P values.
#   DESeq_shrunk   Log2 fold changes after shrinkage with ashr.
#   deseq_tbl      Gene annotations, both fold change estimates, test results
#                  and the expression category assigned to each gene.
#
# Files written
#   results/DESeq2_results_annotated.csv
#   results/Dispersion_plot.png
#   results/MA_plot_unshrunk.png
#   results/MA_plot_shrunk.png
# ============================================================================

library(DESeq2)
library(dplyr)
library(tibble)

# ---- Estimate the difference in expression between M1 and M0 ----

# Apply this cutoff after adjusting P values for testing multiple genes.
padj_cutoff <- 0.01

# Fit a model to each gene's raw counts across all 15 samples.
# The model allows M0 expression to differ among donors and estimates
# one M1 vs. M0 log2 fold change across the three donors.
dds_results <- DESeq(dds)

m1_vs_m0 <- function(fit) {
  # Test whether expression in M1 is more than twice or less than half
  # its level in M0, corresponding to a log2 fold change above 1
  # or below -1.
  results(
    fit,
    contrast = c("Polarization", "M1", "M0"),
    alpha = padj_cutoff,
    lfcThreshold = 1,
    altHypothesis = "greaterAbs"
  )
}

DESeq_results <- m1_vs_m0(dds_results)

# ---- Calculate shrunken log2 fold changes for plotting ----

# When counts are low, a difference of a few reads can produce a large
# fold change. For the plots, ashr moves less precise log2 fold change
# estimates closer to zero (Stephens, 2017)..
DESeq_shrunk <- lfcShrink(dds_results, res = DESeq_results, type = "ashr")

# Check that both sets of estimates list the same genes in the same order
# before combining them row by row.
stopifnot(identical(rownames(DESeq_results), rownames(DESeq_shrunk)))

# ---- Select genes and classify expression as higher or lower in M1 ----

# Select genes with an adjusted P value of 0.01 or less in the original test.
# A positive unshrunken log2 fold change means higher expression in M1.
# A negative value means lower expression in M1.
deseq_tbl <- as.data.frame(DESeq_results) %>%
  rownames_to_column("gene_id") %>%
  mutate(
    log2FC_shrunk = DESeq_shrunk$log2FoldChange,
    selected = is.finite(padj) & padj <= padj_cutoff,
    # Separate genes without an adjusted P value from those above the cutoff.
    result_group = case_when(
      !is.finite(padj) ~ "No adjusted P",
      selected & log2FoldChange > 0 ~ "Higher",
      selected & log2FoldChange < 0 ~ "Lower",
      TRUE ~ "Other"
    )
  ) %>%
  # Match each gene's test results to its annotations by Entrez ID.
  left_join(gene_info, by = "gene_id") %>%
  dplyr::select(
    gene_id, ENSEMBL, SYMBOL, GENENAME, SYMBOL_clean,
    baseMean, log2FoldChange, lfcSE, log2FC_shrunk,
    pvalue, padj, selected, result_group
  )

# Verify that gene IDs appear in the same order as in the original count matrix.
# Confirm that the genes classified as "Higher" or "Lower" are exactly those
# with an adjusted P value of 0.01 or less
stopifnot(
  identical(deseq_tbl$gene_id, rownames(dds)),
  all(deseq_tbl$selected == (deseq_tbl$result_group %in% c("Higher", "Lower")))
)

print(table(deseq_tbl$result_group))

readr::write_csv(deseq_tbl, "results/DESeq2_results_annotated.csv")

# ---- Plot dispersion against mean normalized read count ----

# Dispersion measures how much a gene's read counts vary across samples
# beyond the variation expected from random sampling of reads.
#
# Black points show the dispersion estimated separately for each gene.
# The red curve shows the typical dispersion of genes with similar
# average normalized counts.
# Blue points show the final dispersion estimates that DESeq2 uses
# to calculate the standard errors of the log2 fold changes for the
# Wald test comparing M1 and M0 macrophages.
ragg::agg_png(
  "results/Dispersion_plot.png",
  width = 8, height = 7, units = "in", res = 600, background = "white"
)
plotDispEsts(dds_results)
dev.off()

# ---- Compare MA plots before and after shrinkage ----

# Each point represents one gene. The x-axis shows its mean normalized
# count across all 15 samples. The y-axis shows its M1 vs. M0 log2 fold change.
# Use the same y-axis limits so the two plots can be compared directly.
estimates <- c(deseq_tbl$log2FoldChange, deseq_tbl$log2FC_shrunk)
ma_limit <- ceiling(max(abs(estimates), na.rm = TRUE)) + 1
ma_range <- c(-ma_limit, ma_limit)

ragg::agg_png(
  "results/MA_plot_unshrunk.png",
  width = 8, height = 7, units = "in", res = 600, background = "white"
)
plotMA(
  DESeq_results,
  ylim = ma_range, alpha = padj_cutoff,
  main = "M1 vs. M0 before shrinkage"
)
dev.off()

ragg::agg_png(
  "results/MA_plot_shrunk.png",
  width = 8, height = 7, units = "in", res = 600, background = "white"
)
plotMA(
  DESeq_shrunk,
  ylim = ma_range, alpha = padj_cutoff,
  main = "M1 vs. M0 after shrinkage"
)
dev.off()


# Stephens, M. (2017). False discovery rates: a new deal. Biostatistics, 18(2), 275–294.
# https://doi.org/10.1093/biostatistics/kxw041
