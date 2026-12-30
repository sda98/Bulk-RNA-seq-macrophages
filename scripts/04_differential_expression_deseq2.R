# ============================================================================
# 04 | Which genes have higher or lower expression in M1 than in M0?
#
# Inputs
#   01 supplies dds and gene_info. The model uses raw counts from dds.
#
# Main objects in R
#   dds_results is the fitted model. DESeq_results holds the test results.
#   DESeq_shrunk holds the estimates used for plotting.
#   padj_cutoff and deseq_tbl define gene selection for later scripts.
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

# ---- Fit all 15 samples and test M1 against M0 ----

# The design in 01 accounts for baseline differences between donors.
# A log2 fold change of 1 means a twofold increase. Test whether the ratio
# of expression in M1 to M0 is above 2 or below 0.5.
padj_cutoff <- 0.01
dds_results <- DESeq(dds)

m1_vs_m0 <- function(fit) {
  # greaterAbs tests changes beyond the threshold in either direction.
  results(
    fit,
    contrast = c("Polarization", "M1", "M0"),
    alpha = padj_cutoff,
    lfcThreshold = 1,
    altHypothesis = "greaterAbs"
  )
}

DESeq_results <- m1_vs_m0(dds_results)

# ---- Prepare effect estimates for the figures ----

# Shrink imprecise estimates towards zero for display. Keep the original
# estimates and test results for direction and selection.
DESeq_shrunk <- lfcShrink(dds_results, res = DESeq_results, type = "ashr")

stopifnot(identical(rownames(DESeq_results), rownames(DESeq_shrunk)))

# ---- Select genes once for scripts 05 through 08 ----

# Genes need a finite adjusted P value at or below 0.01 to pass.
# A shrunken value of zero on an all-zero row provides no evidence of stability.
deseq_tbl <- as.data.frame(DESeq_results) %>%
  rownames_to_column("gene_id") %>%
  mutate(
    log2FC_shrunk = DESeq_shrunk$log2FoldChange,
    selected = is.finite(padj) & padj <= padj_cutoff,
    result_group = case_when(
      !is.finite(padj) ~ "No adjusted P",
      selected & log2FoldChange > 0 ~ "Higher",
      selected & log2FoldChange < 0 ~ "Lower",
      TRUE ~ "Other"
    )
  ) %>%
  left_join(gene_info, by = "gene_id") %>%
  dplyr::select(
    gene_id, ENSEMBL, SYMBOL, GENENAME, SYMBOL_clean,
    baseMean, log2FoldChange, lfcSE, log2FC_shrunk,
    pvalue, padj, selected, result_group
  )

stopifnot(
  identical(deseq_tbl$gene_id, rownames(dds)),
  all(deseq_tbl$selected == (deseq_tbl$result_group %in% c("Higher", "Lower")))
)

print(table(deseq_tbl$result_group))

readr::write_csv(deseq_tbl, "results/DESeq2_results_annotated.csv")

# ---- Check the model and compare the effect estimates ----

# Dispersion describes how much counts vary around their fitted values.
ragg::agg_png(
  "results/Dispersion_plot.png",
  width = 8, height = 7, units = "in", res = 600, background = "white"
)
plotDispEsts(dds_results)
dev.off()

# MA plots compare average expression with the estimated log2 fold change.
# Use the same vertical scale to show the effect of shrinkage fairly.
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
