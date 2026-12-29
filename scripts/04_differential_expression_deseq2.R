# ============================================================
# 04_differential_expression_deseq2.R
# Purpose:
#   - Run DESeq2 differential expression
#   - Visualize dispersion estimates
#   - Extract results for a specified contrast
#   - Apply LFC shrinkage (ashr) + MA plots
#   - Annotate results with org.Hs.eg.db
#   - Export annotated DE results table
#
# Inputs (expected to already exist in environment):
#   - dds (Created in 01_load_data_create_dds.R)
#
# Output files:
#   - Dispersion_plot.png
#   - MA_plot_unshrunk.png
#   - MA_plot_shrunk.png
#   - DESeq2_results_annotated.csv
# ============================================================


# ---- Libraries ----

library(DESeq2)
library(dplyr)
library(tidyr)
library(tibble)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(readr)
library(ashr)



# ============================================================
# Run DESeq2
# ============================================================

# Differential Expression Analysis

#DESeq2 

dds_results <- DESeq(dds)


# ============================================================
# QC: dispersion model fit
# ============================================================

#Dispersion model

png("results/Dispersion_plot.png", width = 8, height = 7, units = "in", res = 600)
plotDispEsts(dds_results)
dev.off()


# ============================================================
# Extract DE results + MA plots + LFC shrinkage
# ============================================================

# Extracting the results

padj_cutoff <- 0.01

m1_vs_m0 <- function(fit) {

  results(
    fit,
    contrast = c("Polarization", "M1", "M0"),
    alpha = padj_cutoff,
    lfcThreshold = 1,
    altHypothesis = "greaterAbs"
  )

}

DESeq_results <- m1_vs_m0(dds_results)

#MA plot and Log Shrinkage

png("results/MA_plot_unshrunk.png", width = 8, height = 7, units = "in", res = 600)
plotMA(DESeq_results, ylim = c(-15,15), alpha = padj_cutoff)
dev.off()

DESeq_shrunk <- lfcShrink(
  dds_results,
  res = DESeq_results,
  type = "ashr"
)

png("results/MA_plot_shrunk.png", width = 8, height = 7, units = "in", res = 600)
plotMA(DESeq_shrunk, ylim = c(-15,15), alpha = padj_cutoff)
dev.off()

# ============================================================
# Annotate DESeq2 results (org.Hs.eg.db)
# ============================================================

## Annotation

## Start from DESeq_results

res_tbl <- as.data.frame(DESeq_results) %>%
  rownames_to_column("gene_id")
stopifnot(
  identical(res_tbl$gene_id, rownames(DESeq_shrunk))
)
res_tbl$log2FC_shrunk <- DESeq_shrunk$log2FoldChange
res_tbl$selected <- is.finite(res_tbl$padj) &
  res_tbl$padj <= padj_cutoff

## Detect ID type from result rownames

gene_ids_raw <- res_tbl$gene_id
is_ensembl <- all(grepl("^ENSG\\d+", gene_ids_raw))
is_numeric <- all(grepl("^\\d+$", gene_ids_raw))
keytype <- if (is_ensembl) "ENSEMBL" else if (is_numeric) "ENTREZID" else "SYMBOL"

## Build gene_key (strip Ensembl version if present)

gene_key <- if (keytype == "ENSEMBL") sub("\\..*$", "", gene_ids_raw) else gene_ids_raw
key_col <- keytype

## Annotation lookup

anno_raw <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = unique(gene_key),
  keytype = keytype,
  columns = unique(c(key_col, "ENTREZID", "ENSEMBL", "SYMBOL", "GENENAME"))
) %>% distinct()

anno <- anno_raw %>%
  group_by(.data[[key_col]]) %>%
  summarise(
    ENTREZID = paste(unique(na.omit(ENTREZID)), collapse = ";"),
    ENSEMBL  = paste(unique(na.omit(ENSEMBL)),  collapse = ";"),
    SYMBOL   = paste(unique(na.omit(SYMBOL)),   collapse = ";"),
    GENENAME = paste(unique(na.omit(GENENAME)), collapse = ";"),
    .groups = "drop"
  ) %>%
  rename(gene_key = !!key_col)

## Join annotations onto DESeq results

deseq_tbl <- res_tbl %>%
  mutate(gene_key = gene_key) %>%
  left_join(anno, by = "gene_key") %>%
  mutate(SYMBOL_clean = if_else(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)) %>%
  dplyr::select(
    gene_id, ENSEMBL, SYMBOL, GENENAME, SYMBOL_clean,
    baseMean, log2FoldChange, lfcSE, log2FC_shrunk,
    pvalue, padj, selected
)

stopifnot(
  identical(deseq_tbl$gene_id, res_tbl$gene_id)
)

readr::write_csv(deseq_tbl, "results/DESeq2_results_annotated.csv")
