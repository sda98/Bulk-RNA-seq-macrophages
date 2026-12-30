# ============================================================
# 07_go_enrichment_gprofiler.R
# Purpose:
#   - Perform GO enrichment (BP/MF/CC) using g:Profiler (gprofiler2)
#   - Use significant DE genes as query + all tested genes as background
#   - Export GO enrichment table
#   - Generate labelled GO dot plot + top-10 GO terms table panel
#
# Inputs (expected to already exist in environment):
#   - deseq_tbl (Annotated DESeq2 output table created in 04_differential_expression_deseq2.R)
#
# Output files:
#   - gprofiler_GO.csv (GO enrichment table, g:SCS-based Padj < 0.001)
#   - GO_enrichment_with_table.png (GO dot plot with top-10 GO terms table panel)
# ============================================================


# ---- Libraries ----

library(dplyr)
library(tidyr)
library(stringr)
library(gprofiler2)
library(ggplot2)
library(ggrepel)
library(scales)
library(patchwork)
library(gridExtra)
library(gtable)
library(grid)
library(readr)


# ============================================================
# Build query and background gene lists
# ============================================================

## Significant genes

dir.create("results", showWarnings = FALSE)
stopifnot(
  is.logical(deseq_tbl$selected), !anyNA(deseq_tbl$selected),
  all(is.finite(deseq_tbl$padj[deseq_tbl$selected])),
  all(is.finite(deseq_tbl$log2FoldChange[deseq_tbl$selected])),
  all(deseq_tbl$log2FoldChange[deseq_tbl$selected] != 0)
)
gprofiler2::set_base_url("https://biit.cs.ut.ee/gprofiler")
version_info <- get_version_info(organism = "hsapiens")
print(version_info$gprofiler_version)

eligible <- deseq_tbl %>%
  filter(is.finite(padj)) %>%
  transmute(
    gene_id = as.character(gene_id),
    direction = case_when(
      selected & log2FoldChange > 0 ~ "Higher",
      selected & log2FoldChange < 0 ~ "Lower",
      TRUE ~ "Other"
    )
  )
stopifnot(!anyDuplicated(eligible$gene_id), !anyNA(eligible$gene_id),
          all(grepl("^[0-9]+$", eligible$gene_id)))

mapped <- gconvert(
  query = eligible$gene_id,
  organism = "hsapiens",
  numeric_ns = "ENTREZGENE_ACC",
  target = "ENSG",
  filter_na = FALSE
)
stopifnot(setequal(mapped$input, eligible$gene_id))

# Count both directions before removing any ambiguous links.
mapping <- mapped %>%
  distinct(gene_id = input, ensembl = target) %>%
  add_count(gene_id, name = "n_targets") %>%
  add_count(ensembl, name = "n_inputs") %>%
  mutate(status = case_when(
    is.na(ensembl) ~ "Unmapped",
    n_targets > 1 ~ "Multiple targets",
    n_inputs > 1 ~ "Shared target",
    TRUE ~ "One-to-one"
  )) %>%
  left_join(eligible, by = "gene_id")

audit <- mapping %>%
  group_by(gene_id, direction, status) %>%
  summarise(targets = paste(ensembl, collapse = "|"), .groups = "drop")
write_csv(audit, "results/enrichment_ID_mapping.csv")
print(with(audit, table(status, direction)))

kept <- mapping %>% filter(status == "One-to-one")
bg_genes <- kept$ensembl
queries <- list(
  Higher = kept$ensembl[kept$direction == "Higher"],
  Lower = kept$ensembl[kept$direction == "Lower"]
)
stopifnot(!anyNA(bg_genes), !anyDuplicated(bg_genes),
          !anyDuplicated(kept$gene_id), nrow(audit) == nrow(eligible),
          all(lengths(queries) > 0), !anyDuplicated(unlist(queries)),
          all(unlist(queries) %in% bg_genes))

# ============================================================
# Run g:Profiler (GO:BP/GO:MF/GO:CC)
# ============================================================

enrich <- function(sources) {
  gost(
    query = queries, organism = "hsapiens",
    custom_bg = bg_genes, domain_scope = "custom",
    sources = sources, multi_query = FALSE,
    correction_method = "g_SCS", user_threshold = 0.001,
    evcodes = TRUE
  )
}

term_table <- function(gp) {
  empty <- tibble(
    query = character(), source = character(), term_id = character(),
    term_name = character(), p_value = numeric(), intersection_size = integer(),
    query_size = integer(), term_size = integer(),
    effective_domain_size = integer(), intersection = character()
  )
  if (is.null(gp)) {
    message("No terms returned. Check the service messages and input IDs.")
    return(empty)
  }
  stopifnot(identical(gp$meta$version, version_info$gprofiler_version))
  gp$result[names(empty)] %>% arrange(query, p_value, term_id)
}

gp_GO <- enrich(c("GO:BP", "GO:MF", "GO:CC"))
go_terms <- term_table(gp_GO)
write_csv(go_terms, "results/gprofiler_GO.csv")

# ============================================================
# Assembling final figure (plot + table) 
# ============================================================

final_GO_fig <- p_pub /
  tab_grob +
  plot_layout(heights = c(2.7, 1.85))

final_GO_fig
ggsave("results/GO_enrichment_with_table.png", final_GO_fig,
       width = 9.25, height = 10.5, units = "in", dpi = 600) 
