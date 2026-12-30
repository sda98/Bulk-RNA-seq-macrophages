# ============================================================
# 08_pathway_enrichment_gprofiler.R
# Compare genes with higher and lower expression in M1 vs. M0.
# Run from the project root after script 07 in the same R session.
#
# Script 07 provides the gene lists, background and GO results.
# This script uses the same settings for KEGG, Reactome and WikiPathways.
#
# Outputs in results/
#   gprofiler_pathways.csv    All returned pathway terms
#   pathway_gene_stats.csv    Gene-level results for each retained term
#   gprofiler_run.rds          GO and pathway responses and database versions
#   GO_M1_vs_M0.png           GO enrichment figure
#   Pathways_M1_vs_M0.png     Pathway enrichment figure
# ============================================================

# ---- Libraries and inputs ----

library(dplyr)
library(tidyr)
library(gprofiler2)
library(ggplot2)
library(readr)

required_inputs <- c(
  "deseq_tbl", "kept", "queries", "bg_genes", "version_info",
  "enrich", "term_table", "gp_GO", "go_terms"
)

if (!all(vapply(required_inputs, function(x) exists(x), logical(1)))) {
  stop("Run scripts 04 and 07 in this R session before running script 08.",
       call. = FALSE)
}

dir.create("results", showWarnings = FALSE)

# ============================================================
# Run g:Profiler pathway enrichment (KEGG / Reactome / WP)
# ============================================================

gp_pathway <- enrich(c("KEGG", "REAC", "WP"))
pathway_terms <- term_table(gp_pathway)
write_csv(pathway_terms, "results/gprofiler_pathways.csv")
saveRDS(list(versions = version_info, GO = gp_GO, pathways = gp_pathway),
        "results/gprofiler_run.rds")

# The KEGG and WikiPathways root entries describe whole databases.
# Preserve them in the CSV and exclude them from pathway summaries.
pathways <- pathway_terms %>% filter(!term_id %in% c("KEGG:00000", "WP:000000"))

# ---- Export genes for all retained pathways ----

# Each row represents one gene in one pathway. Match the Ensembl ID and
# direction first, then use the original Entrez ID to retrieve DESeq2 results.
pathway_genes <- pathways %>%
  dplyr::select(query, source, term_id, term_name, ensembl = intersection) %>%
  tidyr::separate_rows(ensembl, sep = ",") %>%
  left_join(kept %>% dplyr::select(gene_id, ensembl, direction),
            by = c("ensembl", "query" = "direction")) %>%
  left_join(deseq_tbl %>%
              transmute(gene_id = as.character(gene_id), SYMBOL,
                        log2FoldChange, log2FC_shrunk, padj),
            by = "gene_id") %>%
  arrange(query, term_id, padj)

stopifnot(!anyNA(pathway_genes$gene_id), !anyNA(pathway_genes$padj),
          !anyDuplicated(pathway_genes[c("query", "term_id", "gene_id")]),
          nrow(pathway_genes) == sum(pathways$intersection_size))
write_csv(pathway_genes, "results/pathway_gene_stats.csv")

# ---- Save both enrichment figures ----

# Rank terms by adjusted P within each direction. The x-axis shows how
# often the term occurs in the selected list relative to the background.
plot_terms <- function(terms, title, file) {
  d <- terms %>%
    group_by(query) %>%
    arrange(p_value, term_id, .by_group = TRUE) %>%
    slice_head(n = 6) %>%
    ungroup() %>%
    mutate(
      fold = (intersection_size / query_size) / (term_size / effective_domain_size),
      db = case_when(
        source == "REAC" ~ "Reactome",
        source == "WP" ~ "WikiPathways",
        TRUE ~ source
      ),
      label = paste0(term_name, " (", db, ")"),
      hits = paste0(intersection_size, "/", query_size),
      row = rev(seq_len(n()))
    )
  if (!nrow(d)) {
    p <- ggplot() + theme_void() + labs(title = title, subtitle = "No terms returned")
  } else {
    missing <- setdiff(names(queries), d$query)
    note <- if (length(missing)) paste("No terms met the cutoff for genes with", tolower(missing), "expression in M1.")
    p <- ggplot(d, aes(fold, row)) +
      geom_vline(xintercept = 1, linetype = "dotted", linewidth = 0.7) +
      geom_segment(aes(x = 1, xend = fold, yend = row), colour = "grey70") +
      geom_point(aes(fill = query), shape = 21, size = 5, stroke = 0.65) +
      geom_text(aes(label = hits), hjust = -0.28, size = 4.8) +
      scale_fill_manual(values = c(Higher = "#FF3333", Lower = "#3399FF"),
                        labels = function(x) paste(x, "expression in M1"), name = NULL) +
      scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.24))) +
      scale_y_continuous(breaks = d$row, labels = stringr::str_wrap(d$label, 46),
                         expand = expansion(add = 0.7)) +
      labs(title = title, x = "Fold enrichment (observed / expected)", y = NULL,
           subtitle = "Up to six terms per direction by g:SCS-adjusted P \u2264 0.001. Counts show matches / genes in each list.",
           caption = note) +
      theme_classic(base_size = 16) +
      theme(plot.title.position = "plot", plot.caption.position = "plot",
            plot.title = element_text(size = 23, face = "bold", hjust = 0.5),
            plot.subtitle = element_text(size = 14, hjust = 0.5),
            plot.caption = element_text(size = 13, hjust = 0),
            axis.title.x = element_text(face = "bold", margin = margin(t = 9)),
            axis.text = element_text(colour = "black", size = 14),
            legend.position = "top", plot.margin = margin(13, 18, 12, 12))
  }
  ggsave(file, plot = p, width = 12, height = 3 + 0.65 * nrow(d),
         units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
}

plot_terms(go_terms, "Gene Ontology enrichment in M1 vs. M0", "results/GO_M1_vs_M0.png")
plot_terms(pathways, "Pathway enrichment in M1 vs. M0", "results/Pathways_M1_vs_M0.png")

message("Retained pathway terms by direction")
print(table(factor(pathways$query, levels = names(queries))))
message("Gene-pathway memberships: ", nrow(pathway_genes))
message("Saved the tables, g:Profiler responses and both figures in results/.")
