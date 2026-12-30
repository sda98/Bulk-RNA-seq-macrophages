
# ============================================================================
# 08 | Which pathways are enriched and which genes belong to them?
#
# Inputs
#   04 supplies deseq_tbl.
#   07 supplies one_to_one, queries, bg_genes, version_info, term_cutoff,
#   gp_GO, go_terms and the functions enrich() and term_table().
#   An internet connection is needed to query g:Profiler.
#
# Main objects in R
#   pathway_terms keeps all returned rows. pathways excludes catalogue IDs.
#   pathway_genes lists each matching gene and its expression results.
#   plot_terms() draws the Gene Ontology and pathway figures.
#
# Files written
#   results/gprofiler_pathways.csv
#   results/pathway_gene_stats.csv
#   results/gprofiler_run.rds
#   results/GO_M1_vs_M0.png
#   results/Pathways_M1_vs_M0.png
# ============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)

# ---- Test pathways with the same gene lists and settings as in 07 ----

# REAC is Reactome and WP is WikiPathways.
gp_pathway <- enrich(c("KEGG", "REAC", "WP"))
pathway_terms <- term_table(gp_pathway)

readr::write_csv(pathway_terms, "results/gprofiler_pathways.csv")

# Keep both full responses together with the database release information.
saveRDS(
  list(versions = version_info, GO = gp_GO, pathways = gp_pathway),
  "results/gprofiler_run.rds"
)

# The two catalogue IDs describe entire databases. Keep them in the
# downloaded results and exclude them from the pathway figure and gene table.
pathways <- pathway_terms %>%
  filter(!term_id %in% c("KEGG:00000", "WP:000000"))

# ---- Identify the genes that contribute to each pathway ----

# Use Ensembl ID and direction to recover the correct Entrez ID.
# Each Entrez ID leads back to one row of the expression results.
gene_lookup <- one_to_one %>%
  dplyr::select(gene_id, ensembl, direction)

gene_stats <- deseq_tbl %>%
  dplyr::select(gene_id, SYMBOL, log2FoldChange, log2FC_shrunk, padj)

# The service lists matching IDs in a single cell separated by commas.
# Expanding the list gives one row for each gene in each retained pathway.
pathway_genes <- pathways %>%
  dplyr::select(query, source, term_id, term_name, ensembl = intersection) %>%
  separate_rows(ensembl, sep = ",") %>%
  left_join(gene_lookup, by = c("ensembl", "query" = "direction")) %>%
  left_join(gene_stats, by = "gene_id") %>%
  arrange(query, term_id, padj)

# ---- Check the number of matching genes for every pathway ----

membership_counts <- pathway_genes %>%
  dplyr::count(query, term_id, name = "observed")

membership_check <- pathways %>%
  left_join(membership_counts, by = c("query", "term_id"))

stopifnot(
  !anyNA(pathway_genes$gene_id),
  !anyNA(pathway_genes$padj),
  !anyDuplicated(pathway_genes[c("query", "term_id", "gene_id")]),
  nrow(pathway_genes) == sum(pathways$intersection_size),
  all(membership_check$intersection_size == membership_check$observed)
)

readr::write_csv(pathway_genes, "results/pathway_gene_stats.csv")
message("Retained pathway terms by direction")
print(table(factor(pathways$query, levels = names(queries))))
message("Gene and pathway matches = ", nrow(pathway_genes))

# ---- Rank terms by adjusted P and plot their fold enrichment ----

# Draw up to six terms per direction. The full tables keep every result.
# Expected matches = list size times the fraction of the background in a term.
# A fold enrichment of 3 means three times as many matches as expected.
plot_terms <- function(terms, title, file) {
  plot_data <- terms %>%
    group_by(query) %>%
    arrange(p_value, term_id, .by_group = TRUE) %>%
    slice_head(n = 6) %>%
    ungroup() %>%
    mutate(
      expected = query_size * term_size / effective_domain_size,
      fold = intersection_size / expected,
      database = case_when(
        source == "REAC" ~ "Reactome",
        source == "WP" ~ "WikiPathways",
        TRUE ~ source
      ),
      label = paste0(term_name, " (", database, ")"),
      hits = paste0(intersection_size, "/", query_size),
      row = rev(seq_len(n()))
    )

  # Report an empty response explicitly. An empty panel alone is ambiguous.
  if (nrow(plot_data) == 0) {
    term_plot <- ggplot() +
      theme_void() +
      labs(title = title, subtitle = "No terms returned. Check the service response.")
  } else {
    missing_group <- setdiff(names(queries), plot_data$query)
    note <- NULL

    if (length(missing_group) == 1) {
      note <- paste(
        "No terms met the cutoff for genes with",
        tolower(missing_group), "expression in M1."
      )
    }

    # The dotted line marks the expected overlap. Each dot shows the
    # observed overlap divided by that expectation for one term.
    term_plot <- ggplot(plot_data, aes(fold, row)) +
      geom_vline(xintercept = 1, linetype = "dotted", linewidth = 0.7) +
      geom_segment(aes(x = 1, xend = fold, yend = row), color = "grey70") +
      geom_point(aes(fill = query), shape = 21, size = 5, stroke = 0.65) +
      geom_text(aes(label = hits), hjust = -0.28, size = 4.8) +
      scale_fill_manual(
        values = c(Higher = "#FF3333", Lower = "#3399FF"),
        labels = c(Higher = "Higher in M1", Lower = "Lower in M1"),
        name = NULL
      ) +
      scale_x_continuous(
        limits = c(0, NA),
        expand = expansion(mult = c(0, 0.24))
      ) +
      scale_y_continuous(
        breaks = plot_data$row,
        labels = stringr::str_wrap(plot_data$label, 46),
        expand = expansion(add = 0.7)
      ) +
      labs(
        title = title,
        subtitle = paste0(
          "Up to six terms per direction by g:SCS-adjusted P \u2264 ",
          term_cutoff, ". Counts show matches / genes in each list."
        ),
        x = "Fold enrichment (observed / expected)",
        y = NULL,
        caption = note
      ) +
      theme_classic(base_size = 16, base_family = "sans") +
      theme(
        plot.title.position = "plot",
        plot.caption.position = "plot",
        plot.title = element_text(face = "bold", size = 25, hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5),
        plot.caption = element_text(size = 13, hjust = 0),
        axis.title.x = element_text(face = "bold", margin = margin(t = 9)),
        axis.text = element_text(color = "black", size = 14),
        legend.position = "top",
        plot.margin = margin(13, 18, 12, 12)
      )
  }

  # Increase the image height when more rows need space.
  ggsave(
    file,
    plot = term_plot,
    width = 12, height = 3 + 0.65 * nrow(plot_data), units = "in",
    dpi = 600, device = ragg::agg_png, bg = "white"
  )
}

# ---- Save both enrichment figures ----

plot_terms(
  go_terms,
  "Gene Ontology enrichment in M1 vs. M0",
  "results/GO_M1_vs_M0.png"
)

plot_terms(
  pathways,
  "Pathway enrichment in M1 vs. M0",
  "results/Pathways_M1_vs_M0.png"
)
