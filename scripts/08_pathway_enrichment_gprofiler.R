# ============================================================================
# 08 | Which pathways are enriched in the Higher and Lower gene lists?
#
# Higher and Lower refer to gene expression in M1 relative to M0.
# For each enriched pathway, report which genes in the list belong to
# that pathway and how much their expression differs between M1 and M0.
#
#   deseq_tbl     Entrez IDs, gene symbols, original and shrunken log2 fold
#                 changes for M1 vs. M0 and adjusted P values for each gene.
#   queries       Ensembl IDs for the Higher and Lower lists.
#   bg_genes      Ensembl IDs from all three groups (Higher, Lower and
#                 Other) used as the background for both comparisons.
#   one_to_one    Entrez ID, Ensembl ID and group for each gene with a
#                 unique match between the two ID systems.
#   term_cutoff   Maximum g:SCS-adjusted P value for a term (0.001).
#   version_info  Database release used by g:Profiler.
#   gp_GO         Full Gene Ontology (GO) results from g:Profiler.
#   go_terms      Table of enriched GO terms used for the GO figure.
#   enrich()      Tests each gene list against the same background.
#   term_table()  Checks the results and returns one row per term and list.
#   This script requires an internet connection to query g:Profiler.
#
# Main objects in R
#   pathway_terms  All terms g:Profiler returns for KEGG, Reactome and
#                  WikiPathways, including entries for entire databases.
#   pathways       Individual pathways used for the gene table and figure.
#   pathway_genes  One row per gene and pathway. A gene that belongs to
#                  three enriched pathways appears in three rows.
#   plot_terms()   Draws the GO and pathway figures using fold enrichment.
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

# ---- Test the Higher and Lower gene lists for pathway enrichment ----

# For each pathway, g:Profiler tests whether more genes in the list belong
# to that pathway than expected in a random sample of the same size from
# the background. The p_value column gives the adjusted P value per pathway.
# REAC refers to Reactome and WP to WikiPathways.
gp_pathway <- enrich(c("KEGG", "REAC", "WP"))
pathway_terms <- term_table(gp_pathway)

readr::write_csv(pathway_terms, "results/gprofiler_pathways.csv")

# Save the full GO and pathway results with the database release so they
# can be inspected later without repeating the online searches.
saveRDS(
  list(versions = version_info, GO = gp_GO, pathways = gp_pathway),
  "results/gprofiler_run.rds"
)

# KEGG:00000 and WP:000000 each represent an entire database. Keep these
# entries in the CSV above and use individual pathways for the gene table
# and pathway figure.
pathways <- pathway_terms %>%
  filter(!term_id %in% c("KEGG:00000", "WP:000000"))

# ---- Match genes in each enriched pathway to their DESeq2 results ----

# g:Profiler identifies genes by Ensembl ID. The DESeq2 table uses Entrez IDs.
gene_lookup <- one_to_one %>%
  dplyr::select(gene_id, ensembl, direction)

gene_stats <- deseq_tbl %>%
  dplyr::select(gene_id, SYMBOL, log2FoldChange, log2FC_shrunk, padj)

# The intersection column lists the Ensembl IDs shared by a pathway and
# the Higher or Lower list. Give each ID its own row with the pathway name.
# Match the Ensembl ID and list to the corresponding Entrez ID. Use it to
# add the gene symbol, both log2 fold changes and the adjusted P value
# (padj) from the M1 vs. M0 test for that gene.
pathway_genes <- pathways %>%
  dplyr::select(query, source, term_id, term_name, ensembl = intersection) %>%
  separate_rows(ensembl, sep = ",") %>%
  left_join(gene_lookup, by = c("ensembl", "query" = "direction")) %>%
  left_join(gene_stats, by = "gene_id") %>%
  arrange(query, term_id, padj)

# ---- Verify the number of genes in each pathway for each list ----

# Count the rows for each pathway within each gene list. This count should
# equal the number of matching genes reported by g:Profiler (intersection_size).
membership_counts <- pathway_genes %>%
  dplyr::count(query, term_id, name = "observed")

membership_check <- pathways %>%
  left_join(membership_counts, by = c("query", "term_id"))

# Each gene must have an Entrez ID and an adjusted P value and appear
# only once per pathway within each list.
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

# ---- Plot fold enrichment for GO terms and pathways ----

# For each list, show up to six terms with the smallest adjusted P values
# across all databases in that figure. Break ties by term ID.
plot_terms <- function(terms, title, file) {
  plot_data <- terms %>%
    group_by(query) %>%
    arrange(p_value, term_id, .by_group = TRUE) %>%
    slice_head(n = 6) %>%
    ungroup() %>%
    mutate(
      # If 5% of background genes share a term, a random list of 100
      # genes would contain five matches on average.
      expected = query_size * term_size / effective_domain_size,
      # In this example, 15 observed matches divided by five expected
      # matches gives a fold enrichment of 3.
      fold = intersection_size / expected,
      database = case_when(
        source == "REAC" ~ "Reactome",
        source == "WP" ~ "WikiPathways",
        TRUE ~ source
      ),
      label = paste0(term_name, " (", database, ")"),
      # Label each dot with the number of matches and the total list size.
      hits = paste0(intersection_size, "/", query_size),
      row = rev(seq_len(n()))
    )

  # If neither list has results, flag the empty response in the figure.
  if (nrow(plot_data) == 0) {
    term_plot <- ggplot() +
      theme_void() +
      labs(title = title, subtitle = "No terms returned. Check the service response.")
  } else {
    # If only one list has results, identify the other list in the caption.
    missing_group <- setdiff(names(queries), plot_data$query)
    note <- NULL

    if (length(missing_group) == 1) {
      note <- paste(
        "No terms met the cutoff for genes with",
        tolower(missing_group), "expression in M1."
      )
    }

    # The dotted line at 1 marks equal observed and expected counts.
    # Each dot shows their ratio for one term in one gene list.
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

  ggsave(
    file,
    plot = term_plot,
    width = 12, height = 3 + 0.65 * nrow(plot_data), units = "in",
    dpi = 600, device = ragg::agg_png, bg = "white"
  )
}

# ---- Save separate figures for Gene Ontology terms and pathways ----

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
