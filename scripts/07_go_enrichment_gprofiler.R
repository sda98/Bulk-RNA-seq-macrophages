# ============================================================================
# 07 | Which Gene Ontology terms occur more often than expected by chance?
#
# Gene Ontology (GO) terms describe biological processes, molecular
# functions and cellular components. For example, what fraction of genes
# with higher expression in M1 than in M0 have the term "immune response"?
# Is that fraction higher than expected by chance?
#
# Inputs
#   deseq_tbl    Entrez gene IDs, adjusted P values and the expression
#                group assigned to each gene in script 04.
#   This script requires an internet connection to query g:Profiler.
#
# Main objects in R
#   audit        One row per Entrez ID with an adjusted P value, including
#                its expression group, matching Ensembl IDs and match status.
#   one_to_one   Entrez IDs that match exactly one Ensembl gene and share
#                that match with no other submitted Entrez ID.
#   bg_genes     Ensembl IDs from the Higher, Lower and Other groups in
#                one_to_one. These genes form the background for both lists.
#   queries      Two lists of Ensembl IDs. Higher contains genes expressed
#                more in M1 than in M0. Lower contains genes expressed less
#                in M1 than in M0.
#   gp_GO        Full GO results returned by g:Profiler.
#   go_terms     One row per enriched GO term and gene list, with the
#                adjusted P value and the IDs of genes linked to that term.
#
# Files written
#   results/enrichment_ID_mapping.csv
#   results/gprofiler_GO.csv
# ============================================================================

library(dplyr)
library(gprofiler2)

# ---- Set the cutoff for GO terms and record the g:Profiler release ----

# g:Profiler adjusts P values for testing many terms using the g:SCS method.
# Report terms with an adjusted P value of 0.001 or less.
term_cutoff <- 0.001
gprofiler2::set_base_url("https://biit.cs.ut.ee/gprofiler")
version_info <- get_version_info(organism = "hsapiens")

stopifnot(length(version_info$gprofiler_version) == 1L)
print(version_info$gprofiler_version)

# ---- Identify genes with an adjusted P value from DESeq2 ----

# Script 04 tested whether expression in M1 was more than twice or less
# than half its level in M0. Genes with an adjusted P value of 0.01 or less
# were classified as Higher or Lower according to the direction of change.
#
# Keep genes with adjusted P values above 0.01 (Other) in the background
# to estimate how common each GO term is across all three groups.
eligible <- deseq_tbl %>%
  filter(is.finite(padj)) %>%
  transmute(gene_id = as.character(gene_id), direction = result_group)

# Check that each Entrez ID appears once and consists entirely of digits.
stopifnot(
  !anyDuplicated(eligible$gene_id),
  !anyNA(eligible$gene_id),
  all(grepl("^[0-9]+$", eligible$gene_id))
)

# ---- Match Entrez IDs to human Ensembl gene IDs ----

# Keep a record of Entrez IDs for which g:Profiler finds no Ensembl gene.
mapped <- gconvert(
  query = eligible$gene_id,
  organism = "hsapiens",
  numeric_ns = "ENTREZGENE_ACC",
  target = "ENSG",
  filter_na = FALSE
)

# Check that g:Profiler returned a result for every Entrez ID submitted.
stopifnot(setequal(mapped$input, eligible$gene_id))

# Flag Entrez IDs that match several Ensembl genes (Multiple targets).
# If an ID has one match, check whether another Entrez ID also matches
# that Ensembl gene (Shared target).
mapping <- mapped %>%
  distinct(gene_id = input, ensembl = target) %>%
  add_count(gene_id, name = "n_targets") %>%
  add_count(ensembl, name = "n_inputs") %>%
  mutate(
    status = case_when(
      is.na(ensembl) ~ "Unmapped",
      n_targets > 1 ~ "Multiple targets",
      n_inputs > 1 ~ "Shared target",
      TRUE ~ "One-to-one"
    )
  ) %>%
  left_join(eligible, by = "gene_id")

# List all Ensembl matches for each Entrez ID in one cell, separated by "|".
audit <- mapping %>%
  group_by(gene_id, direction, status) %>%
  summarise(targets = paste(ensembl, collapse = "|"), .groups = "drop")

readr::write_csv(audit, "results/enrichment_ID_mapping.csv")
print(with(audit, table(status, direction)))

# ---- Build the Higher and Lower lists and their shared background ----

# Use only one-to-one matches so each Ensembl gene corresponds to one
# row of RNA-seq counts. Include Higher, Lower and Other in the background,
# then test the Higher and Lower lists separately.
one_to_one <- mapping %>% filter(status == "One-to-one")
bg_genes <- one_to_one$ensembl
queries <- list(
  Higher = one_to_one$ensembl[one_to_one$direction == "Higher"],
  Lower = one_to_one$ensembl[one_to_one$direction == "Lower"]
)

# Check that both lists contain genes, share no IDs and include only
# genes in the background. The CSV must account for every submitted ID.
stopifnot(
  !anyNA(bg_genes),
  !anyDuplicated(bg_genes),
  !anyDuplicated(one_to_one$gene_id),
  nrow(audit) == nrow(eligible),
  all(lengths(queries) > 0),
  !anyDuplicated(unlist(queries)),
  all(unlist(queries) %in% bg_genes)
)

# ---- Test each gene list for enrichment ----

# For each term, g:Profiler tests whether more genes in the list share
# that term than expected in a random sample of the same size drawn
# from the background.
# evcodes = TRUE includes the IDs of the genes that share each term.
enrich <- function(sources) {
  gost(
    query = queries,
    organism = "hsapiens",
    custom_bg = bg_genes,
    domain_scope = "custom",
    sources = sources,
    multi_query = FALSE,
    correction_method = "g_SCS",
    user_threshold = term_cutoff,
    significant = TRUE,
    evcodes = TRUE
  )
}

# ---- Prepare one row per gene list and enriched term ----

# If g:Profiler returns no results, issue a warning and keep the CSV header.
term_table <- function(gp) {
  empty <- tibble(
    query = character(), source = character(), term_id = character(),
    term_name = character(), p_value = numeric(), intersection_size = integer(),
    query_size = integer(), term_size = integer(),
    effective_domain_size = integer(), intersection = character()
  )

  if (is.null(gp)) {
    warning("No terms returned. Check the service messages and input IDs.")
    return(empty)
  }

  # Check that the results use the database release recorded above.
  stopifnot(identical(gp$meta$version, version_info$gprofiler_version))

  # Two fractions show how common each term is.
  #   In the gene list    intersection_size / query_size
  #   In the background   term_size / effective_domain_size
  # The intersection column lists the Ensembl IDs of genes in the list
  # linked to that term. The p_value column contains g:SCS-adjusted P values.
  terms <- gp$result[names(empty)] %>%
    arrange(query, p_value, term_id)

  # Check the list and background sizes reported by g:Profiler. Each term
  # must meet the adjusted P value cutoff and appear only once per list.
  stopifnot(
    all(terms$query_size == lengths(queries)[terms$query]),
    all(terms$effective_domain_size == length(bg_genes)),
    all(terms$p_value <= term_cutoff),
    !anyDuplicated(terms[c("query", "term_id")])
  )

  terms
}

# ---- Test all three Gene Ontology categories and save the results ----

# GO:BP = biological process, GO:MF = molecular function,
# GO:CC = cellular component.
gp_GO <- enrich(c("GO:BP", "GO:MF", "GO:CC"))
go_terms <- term_table(gp_GO)

readr::write_csv(go_terms, "results/gprofiler_GO.csv")

# Show the number of enriched terms in each list, including zero.
message("GO terms by direction")
print(table(factor(go_terms$query, levels = names(queries))))
