
# ============================================================================
# 07 | Which Gene Ontology terms occur more often than expected?
#
# Inputs
#   04 supplies deseq_tbl.
#   An internet connection is needed to query g:Profiler.
#
# Main objects in R
#   one_to_one links Entrez IDs to Ensembl IDs used by g:Profiler.
#   queries holds both lists. bg_genes is their common background.
#   version_info records the database release. term_cutoff applies to terms.
#   gp_GO is the full response. go_terms is the table for the figure in 08.
#   Script 08 also uses the functions enrich() and term_table().
#
# Files written
#   results/enrichment_ID_mapping.csv
#   results/gprofiler_GO.csv
# ============================================================================

library(dplyr)
library(gprofiler2)

# ---- Set the cutoff for enriched terms and record the database version ----

# Gene selection used the DESeq2 cutoff in 04. This separate cutoff applies
# to the adjusted P values for terms returned by g:Profiler.
term_cutoff <- 0.001
gprofiler2::set_base_url("https://biit.cs.ut.ee/gprofiler")
version_info <- get_version_info(organism = "hsapiens")

stopifnot(length(version_info$gprofiler_version) == 1L)
print(version_info$gprofiler_version)

# ---- Start with genes that could pass the test in 04 ----

# Include every gene with a finite adjusted P. Higher and Lower are the
# selected groups. Other genes stay in the background for both comparisons.
eligible <- deseq_tbl %>%
  filter(is.finite(padj)) %>%
  transmute(gene_id = as.character(gene_id), direction = result_group)

stopifnot(
  !anyDuplicated(eligible$gene_id),
  !anyNA(eligible$gene_id),
  all(grepl("^[0-9]+$", eligible$gene_id))
)

# ---- Match Entrez to Ensembl using the current g:Profiler database ----

# The local labels in 01 make the tables readable. Here we check which
# IDs the online database recognizes. Keep failed matches in the audit.
mapped <- gconvert(
  query = eligible$gene_id,
  organism = "hsapiens",
  numeric_ns = "ENTREZGENE_ACC",
  target = "ENSG",
  filter_na = FALSE
)

stopifnot(setequal(mapped$input, eligible$gene_id))

# Count both kinds of ambiguity before dropping anything. One input may
# match several targets, or several inputs may share one target.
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

audit <- mapping %>%
  group_by(gene_id, direction, status) %>%
  summarise(targets = paste(ensembl, collapse = "|"), .groups = "drop")

readr::write_csv(audit, "results/enrichment_ID_mapping.csv")
print(with(audit, table(status, direction)))

# ---- Create two gene lists and a shared background ----

# Use the same one-to-one rule in the background and in each query.
# This makes every gene in the output traceable to one row of counts.
one_to_one <- mapping %>% filter(status == "One-to-one")
bg_genes <- one_to_one$ensembl
queries <- list(
  Higher = one_to_one$ensembl[one_to_one$direction == "Higher"],
  Lower = one_to_one$ensembl[one_to_one$direction == "Lower"]
)

stopifnot(
  !anyNA(bg_genes),
  !anyDuplicated(bg_genes),
  !anyDuplicated(one_to_one$gene_id),
  nrow(audit) == nrow(eligible),
  all(lengths(queries) > 0),
  !anyDuplicated(unlist(queries)),
  all(unlist(queries) %in% bg_genes)
)

# ---- Use the same settings for GO terms here and pathways in 08 ----

# Test Higher and Lower separately against the same background.
# evcodes keeps the IDs of the genes that match each term.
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

# Keep the same CSV columns even when the service returns no terms.
# p_value is already adjusted by g:SCS. The full response is saved in 08.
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

  # Check the database version and the sizes of the lists actually tested.
  stopifnot(identical(gp$meta$version, version_info$gprofiler_version))
  terms <- gp$result[names(empty)] %>%
    arrange(query, p_value, term_id)

  stopifnot(
    all(terms$query_size == lengths(queries)[terms$query]),
    all(terms$effective_domain_size == length(bg_genes)),
    all(terms$p_value <= term_cutoff),
    !anyDuplicated(terms[c("query", "term_id")])
  )

  terms
}

# ---- Test Gene Ontology terms and save the table ----

# BP, MF and CC stand for biological process, molecular function
# and cellular component. Script 08 draws both enrichment figures.
gp_GO <- enrich(c("GO:BP", "GO:MF", "GO:CC"))
go_terms <- term_table(gp_GO)

readr::write_csv(go_terms, "results/gprofiler_GO.csv")
message("GO terms by direction")
print(table(factor(go_terms$query, levels = names(queries))))
