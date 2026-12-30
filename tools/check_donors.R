# ============================================================================
# How much do the results depend on which samples are included?
#
# Run after scripts 01 and 04 or after run_all.R in the same R session.
# Use the original counts (dds), the three-donor results (deseq_tbl) and
# the M1 vs. M0 test and adjusted P value cutoff from script 04.
#
# This optional analysis prints the comparisons below. It does not replace
# the gene list or any files from the eight main scripts.
# ============================================================================

stopifnot(
  identical(levels(dds$Donor), c("1", "2", "3")),
  identical(rownames(dds), deseq_tbl$gene_id),
  is.null(sizeFactors(dds)),
  all(table(dds$Donor, dds$Polarization) == 1L)
)

# ---- Refit the original model using only the specified samples ----

# Recalculate size factors, dispersions and adjusted P values each time.
refit <- function(keep) {
  subset_dds <- dds[, keep]
  subset_dds$Donor <- droplevels(subset_dds$Donor)
  subset_dds$Polarization <- droplevels(subset_dds$Polarization)
  test <- m1_vs_m0(DESeq2::DESeq(subset_dds, quiet = TRUE))

  stopifnot(identical(rownames(test), deseq_tbl$gene_id))

  data.frame(
    gene_id = rownames(test),
    effect = test$log2FoldChange,
    padj = test$padj,
    selected = is.finite(test$padj) & test$padj <= padj_cutoff
  )
}

# ---- Repeat the analysis with each possible pair of donors ----

# Remove all five samples from one donor at a time.
donors <- levels(dds$Donor)
two_donor <- setNames(lapply(donors, function(i) refit(dds$Donor != i)), donors)
full_list <- deseq_tbl$selected

# A gene can keep the same estimated direction and still miss the cutoff.
# Count these two outcomes separately for the original three-donor list.
same_direction <- function(test) {
  is.finite(test$effect) & sign(test$effect) == sign(deseq_tbl$log2FoldChange)
}

direction_count <- Reduce("+", lapply(two_donor, same_direction))
cutoff_count <- Reduce("+", lapply(two_donor, function(test) test$selected))

comparison <- data.frame(
  gene_id = deseq_tbl$gene_id[full_list],
  gene = deseq_tbl$SYMBOL_clean[full_list],
  same_direction = direction_count[full_list],
  met_cutoff = cutoff_count[full_list]
)

message("Number of two-donor analyses matching the original direction and cutoff")
print(with(comparison, table(same_direction, met_cutoff)))
print(subset(comparison, gene_id %in% c("3627", "2170", "3662")))

# ---- Compare each new list with the donor left out of that analysis ----

# Select genes using the two donors alone. Normalize the omitted donor's
# five samples separately and check only the direction of M1 vs. M0.
check_omitted_donor <- function(i) {
  fit <- two_donor[[i]]
  left_out <- DESeq2::estimateSizeFactors(dds[, dds$Donor == i])
  n <- DESeq2::counts(left_out, normalized = TRUE)
  stopifnot(identical(rownames(n), fit$gene_id))

  change <- n[, left_out$Polarization == "M1"] - n[, left_out$Polarization == "M0"]
  chosen <- fit$selected
  observed <- sign(change[chosen])
  estimated <- sign(fit$effect[chosen])

  stopifnot(all(is.finite(observed)), all(estimated != 0))

  data.frame(
    omitted_donor = i,
    genes_from_other_two = sum(chosen),
    same = sum(observed == estimated),
    opposite = sum(observed == -estimated),
    tied = sum(observed == 0),
    percent_same = round(100 * mean(observed == estimated), 1)
  )
}

omitted <- do.call(rbind, lapply(donors, check_omitted_donor))
stopifnot(all(omitted$same + omitted$opposite + omitted$tied == omitted$genes_from_other_two))
print(omitted)

# ---- Keep all three donors but use only the six M0 and M1 samples ----

# This changes which samples contribute to normalization and dispersion
# estimates. Compare the gene lists and the estimated directions separately.
paired_only <- refit(dds$Polarization %in% c("M0", "M1"))
print(table(full = full_list, pairs_only = paired_only$selected))
print(table(same_direction_in_six_samples = same_direction(paired_only)[full_list]))
