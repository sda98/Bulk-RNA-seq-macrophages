# ============================================================================
# 05 | Did each donor show the direction of change estimated for the group?
#
# Inputs
#   01 supplies metadata.
#   03 supplies study_normalized_counts.
#   04 supplies deseq_tbl.
#
# Main objects in R
#   donor_pairs holds one M0 and M1 comparison per selected gene and donor.
#   by_gene counts matching directions, opposite directions and ties.
#   example_ids identifies the three genes shown here and labeled in 06.
#
# Files written
#   results/donor_pairs.csv
#   results/donor_consistency.csv
#   results/macrophage_donor_comparison.png
# ============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)

# ---- Match each selected gene to the six M0 and M1 samples ----

stopifnot(
  is.logical(deseq_tbl$selected),
  !anyNA(deseq_tbl$selected),
  any(deseq_tbl$selected),
  !anyDuplicated(deseq_tbl$gene_id),
  !anyDuplicated(rownames(study_normalized_counts)),
  !anyDuplicated(colnames(study_normalized_counts))
)

genes <- deseq_tbl[deseq_tbl$selected, ]
samples <- metadata[metadata$Polarization %in% c("M0", "M1"), ]
samples <- samples[order(samples$Donor, samples$Polarization), ]

# Require one M0 and one M1 sample per donor.
pair_ids <- paste0("D", samples$Donor, "_", samples$Polarization)

stopifnot(
  identical(pair_ids, c("D1_M0", "D1_M1", "D2_M0", "D2_M1", "D3_M0", "D3_M1")),
  !anyDuplicated(rownames(samples)),
  all(rownames(samples) %in% colnames(study_normalized_counts)),
  all(genes$gene_id %in% rownames(study_normalized_counts)),
  all(is.finite(genes$log2FoldChange)),
  all(genes$log2FoldChange != 0)
)

# Extract normalized M0 and M1 counts for all selected genes.
paired_counts <- study_normalized_counts[
  as.character(genes$gene_id), rownames(samples), drop = FALSE
]

# Label each sample by donor and condition (e.g., D1_M0).
colnames(paired_counts) <- pair_ids

stopifnot(all(is.finite(paired_counts)), all(paired_counts >= 0))

# ---- Compare individual donor responses with the DESeq2 estimate ----

# Combine gene annotations, unshrunken log2 fold changes
# and normalized counts into one table.
donor_pairs <- data.frame(
  gene_id = as.character(genes$gene_id),
  gene = genes$SYMBOL_clean,
  log2FC = genes$log2FoldChange,
  paired_counts
) %>%
  # Create one row per gene and donor, with separate M0 and M1 columns.
  pivot_longer(
    cols = all_of(pair_ids),
    names_to = c("donor", ".value"),
    names_sep = "_"
  ) %>%
  # Compare the direction of change within each donor with the
  # overall direction estimated by DESeq2. Classify equal counts as ties.
  mutate(
    result = case_when(
      M1 == M0 ~ "Tie",
      sign(M1 - M0) == sign(log2FC) ~ "Match",
      TRUE ~ "Opposite"
    )
  )

# Verify that each gene has exactly one comparison per donor.
stopifnot(all(table(donor_pairs$gene_id, donor_pairs$donor) == 1L))

# ---- Summarize the three comparisons for each gene ----

# This comparison is descriptive because the same three donors
# contributed to the DESeq2 model.
by_gene <- donor_pairs %>%
  group_by(gene_id, gene) %>%
  summarise(
    matches = sum(result == "Match"),
    opposite = sum(result == "Opposite"),
    ties = sum(result == "Tie"),
    .groups = "drop"
  )

# With three donors, every selected gene should have exactly three comparisons.

stopifnot(
  nrow(by_gene) == nrow(genes),
  all(by_gene$matches + by_gene$opposite + by_gene$ties == 3L)
)

readr::write_csv(donor_pairs, "results/donor_pairs.csv")

readr::write_csv(by_gene, "results/donor_consistency.csv")

print(with(donor_pairs, table(donor, result)))
all_three <- sum(by_gene$matches == 3)
finding <- sprintf(
  "All three donors matched the model's direction for %s of %s selected genes",
  format(all_three, big.mark = ","),
  format(nrow(by_gene), big.mark = ",")
)
message(finding, sprintf(" (%.1f%%).", 100 * all_three / nrow(by_gene)))

# ---- Choose three genes to illustrate the results ----

# CXCL10 was higher and FABP3 lower in M1 across all three donors.
# IRF4 was higher in M1 for donors 2 and 3 but lower for donor 1.
# Use Entrez IDs to avoid ambiguity from duplicated gene symbols.
example_ids <- c(CXCL10 = "3627", FABP3 = "2170", IRF4 = "3662")
examples <- donor_pairs %>%
  filter(gene_id %in% example_ids) %>%
  mutate(
    gene = names(example_ids)[match(gene_id, example_ids)],
    gene = factor(gene, levels = names(example_ids)),
    donor = sub("^D", "Donor ", donor)
  )

# Only the plotted counts need to be positive for the log scale.

stopifnot(
  nrow(examples) == 9L,
  !anyNA(examples$gene),
  all(table(examples$gene, examples$donor) == 1L),
  all(examples$M0 > 0),
  all(examples$M1 > 0)
)

points_df <- examples %>%
  pivot_longer(c(M0, M1), names_to = "condition", values_to = "count")

# ---- Plot the paired measurements using the PCA colors and donor shapes ----

# Opaque equivalents of the red and blue PCA fills at 70% opacity on white.
# This keeps each connecting line from showing through its endpoints.
condition_colors <- c(M0 = "#FF4D4D", M1 = "#4D4DFF")
donor_shapes <- c("Donor 1" = 21, "Donor 2" = 22, "Donor 3" = 24)

donor_plot <- ggplot(examples, aes(y = donor)) +
  geom_segment(
    aes(x = M0, xend = M1, yend = donor),
    color = "grey55", linewidth = 0.8
  ) +
  geom_point(
    data = points_df,
    aes(x = count, fill = condition, shape = donor),
    color = "black", stroke = 0.5, size = 5.5
  ) +
  scale_fill_manual(
    values = condition_colors,
    labels = c(M0 = "M0 (unstimulated)", M1 = "M1 (LPS + IFN-\u03b3)")
  ) +
  scale_shape_manual(values = donor_shapes, guide = "none") +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  scale_y_discrete(limits = rev(names(donor_shapes))) +
  scale_x_log10(
    breaks = 10^(0:6), labels = scales::label_comma(accuracy = 1),
    expand = expansion(mult = 0.04)
  ) +
  expand_limits(x = c(1, 1e6)) +
  facet_wrap(~gene, ncol = 1, axes = "all_x", axis.labels = "all_x") +
  labs(
    title = "Gene expression in M0 and M1 macrophages",
    subtitle = finding,
    x = "DESeq2-normalized counts (log\u2081\u2080 scale)",
    y = NULL, fill = NULL
  ) +
  theme_classic(base_family = "sans") +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 30, hjust = 0.5),
    plot.subtitle = element_text(size = 19, hjust = 0.5),
    legend.position = "top",
    legend.location = "plot",
    legend.text = element_text(size = 18, color = "black"),
    legend.key.size = grid::unit(26, "pt"),
    legend.margin = margin(t = 2, b = 2),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold.italic", size = 25, color = "black"),
    axis.title.x = element_text(face = "bold", size = 25, margin = margin(t = 9)),
    axis.text.x = element_text(size = 16, color = "black", margin = margin(t = 3)),
    axis.text.y = element_text(size = 18, color = "black", margin = margin(r = 6)),
    axis.line = element_line(linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.4),
    panel.spacing = grid::unit(0.7, "lines"),
    plot.margin = margin(10, 22, 10, 22)
  )

ggsave(
  "results/macrophage_donor_comparison.png",
  plot = donor_plot,
  width = 12, height = 10, units = "in",
  dpi = 600, device = ragg::agg_png, bg = "white"
)
