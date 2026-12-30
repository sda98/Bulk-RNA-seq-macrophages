# ============================================================================
# 05 | Did M1 and M0 differ in the same direction for all three donors?
#
# For each gene selected in script 04, check whether the condition with
# higher expression in the DESeq2 model also had the higher normalized
# count in each donor.
#
# Inputs
#   metadata                 Donor and condition for each sample.
#   study_normalized_counts  Normalized read counts for all genes in all
#                            15 samples.
#   deseq_tbl                M1 vs. M0 log2 fold changes, gene annotations
#                            and the selected column from script 04.
#
# Main objects in R
#   paired_counts  One row per gene and one column per sample. The columns
#                  contain normalized counts for donors 1, 2 and 3 in pairs
#                  (D1_M0, D1_M1, D2_M0, D2_M1, D3_M0, D3_M1).
#   donor_pairs    Three rows per gene, one for each donor. M0 and M1 hold
#                  that donor's normalized counts. All three rows share the
#                  same DESeq2 log2 fold change. The result column records
#                  Match, Opposite or Tie for each donor.
#   by_gene        One row per gene. The matches, opposite and ties columns
#                  count how many donors fall into each category.
#   example_ids    Entrez IDs for the three genes shown in the figure.
#   donor_plot     Each line connects one donor's M0 and M1 counts for one gene.
#
# Files written
#   results/donor_pairs.csv
#   results/donor_consistency.csv
#   results/macrophage_donor_comparison.png
# ============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)

# ---- Identify the genes to compare across donors ----

# Script 04 sets selected to TRUE for genes with evidence that expression
# in M1 is more than twice or less than half the M0 level (adjusted P <= 0.01).
stopifnot(
  # Every gene must have a TRUE or FALSE value, with at least one TRUE.
  is.logical(deseq_tbl$selected),
  !anyNA(deseq_tbl$selected),
  any(deseq_tbl$selected),

  # Check for duplicate gene IDs in deseq_tbl and the count matrix.
  # Each column of the count matrix must have a unique sample ID.
  !anyDuplicated(deseq_tbl$gene_id),
  !anyDuplicated(rownames(study_normalized_counts)),
  !anyDuplicated(colnames(study_normalized_counts))
)

genes <- deseq_tbl[deseq_tbl$selected, ]

# ---- Pair each donor's M0 and M1 samples ----

# Of the 15 samples, keep the three unstimulated samples (M0) and the
# three exposed to lipopolysaccharide and interferon gamma (M1).
samples <- metadata[metadata$Polarization %in% c("M0", "M1"), ]

# Sort by donor and then by condition to place each donor's M0 and M1
# samples in adjacent rows. D1_M0 and D1_M1 form the first pair.
samples <- samples[order(samples$Donor, samples$Polarization), ]
pair_ids <- paste0("D", samples$Donor, "_", samples$Polarization)

stopifnot(
  # Donors 1, 2 and 3 must each have exactly one M0 and one M1 sample.
  identical(pair_ids, c("D1_M0", "D1_M1", "D2_M0", "D2_M1", "D3_M0", "D3_M1")),

  # Each of the six sample IDs must identify a different column in the
  # normalized count matrix. Each gene retained above must have a row.
  !anyDuplicated(rownames(samples)),
  all(rownames(samples) %in% colnames(study_normalized_counts)),
  all(genes$gene_id %in% rownames(study_normalized_counts)),

  # A finite, nonzero log2 fold change tells us which condition had
  # higher estimated expression for each gene.
  all(is.finite(genes$log2FoldChange)),
  all(genes$log2FoldChange != 0)
)

# Extract the counts in the same gene order as the DESeq2 results and
# the same sample order as the sorted metadata.
paired_counts <- study_normalized_counts[
  as.character(genes$gene_id), rownames(samples), drop = FALSE
]

# Replace sample IDs with donor and condition labels. For example,
# GSM4957511 becomes D1_M0 and GSM4957512 becomes D1_M1.
colnames(paired_counts) <- pair_ids

stopifnot(all(is.finite(paired_counts)), all(paired_counts >= 0))

# ---- Compare each donor's M0 and M1 counts with the group estimate ----

# For each gene, store the original DESeq2 log2 fold change alongside
# the six normalized counts. A positive log2FC means DESeq2 estimated
# higher expression in M1. A negative log2FC means higher expression in M0.
donor_pairs <- data.frame(
  gene_id = as.character(genes$gene_id),
  gene = genes$SYMBOL_clean,
  log2FC = genes$log2FoldChange,
  paired_counts
) %>%
 # Replace the six sample columns with three columns named donor, M0 and M1.
 # Each row now contains the normalized M0 and M1 counts for the same gene
 # in the same donor, allowing direct comparison between conditions.
  pivot_longer(
    cols = all_of(pair_ids),
    names_to = c("donor", ".value"),
    names_sep = "_"
  ) %>%
  # Match     The donor has a higher M1 count when log2FC is positive,
  #           or a higher M0 count when log2FC is negative.
  # Opposite  The donor has a higher count in the condition for which
  #           DESeq2 estimated lower expression.
  # Tie       The donor's M0 and M1 counts are equal, including two zeros.
  mutate(
    result = case_when(
      M1 == M0 ~ "Tie",
      sign(M1 - M0) == sign(log2FC) ~ "Match",
      TRUE ~ "Opposite"
    )
  )

# Check that every gene appears once for donor 1, once for donor 2
# and once for donor 3.
stopifnot(all(table(donor_pairs$gene_id, donor_pairs$donor) == 1L))

# ---- Count how many donors agree with DESeq2 for each gene ----

# The same three donors provided the data for the model and this comparison.
# The summary measures agreement in direction within these three donors.
by_gene <- donor_pairs %>%
  group_by(gene_id, gene) %>%
  summarise(
    matches = sum(result == "Match"),
    opposite = sum(result == "Opposite"),
    ties = sum(result == "Tie"),
    .groups = "drop"
  )

# Each gene should have one summary row, with matches + opposite + ties = 3.
stopifnot(
  nrow(by_gene) == nrow(genes),
  all(by_gene$matches + by_gene$opposite + by_gene$ties == 3L)
)

readr::write_csv(donor_pairs, "results/donor_pairs.csv")
readr::write_csv(by_gene, "results/donor_consistency.csv")

# For each donor, count the genes in each of the three categories.
print(with(donor_pairs, table(donor, result)))

# Divide the number of genes with three matches by the total number
# selected in script 04. Genes with ties count toward the total.
all_three <- sum(by_gene$matches == 3)
finding <- sprintf(
  "%s of %s selected genes showed the same direction in all three donors",
  format(all_three, big.mark = ","),
  format(nrow(by_gene), big.mark = ",")
)
message(finding, sprintf(" (%.1f%%).", 100 * all_three / nrow(by_gene)))

# ---- Compare CXCL10, FABP3 and IRF4 across donors ----

# All three donors had higher CXCL10 counts in M1 and higher FABP3 counts
# in M0. DESeq2 estimated higher IRF4 expression in M1. Only donors 2 and 3
# had higher IRF4 counts in M1.
example_ids <- c(CXCL10 = "3627", FABP3 = "2170", IRF4 = "3662")

# Identify the genes by Entrez ID and use their symbols as panel titles.
examples <- donor_pairs %>%
  filter(gene_id %in% example_ids) %>%
  mutate(
    gene = names(example_ids)[match(gene_id, example_ids)],
    gene = factor(gene, levels = names(example_ids)),
    donor = sub("^D", "Donor ", donor)
  )

# Verify that all three donors have M0 and M1 counts for each of the
# three genes chosen for the figure.
# All 18 counts must be greater than zero because zero cannot be
# displayed on a logarithmic axis.
stopifnot(
  nrow(examples) == 9L,
  !anyNA(examples$gene),
  all(table(examples$gene, examples$donor) == 1L),
  all(examples$M0 > 0),
  all(examples$M1 > 0)
)

# Store M0 and M1 counts in separate rows for each gene and donor.
# The count column determines each point's position on the x-axis,
# while the condition column determines its color (red for M0, blue for M1).
points_df <- examples %>%
  pivot_longer(c(M0, M1), names_to = "condition", values_to = "count")

# ---- Plot normalized counts for CXCL10, FABP3 and IRF4 ----

condition_colors <- c(M0 = "#FF4D4D", M1 = "#4D4DFF")
donor_shapes <- c("Donor 1" = 21, "Donor 2" = 22, "Donor 3" = 24)

# A blue point to the right of the red point means the donor had a higher
# count in M1. Each step between labeled ticks represents a tenfold change.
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
