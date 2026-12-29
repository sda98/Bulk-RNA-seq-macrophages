# ============================================================
# 04b_donor_consistency.R
# Compare M1 with M0 within each donor in GSE162698.
# Run from the project root after scripts 01, 03 and 04.
# The repeated axes use ggplot2 3.5.0 or later, as in script 02.
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698
#
# Inputs
#   metadata                 Sample IDs, donors and conditions from 01
#   study_normalized_counts  DESeq2-normalized counts from 03
#   deseq_tbl                M1 vs M0 results and selection flag from 04
#
# Outputs
#   donor_pairs and by_gene in the R session
#   figures/macrophage_donor_comparison.png
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

if (!exists("metadata") || !is.data.frame(metadata) ||
    !exists("study_normalized_counts") || !exists("deseq_tbl")) {
  stop("Run scripts 01, 03 and 04 in the same R session before this script.")
}


# ---- Match each selected gene to its six M0 and M1 samples ----

stopifnot(
  is.logical(deseq_tbl$selected), !anyNA(deseq_tbl$selected),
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
  all(is.finite(genes$log2FoldChange)), all(genes$log2FoldChange != 0)
)

# Use gene and sample IDs so row and column positions cannot change the pairs.
nc <- study_normalized_counts[
  as.character(genes$gene_id), rownames(samples), drop = FALSE
]
colnames(nc) <- pair_ids
stopifnot(all(is.finite(nc)), all(nc >= 0))


# ---- Compare each pair with the direction estimated in script 04 ----

# Each row holds the two normalized counts for one gene in one donor.
# Use the sign of the original DESeq2 estimate. No new cutoff is applied.
# Equal counts, including two zeros, provide no direction.
donor_pairs <- data.frame(
  gene_id = as.character(genes$gene_id),
  gene = genes$SYMBOL_clean,
  log2FC = genes$log2FoldChange,
  nc
) %>%
  pivot_longer(
    cols = all_of(pair_ids),
    names_to = c("donor", ".value"),
    names_sep = "_"
  ) %>%
  mutate(result = case_when(
    M1 == M0 ~ "Tie",
    sign(M1 - M0) == sign(log2FC) ~ "Match",
    TRUE ~ "Opposite"
  ))

stopifnot(all(table(donor_pairs$gene_id, donor_pairs$donor) == 1L))

# The same donors contributed to the DESeq2 model. This check is descriptive.
by_gene <- donor_pairs %>%
  group_by(gene_id) %>%
  summarise(
    matches = sum(result == "Match"),
    ties = sum(result == "Tie"),
    .groups = "drop"
  )

print(table(matches = by_gene$matches, ties = by_gene$ties))
print(with(donor_pairs, table(donor, result)))

finding <- sprintf(
  "%s of %s selected genes changed in the same direction in all three donors",
  format(sum(by_gene$matches == 3), big.mark = ","),
  format(nrow(by_gene), big.mark = ",")
)
message(finding, sprintf(" (%.1f%%).", 100 * mean(by_gene$matches == 3)))


# ---- Show three examples of the observed patterns ----

# Use Entrez IDs to identify the three genes even if symbols are duplicated.
example_ids <- c(CXCL10 = "3627", FABP3 = "2170", IRF4 = "3662")
examples <- donor_pairs %>%
  dplyr::filter(gene_id %in% example_ids) %>%
  mutate(
    gene = factor(gene, levels = names(example_ids)),
    donor = sub("^D", "Donor ", donor)
  )

# Only the plotted counts need to be positive for the log scale.
stopifnot(
  nrow(examples) == 9L,
  all(example_ids[as.character(examples$gene)] == examples$gene_id),
  all(table(examples$gene, examples$donor) == 1L),
  all(examples$M0 > 0), all(examples$M1 > 0)
)

points_df <- examples %>%
  pivot_longer(c(M0, M1), names_to = "condition", values_to = "count")


# ---- Plot the paired measurements using the PCA colors and donor shapes ----

# Opaque equivalents of the red and blue PCA fills at 70% opacity on white.
# This keeps each connecting line from showing through its endpoints.
condition_colors <- c(M0 = "#FF4D4D", M1 = "#4D4DFF")
donor_shapes <- c("Donor 1" = 21, "Donor 2" = 22, "Donor 3" = 24)

p <- ggplot(examples, aes(y = donor)) +
  geom_segment(aes(x = M0, xend = M1, yend = donor),
               color = "grey55", linewidth = 0.8) +
  geom_point(data = points_df, aes(x = count, fill = condition, shape = donor),
             color = "black", stroke = 0.5, size = 5.5) +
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
  facet_wrap(~ gene, ncol = 1, axes = "all_x", axis.labels = "all_x") +
  labs(
    title = "Gene expression in M0 and M1 macrophages",
    subtitle = finding,
    x = "DESeq2-normalized counts (log\u2081\u2080 scale)",
    y = NULL, fill = NULL
  ) +
  theme_classic(base_family = "sans") +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 33, hjust = 0.5),
    plot.subtitle = element_text(size = 20, hjust = 0.5),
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

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
ggsave("figures/macrophage_donor_comparison.png", plot = p,
       width = 12, height = 10, units = "in", dpi = 600,
       bg = "white", device = ragg::agg_png)

if (interactive()) print(p)
