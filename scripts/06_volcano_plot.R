# ============================================================================
# 06 | Which genes differ in expression between M1 and M0, and by how much?
#
# Inputs
#   deseq_tbl     Gene annotations, log2 fold changes, adjusted P values
#                 and differential expression results from script 04.
#   padj_cutoff   Adjusted P value cutoff of 0.01 used to identify
#                 differentially expressed genes in script 04.
#   example_ids   Entrez IDs for CXCL10, FABP3 and IRF4, the three genes
#                 shown in the donor comparison in script 05.
#
# Main objects in R
#   volcano_data  One row per gene with a finite adjusted P value,
#                 including genes above and below the significance cutoff.
#   label_df      Subset of genes labeled on the volcano plot based on
#                 their absolute shrunken log2 fold changes, adjusted
#                 P values or inclusion in the donor comparison.
#   volcano_plot  Scatter plot of shrunken log2 fold changes (x-axis)
#                 against -log10 of adjusted P values (y-axis).
#
# Files written
#   results/volcano_plot.png
# ============================================================================

library(dplyr)
library(ggplot2)

# ---- Keep genes with an adjusted P value ----

# Exclude genes with missing or infinite adjusted P values.
# Plot non-selected genes (gray) first so selected genes (red and blue)
# remain visible where points overlap.
volcano_data <- deseq_tbl %>%
  filter(is.finite(padj)) %>%
  arrange(selected)

stopifnot(
  all(volcano_data$padj > 0),
  all(is.finite(volcano_data$log2FC_shrunk))
)

# ---- Select genes to label on the volcano plot ----

# Apply the following criteria separately to genes with higher and lower
# expression in M1 relative to M0.
#
# Label the two genes with the largest absolute shrunken log2 fold changes
# and the gene with the smallest adjusted P value in each group.
# Include all genes tied for these positions.
#
# Also label CXCL10, FABP3 and IRF4 for comparison with the donor plot
# in script 05. Label each gene only once.
label_df <- volcano_data %>%
  filter(selected) %>%
  group_by(result_group) %>%
  filter(
    min_rank(desc(abs(log2FC_shrunk))) <= 2 |
      padj == min(padj) |
      gene_id %in% example_ids
  ) %>%
  ungroup()

# ---- Create the volcano plot for M1 vs. M0 ----

# Each point represents one gene.
# The x-axis shows the shrunken log2 fold change in M1 relative to M0.
# The y-axis shows -log10 of the adjusted P value from the DESeq2 test.
#
# Colors follow the gene classification from script 04.
# Red indicates higher expression in M1, blue indicates lower expression
# and gray indicates genes that did not meet the selection criteria.
#
# The vertical line marks a log2 fold change of zero.
# The horizontal line marks the adjusted P value cutoff.
edge <- max(abs(volcano_data$log2FC_shrunk)) + 2
label_offset <- sign(label_df$log2FC_shrunk) * edge - label_df$log2FC_shrunk

volcano_plot <- ggplot(volcano_data, aes(log2FC_shrunk, -log10(padj))) +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.8) +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dotted", linewidth = 0.8) +
  geom_point(aes(fill = result_group), size = 2.5, shape = 21, color = "black") +
  ggrepel::geom_label_repel(
    data = label_df,
    aes(
      label = SYMBOL_clean,
      fill = ifelse(result_group == "Higher", "up_label", "down_label")
    ),
    color = "black", show.legend = FALSE,
    box.padding = 0.7,
    point.padding = 0,
    segment.color = "black",
    segment.size = 0.4,
    max.overlaps = Inf,
    max.iter = 5000,
    size = 6,
    fontface = "bold.italic",
    direction = "y",
    nudge_x = label_offset,
    seed = 98,
    ylim = c(-log10(padj_cutoff), NA)
  ) +
  scale_fill_manual(
    name = NULL,
    values = c(
      Higher = "#FF3333", Lower = "#3399FF", Other = "grey50",
      up_label = scales::alpha("lightpink", 0.7),
      down_label = scales::alpha("lightblue", 0.7)
    ),
    breaks = c("Higher", "Lower", "Other"),
    labels = c("Higher in M1", "Lower in M1", "Did not meet cutoff")
  ) +
  scale_x_continuous(
    limits = c(-edge, edge),
    breaks = scales::breaks_width(5),
    expand = expansion(mult = 0.1)
  ) +
  scale_y_continuous(breaks = scales::breaks_width(10)) +
  labs(
    title = "Differential gene expression in M1 vs. M0",
    x = "Shrunken log\u2082 fold change (M1 vs. M0)",
    y = expression(-log[10](italic(P)[adj]))
  ) +
  theme_classic(base_family = "sans") +
  theme(
    axis.title = element_text(size = 23, face = "bold", color = "black"),
    axis.text = element_text(size = 22, color = "black"),
    legend.position = "top",
    legend.text = element_text(size = 18, color = "black"),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 30, hjust = 0.5)
  )

ggsave(
  "results/volcano_plot.png",
  plot = volcano_plot,
  width = 12, height = 10, units = "in",
  dpi = 600, device = ragg::agg_png, bg = "white"
)
