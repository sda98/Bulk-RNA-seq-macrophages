# ============================================================================
# 06 | How large are the M1 vs. M0 differences and how strong is the evidence?
#
# Inputs
#   04 supplies deseq_tbl and padj_cutoff.
#   05 supplies example_ids.
#
# Main objects in R
#   volcano_data contains genes with a finite adjusted P value.
#   label_df contains the genes labeled in volcano_plot.
#
# Files written
#   results/volcano_plot.png
# ============================================================================

library(dplyr)
library(ggplot2)

# ---- Keep genes with an adjusted P value ----

# The y-axis needs a finite adjusted P. Draw gray points first so they
# cannot cover the genes that passed the test in script 04.
volcano_data <- deseq_tbl %>%
  filter(is.finite(padj)) %>%
  arrange(selected)

stopifnot(
  all(volcano_data$padj > 0),
  all(is.finite(volcano_data$log2FC_shrunk))
)

# ---- Choose labels by the same rules in both directions ----

# Within each direction, label the two largest absolute shrunken changes
# and the lowest adjusted P, including ties. Also label the examples from 05.
# A gene selected by two rules still gets only one label.
label_df <- volcano_data %>%
  filter(selected) %>%
  group_by(result_group) %>%
  filter(
    min_rank(desc(abs(log2FC_shrunk))) <= 2 |
      padj == min(padj) |
      gene_id %in% example_ids
  ) %>%
  ungroup()

# ---- Plot effect size against statistical evidence ----

# Color indicates the direction of the original estimate. The x-axis uses
# shrunken estimate. Zero corresponds to an estimated M1/M0 ratio of 1.
edge <- max(abs(volcano_data$log2FC_shrunk)) + 2
label_offset <- sign(label_df$log2FC_shrunk) * edge - label_df$log2FC_shrunk

volcano_plot <- ggplot(volcano_data, aes(log2FC_shrunk, -log10(padj))) +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.8) +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dotted", linewidth = 0.8) +
  geom_point(aes(fill = result_group), size = 2.5, shape = 21, color = "black") +
  # Move labels toward the outer edges and above the horizontal cutoff.
  # Use the same rule for every label and a fixed seed for reproducibility.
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
