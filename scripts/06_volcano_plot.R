# ============================================================
# 06_volcano_plot.R
# Purpose:
#   - Build volcano plot for DESeq2 results (M1 vs M0) with labeled top 10 up- and top 10 downregulated genes
#
# Inputs (expected to already exist in environment):
#   - deseq_tbl (Annotated DESeq2 output table created in 04_differential_expression_deseq2.R)
#
# Output files:
#   - volcano_plot.png
# ============================================================


# ---- Libraries ----

library(ggplot2)
library(dplyr)
library(scales)
library(ggrepel)
library(ragg)


# ============================================================
# Prepare volcano plot data
# ============================================================

## Ensuring log2FC and Padj are numeric

deseq_volcano <- deseq_tbl %>%
  filter(is.finite(padj)) %>%
  mutate(
    diffexpressed = case_when(
      selected & log2FoldChange > 0 ~ "Upregulated in M1",
      selected & log2FoldChange < 0 ~ "Downregulated in M1",
      TRUE ~ "No significant change"
    )
  )

label_df <- deseq_volcano %>%
  filter(selected) %>%
  group_by(diffexpressed) %>%
  filter(
    min_rank(desc(abs(log2FC_shrunk))) <= 2 |
    padj == min(padj) |
    SYMBOL_clean %in% c("CXCL10", "FABP3", "IRF4")
  ) %>%
  ungroup()

edge <- max(abs(deseq_volcano$log2FC_shrunk)) + 2

# ============================================================
# Volcano plot
# ============================================================

volcano_plot <- ggplot(
  deseq_volcano,
  aes(x = log2FC_shrunk, y = -log10(padj))
) +
  geom_point(size = 2.5, shape = 21, color = "black", fill = NA) +
  geom_point(data = subset(deseq_volcano, diffexpressed == "Upregulated in M1"),
             size = 2.5, shape = 21, color = "black", fill = "#FF3333") +
  geom_point(data = subset(deseq_volcano, diffexpressed == "Downregulated in M1"),
             size = 2.5, shape = 21, color = "black", fill = "#3399FF") +
  geom_point(data = subset(deseq_volcano, diffexpressed == "No significant change"),
             size = 2.5, shape = 21, color = "black", fill = "grey50") +
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dotted",
           color = "black", linewidth = 1) +
  geom_hline(yintercept = -log10(padj_cutoff),
           linetype = "dotted", color = "black", linewidth = 1) +
  ggrepel::geom_label_repel(
    data = label_df,
    aes(
      label = SYMBOL_clean,
      fill  = ifelse(log2FoldChange > 0, "up", "down")
    ),
    color = "black",
    box.padding = 0.7,
    point.padding = 0,
    segment.color = "black",
    segment.size = 0.4,
    max.overlaps = Inf,
    max.iter = 5000,
    size = 6,
    fontface = "bold.italic",
    direction = "y",
    nudge_x = sign(label_df$log2FC_shrunk) * edge -
      label_df$log2FC_shrunk,
    seed = 98,
    ylim = c(-log10(padj_cutoff), NA),
    segment.curvature = 0,
    segment.angle = 90
  ) +
  scale_fill_manual(
    values = c(
      "up"   = scales::alpha("lightpink", 0.7),
      "down" = scales::alpha("lightblue", 0.7)
    ),
    guide = "none"
  ) +
  scale_x_continuous(
  limits = c(-edge, edge),
  breaks = scales::breaks_width(5),
  expand = expansion(mult = 0.1)
) +
  scale_y_continuous(
  breaks = scales::breaks_width(10)
) +
  labs(
    x = "log\u2082 fold change (M1 vs. M0)",
    y = expression("-log"[10]*"(P"[adj]*")"),
    title = "Differential gene expression in M1 vs. M0") +
  theme(
    axis.title = element_text(size = 24, face = "bold", color ="black"),
    axis.text = element_text(size = 28, color = "black"),
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black", size = 32, 
                              margin = margin(b = 40, unit = "pt"))
  )

ggsave("results/volcano_plot.png", plot = volcano_plot,
       width = 12, height = 10, units = "in", dpi = 600, device = ragg::agg_png)
