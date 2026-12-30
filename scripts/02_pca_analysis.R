# ============================================================================
# 02 | How do gene expression profiles vary across donors and conditions?
#
# Inputs from script 01
#   dds            DESeq2 dataset with raw counts for all 15 samples.
#   metadata       Donor and polarization condition for each sample.
#   gene_info      Ensembl IDs, gene symbols and names for each Entrez ID.
#
# Main objects in R
#   vsd            Gene expression values after variance stabilization.
#   pca            PCA results, including sample scores and gene loadings.
#   pc_variance    Percentage of total variance explained by each component.
#   pca_data       Scores on PC1 to PC4, donor and condition for each sample.
#   load_wide      Signed loadings on PC1 to PC4 for all 500 genes.
#   top_loadings   Ten genes with the largest absolute loadings per component.
#
# Files written
#   results/PC1_vs_PC2.png
#   results/PC3_vs_PC4.png
#   results/PC_loadings.csv
#   results/PC_loadings.png
# ============================================================================

library(DESeq2)
library(dplyr)
library(ggplot2)
library(patchwork)
library(tidytext)
library(tidyr)

# ---- Select the 500 most variable genes for PCA ----

# Apply a variance-stabilizing transformation (VST) to make variability
# comparable across genes with different expression levels. This approach reduces
# the likelihood of selecting genes for PCA simply because they have
# higher average read counts.
vsd <- vst(dds, blind = TRUE)

# Select the 500 genes whose transformed expression varies most across samples.
gene_variance <- matrixStats::rowVars(assay(vsd))
top_rows <- order(gene_variance, decreasing = TRUE)[1:500]

# ---- Run principal component analysis (PCA) on all 15 samples ----

# Arrange samples in rows and genes in columns for PCA.
# Calculate the average VST-transformed expression of each gene across all 15 samples.
# Subtract this average from each individual expression value for that gene.
pca <- prcomp(t(assay(vsd)[top_rows, ]), center = TRUE, scale. = FALSE)

# For each component, calculate the percentage of variance it explains
# across the 500 genes used for PCA.
pc_variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)

# Check that sample IDs match row by row between pca$x and metadata
# to prevent assigning the wrong donor or polarization condition
# to a sample in the PCA plots.
stopifnot(identical(rownames(pca$x), rownames(metadata)))
pca_data <- data.frame(Sample = rownames(pca$x), pca$x[, 1:4], metadata)

# ---- Assign colors to polarization conditions and shapes to donors ----

pca_colors <- c(
  "M0" = "red",
  "M1" = "blue",
  "M2 (IL10)" = "purple",
  "M2 (IL4)" = "darkgreen",
  "TAM-like" = "gold"
)
pca_donor_shapes <- c("1" = 21, "2" = 22, "3" = 24)

# Use identical marker sizes, fills and outlines in the plots and legends.
pca_markers <- geom_point(
  aes(shape = Donor, fill = Polarization),
  size = 5.5, stroke = 0.5, color = "black", alpha = 0.7
)

# Arrange the legend with one row per condition and one column per donor.
legend_df <- expand.grid(
  Donor = levels(pca_data$Donor),
  Polarization = levels(pca_data$Polarization)
)

legend_panel <- ggplot(legend_df, aes(Donor, Polarization)) +
  pca_markers +
  scale_fill_manual(values = pca_colors) +
  scale_shape_manual(values = pca_donor_shapes) +
  scale_x_discrete(position = "top") +
  coord_fixed(ratio = 1.5) +
  labs(x = "Donor", y = NULL) +
  theme_minimal(base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x.top = element_text(
      size = 21, color = "black", margin = margin(b = -2)
    ),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.x.top = element_text(
      size = 18, color = "black", face = "bold", margin = margin(b = 8)
    ),
    legend.position = "none"
  )

# ---- Plot sample positions on PC1 vs. PC2 and PC3 vs. PC4 ----

# Each point shows one sample's scores on the two components plotted.
# Axis labels show the percentage of variance each component explains.
plot_pc_pair <- function(x_pc, y_pc) {
  positions <- data.frame(
    x = pca$x[, x_pc],
    y = pca$x[, y_pc],
    Donor = pca_data$Donor,
    Polarization = pca_data$Polarization
  )

  panel <- ggplot(positions, aes(x, y)) +
    pca_markers +
    scale_fill_manual(values = pca_colors) +
    scale_shape_manual(values = pca_donor_shapes) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 6)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 5)) +
    labs(
      x = sprintf("PC%d: %.1f%%", x_pc, pc_variance[x_pc]),
      y = sprintf("PC%d: %.1f%%", y_pc, pc_variance[y_pc])
    ) +
    theme_classic(base_family = "sans") +
    theme(
      axis.text = element_text(size = 22, color = "black"),
      axis.title.y = element_text(size = 22, face = "bold"),
      axis.title.x = element_text(size = 22, face = "bold", margin = margin(t = 15)),
      legend.position = "none"
    ) +
    # Use equal axis units to preserve distances in the two-dimensional plot.
    coord_fixed()

  (panel | legend_panel) + plot_layout(widths = c(6, 1))
}

PC1_vs_PC2 <- plot_pc_pair(1, 2)
PC3_vs_PC4 <- plot_pc_pair(3, 4)

ggsave(
  "results/PC1_vs_PC2.png",
  plot = PC1_vs_PC2,
  width = 8, height = 7, units = "in",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

ggsave(
  "results/PC3_vs_PC4.png",
  plot = PC3_vs_PC4,
  width = 8, height = 7, units = "in",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# ---- Save gene annotations and signed loadings for PC1 to PC4 ----

# A loading is the weight assigned to a gene when calculating a sample's
# score on a principal component. Keep the sign of each loading in the CSV.
pcs <- c("PC1", "PC2", "PC3", "PC4")
load_wide <- as.data.frame(pca$rotation[, pcs]) %>%
  tibble::rownames_to_column("gene_id") %>%
  left_join(gene_info, by = "gene_id") %>%
  dplyr::select(gene_id, ENSEMBL, SYMBOL, GENENAME, SYMBOL_clean, all_of(pcs))

# Check that adding gene annotations preserved all Entrez IDs and their order.
stopifnot(identical(load_wide$gene_id, rownames(pca$rotation)))

readr::write_csv(load_wide, "results/PC_loadings.csv")

# ---- Plot the 10 genes with the largest absolute loadings per component ----

# Rank genes by absolute loading so the sign does not affect selection.
# Break ties by Entrez ID to keep exactly 10 genes per panel.
top_loadings <- load_wide %>%
  dplyr::select(gene_id, SYMBOL_clean, all_of(pcs)) %>%
  pivot_longer(all_of(pcs), names_to = "PC", values_to = "loading") %>%
  mutate(abs_loading = abs(loading)) %>%
  group_by(PC) %>%
  arrange(desc(abs_loading), gene_id, .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  # Add the Entrez ID to labels that appear more than once in the same panel.
  add_count(PC, SYMBOL_clean, name = "label_count") %>%
  mutate(
    label = if_else(label_count == 1, SYMBOL_clean, paste(SYMBOL_clean, gene_id)),
    label = reorder_within(label, abs_loading, PC)
  )

loadings_plot <- ggplot(top_loadings, aes(label, abs_loading)) +
  geom_col(fill = "#4E79A7", color = "black", linewidth = 0.35, width = 0.75) +
  coord_flip() +
  facet_wrap(~PC, scales = "free_y", axes = "all_x", axis.labels = "all_x") +
  scale_x_reordered() +
  labs(
    title = "Top 10 genes by absolute loading per PC",
    x = "Genes",
    y = "Absolute loading"
  ) +
  theme_classic(base_family = "sans") +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 30, hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", color = "black", size = 25),
    axis.title.x = element_text(face = "bold", size = 25, margin = margin(t = 9)),
    axis.title.y = element_text(face = "bold", color = "black", size = 25),
    axis.text.x = element_text(color = "black", size = 18),
    axis.text.y = element_text(color = "black", face = "italic", size = 18),
    axis.line = element_line(linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.4),
    panel.spacing = grid::unit(0.9, "lines")
  )

ggsave(
  "results/PC_loadings.png",
  plot = loadings_plot,
  width = 12, height = 10, units = "in",
  dpi = 600, device = ragg::agg_png, bg = "white"
)
