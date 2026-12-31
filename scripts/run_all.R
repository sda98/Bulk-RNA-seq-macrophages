# Run from the repository folder in a fresh R session.
# Install the packages listed in the README first.

source("scripts/01_load_data_create_dds.R")
source("scripts/02_pca_analysis.R")
source("scripts/03_normalized_counts_table.R")
source("scripts/04_differential_expression_deseq2.R")
source("scripts/05_donor_consistency.R")
source("scripts/06_volcano_plot.R")
source("scripts/07_go_enrichment_gprofiler.R")
source("scripts/08_pathway_enrichment_gprofiler.R")
