# How differently do our immune cells respond to inflammation?

Two people can develop the same infection and experience very different symptoms. Part of this difference comes from [how their immune systems respond](https://doi.org/10.1038/s41591-026-04483-7). Inflammation helps us fight infections, but an excessive inflammatory response can also [damage healthy tissues](https://doi.org/10.1007/s00018-013-1479-x).

I was interested in how much of this variation we could observe at the level of individual genes.

To explore this, I reanalyzed [a study of human macrophages](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698), immune cells that help recognize and eliminate invading microorganisms. Researchers exposed macrophages from three donors to the same two inflammatory signals for 24 hours. For each donor, I compared RNA levels between stimulated and unstimulated cells to determine which genes became more or less active.

I wanted to know whether the differences between donors were simply a matter of how strongly their cells responded or whether the same genes could become more active in some donors and less active in others.

One example was *IRF4*, a gene involved in regulating immune responses. When I analyzed all three donors together, I found that *IRF4* was more active in stimulated cells. However, examining each donor separately revealed a different picture.

- For donors 2 and 3, stimulated cells had **over 80 times as much** *IRF4* RNA as unstimulated cells.
- For donor 1, stimulated cells had **less than half as much**.

<p align="center">
  <a href="figures/macrophage_donor_comparison.png"><img src="figures/donor_summary.png" width="650" alt="IRF4 RNA was lower in donor 1 and higher in donors 2 and 3 after stimulation. CXCL10 was higher in all three donors. FABP3 was lower in all three."></a>
</p>

[See the RNA measurements for all three genes](figures/macrophage_donor_comparison.png)

## How often did all three donors agree?

The dataset contained RNA counts for 39,376 genes. I found evidence that stimulation more than doubled RNA levels for 720 genes and reduced them by more than half for 296 others.

**For 999 of those 1,016 genes (98.3%), all three donors showed the same direction of change.** For 15 genes, including *IRF4*, donor 1 showed the opposite pattern. For the other two genes, donor 1 had zero counts in both conditions, so I couldn’t determine a direction.

I used the same three donors to identify the genes and check agreement. The 98.3% describes these samples. It cannot tell us how a fourth donor would respond.

## What would I test next?

For all 15 genes that differed in their direction of response, including *IRF4*, it was donor 1 whose cells responded differently from those of the other two donors.

Each donor contributed only one sample per experimental condition. I would first repeat the experiment with fresh samples from the same donors to determine whether these differences persist over time.

I would then extend the study to a larger group of donors to investigate how common these differences are and whether the same genes tend to respond together.

<details>
<summary><strong>Which biological processes stood out?</strong></summary>

One of the two inflammatory signals used in this study was [interferon gamma](https://doi.org/10.1038/s41577-018-0029-z), a protein that immune cells release to communicate with one another and coordinate their response to infection.

I wanted to know whether genes known to participate in this response were particularly common among those that became more active after stimulation.

Of the 624 genes I could include in this analysis, **29 were involved in interferon gamma signaling**. For comparison, if I had randomly selected the same number of genes from the 16,073 available for analysis, I would have expected to find **about three** involved in this process.

This finding was consistent with the treatment the cells received. However, the researchers added interferon gamma and lipopolysaccharide (LPS) together, so I could not determine how much each contributed to the observed changes in gene activity.

[Pathway results](figures/Pathways_M1_vs_M0.png) · [Gene Ontology results](figures/GO_M1_vs_M0.png)

</details>

<details>
<summary><strong>Data, methods and supporting figures</strong></summary>

[Hoppstädter and colleagues](https://doi.org/10.1016/j.ebiom.2021.103578) studied five conditions per donor, giving 15 samples in total. I matched the [NCBI read counts](data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv) to a [sample table](data/GSE162698_metadata.csv) I built from the [GEO records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698).

- **Comparing samples.** After variance stabilization, I used the 500 most variable genes in a principal component analysis to see how samples grouped by donor and condition. [PC1 and PC2](figures/PC1_vs_PC2.png) · [PC3 and PC4](figures/PC3_vs_PC4.png) · [Gene loadings](figures/PC_loadings.png)
- **Comparing conditions.** I fit a DESeq2 model to raw counts from all 15 samples, accounting for differences between donors (`~ Donor + Polarization`). I tested whether expression in stimulated cells (M1) was more than twice or less than half the level in unstimulated cells (M0). I used a Benjamini–Hochberg adjusted P value of 0.01 or less. The [volcano plot](figures/volcano_plot.png) shows log₂ fold changes after shrinkage with ashr and adjusted P values from the original test.
- **Checking individual donors.** For each of the 1,016 genes, I compared the normalized M1 and M0 counts within each donor. I counted a match when the direction agreed with the DESeq2 estimate, regardless of the size of the difference. I calculated the *IRF4* ratios by dividing each donor’s normalized M1 count by their M0 count.
- **Identifying biological processes.** Of 19,606 genes with adjusted P values, 16,073 had one-to-one matches between Entrez and Ensembl IDs. I used these genes as the background in g:Profiler (`e114_eg62_p19_9dc92ac8`). I tested genes with higher expression (624) and lower expression (270) separately, using a g:SCS-adjusted P value of 0.001 or less. The figures show up to six terms per group, ranked by adjusted P value.

</details>

<details>
<summary><strong>Run the analysis in R</strong></summary>

Download or clone the repository. Start a fresh R session and set the working directory to the folder containing `data/` and `scripts/`. Both input files are included. Scripts 07 and 08 require internet access for [g:Profiler](https://biit.cs.ut.ee/gprofiler/).

Install any missing packages once.

```r
packages <- c(
  "BiocManager", "ashr", "dplyr", "ggplot2", "ggrepel", "gprofiler2",
  "matrixStats", "patchwork", "ragg", "readr", "scales", "stringr",
  "tibble", "tidyr", "tidytext"
)
to_install <- setdiff(packages, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install)
if (packageVersion("ggplot2") < "3.5.0") install.packages("ggplot2")
BiocManager::install(c("DESeq2", "AnnotationDbi", "org.Hs.eg.db"),
                     update = FALSE, ask = FALSE)
```

Run the [eight scripts](scripts/) in order in the same R session.

```r
source("scripts/01_load_data_create_dds.R")
source("scripts/02_pca_analysis.R")
source("scripts/03_normalized_counts_table.R")
source("scripts/04_differential_expression_deseq2.R")
source("scripts/05_donor_consistency.R")
source("scripts/06_volcano_plot.R")
source("scripts/07_go_enrichment_gprofiler.R")
source("scripts/08_pathway_enrichment_gprofiler.R")
```

The scripts save tables and full-size plots in `results/`. For individual measurements, open `donor_pairs.csv`. For the number of donors who agreed with the group result for each gene, open `donor_consistency.csv`. Database updates can change gene annotations and enrichment results.

</details>

[Sergey Dadoyan](https://github.com/sda98) · [Original study](https://doi.org/10.1016/j.ebiom.2021.103578) · [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698) · [MIT license for the code](LICENSE)
