# How differently do our immune cells respond to inflammation?

Two people can develop the same infection and experience very different symptoms. Part of this difference comes from [how their immune systems respond](https://doi.org/10.1038/s41591-026-04483-7). Inflammation helps us fight infections, but an excessive inflammatory response can also [damage healthy tissues](https://doi.org/10.1007/s00018-013-1479-x).

One way to study differences in immune responses is to expose immune cells from different people to the same inflammatory signals under controlled laboratory conditions.

I reanalyzed [a study of human macrophages](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698), immune cells that help recognize and destroy invading microorganisms. Researchers exposed macrophages from three donors to two signals they would encounter during a bacterial infection. One was a component of certain bacteria (LPS), and the other was a protein released by immune cells (IFN-γ).

After 24 hours, the researchers measured RNA levels in stimulated and unstimulated cells from each donor. I used these measurements to identify genes that became more or less active in response to stimulation.

When I analyzed all three donors together, I found that *IRF4*, a gene involved in regulating immune responses, was more active in stimulated cells. However, the individual measurements showed that this increase occurred in only two of the three donors.

- For donors 2 and 3, stimulated cells had **over 80 times as much** *IRF4* RNA as unstimulated cells.
- For donor 1, stimulated cells had **less than half as much**.

<p align="center">
  <a href="figures/macrophage_donor_comparison.png"><img src="figures/donor_summary.png" width="650" alt="IRF4 RNA was lower in donor 1 and higher in donors 2 and 3 after stimulation. CXCL10 was higher in all three donors. FABP3 was lower in all three."></a>
</p>

[See the RNA measurements for all three genes](figures/macrophage_donor_comparison.png)

## How often did all three donors agree?

Was *IRF4* an exception, or did the overall results conceal similar differences across many other genes?

The dataset contained RNA counts for 39,376 genes. I found evidence that stimulation more than doubled RNA levels for 720 genes and reduced them by more than half for 296 others.

**For 999 of those 1,016 genes (98.3%), all three donors showed the same direction of change.** For 15 genes, including *IRF4*, donor 1 showed the opposite pattern. For the other two genes, donor 1 had zero counts in both conditions, so I couldn’t determine a direction.

Since I identified these genes using data from the same three donors, it remains unclear how many would show the same direction of change in a fourth donor.

## What would I test next?

For all 15 genes that differed in their direction of response, including *IRF4*, it was donor 1 whose cells responded differently from those of the other two donors.

Each donor contributed only one sample per experimental condition. I would first repeat the experiment with fresh samples from the same donors to determine whether these differences persist over time.

I would then extend the study to a larger group of donors to investigate how common these differences are. For example, are donors whose *IRF4* activity decreases after stimulation more likely to exhibit any of the other 14 changes observed in donor 1?

<details>
<summary><strong>Which biological processes stood out?</strong></summary>

One of the two inflammatory signals used in this study was [interferon gamma](https://doi.org/10.1038/s41577-018-0029-z), a protein that immune cells release to communicate with one another and coordinate their response to infection.

I checked whether genes involved in the response to interferon gamma were unusually common among the 720 genes with higher RNA levels in stimulated cells.

I found a unique match in the Ensembl gene database for 624 of the 720 genes. The other 96 had missing or ambiguous matches.

The Reactome database lists **29 of those 624 genes** as part of the [interferon gamma signaling pathway](https://reactome.org/content/detail/R-HSA-877300).

In the full comparison group, 85 of 16,073 genes belonged to this pathway, or about 1 in 190. At that rate, a random sample of 624 genes would contain **about three** on average.

The researchers added interferon gamma and lipopolysaccharide (LPS) together, so I could not tell how much each signal contributed to the changes in RNA levels.

[Pathway results](figures/Pathways_M1_vs_M0.png) · [Gene Ontology results](figures/GO_M1_vs_M0.png)

</details>

<details>
<summary><strong>Data, methods and supporting figures</strong></summary>

[Hoppstädter and colleagues](https://doi.org/10.1016/j.ebiom.2021.103578) studied five conditions per donor, giving 15 samples in total. I matched the [NCBI read counts](data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv) to a [sample table](data/GSE162698_metadata.csv) I built from the [GEO records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698).

- **Comparing samples.** After variance stabilization, I used the 500 most variable genes in a principal component analysis to see how samples grouped by donor and condition. [PC1 and PC2](figures/PC1_vs_PC2.png) · [PC3 and PC4](figures/PC3_vs_PC4.png) · [Gene loadings](figures/PC_loadings.png)
- **Comparing conditions.** I fit a DESeq2 model to raw counts from all 15 samples, accounting for differences between donors (`~ Donor + Polarization`). I tested whether expression in stimulated cells (M1) was more than twice or less than half the level in unstimulated cells (M0). I used a Benjamini–Hochberg adjusted P value of 0.01 or less.
- **Reading the [volcano plot](figures/volcano_plot.png).** Each point represents one gene. The horizontal axis shows the estimated log₂ fold change in M1 relative to M0. I used [ashr](https://doi.org/10.1093/biostatistics/kxw041) to shrink less precise estimates toward zero. The vertical axis shows −log₁₀ of the adjusted P value from the original DESeq2 test. Genes with smaller adjusted P values appear higher on the plot.
- **Checking individual donors.** For each donor, I compared the normalized RNA counts in their stimulated (M1) and unstimulated (M0) samples. For the 720 genes that DESeq2 classified as higher in M1, I counted a match when M1 exceeded M0. For the 296 genes classified as lower in M1, I counted a match when M1 was below M0. Equal counts were ties. The twofold threshold applied only to the group analysis. I calculated each donor’s *IRF4* ratio by dividing their M1 count by their M0 count.

**How I calculated the expected number of genes in a pathway**

DESeq2 reported adjusted P values for 19,606 genes. I matched the Entrez IDs in the RNA data to Ensembl IDs for the pathway analysis. I kept a match only if each ID corresponded to exactly one ID in the other database. This left 16,073 genes in the comparison group, including genes that did not meet the cutoff for differential expression.

I used [g:Profiler](https://biit.cs.ut.ee/gprofiler/) to test the genes with higher expression in M1 (624 of 720) and lower expression in M1 (270 of 296) separately against the same comparison group.

For each pathway, I multiplied the number of genes in the list by the fraction of the comparison group that belonged to that pathway. For interferon gamma signaling, the calculation was **624 × (85 ÷ 16,073) ≈ 3.30**. This gives the average expected by chance without having to draw random samples.

The pathway plot shows **fold enrichment**, the observed count divided by the expected count. For interferon gamma signaling, I found about nine times as many genes as expected (29 ÷ 3.30 ≈ 8.8).

I kept Gene Ontology terms and pathways with a g:SCS-adjusted P value of 0.001 or less. Each figure shows up to six terms per list, ranked by adjusted P value.

The results shown here use the [March 20, 2026 g:Profiler database release](https://biit.cs.ut.ee/gprofiler/page/news) (`e114_eg62_p19_9dc92ac8`). Script 08 saves the release identifier and the latest results in `results/gprofiler_run.rds`. Database updates can change the gene matches and pathway results.

</details>

<details>
<summary><strong>Run the analysis in R</strong></summary>

Download and unzip the repository, or clone it with Git. Both input files are included. In RStudio, start a fresh R session and choose **Session → Set Working Directory → Choose Directory**. Select the folder containing [run_all.R](run_all.R), `data/` and `scripts/`.

**First run only**

Run this block in the R console to install the required packages. You will need an internet connection.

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

**Run the analysis**

The following command runs [scripts 01 through 08](scripts/) in order in the same R session. Scripts 07 and 08 need internet access to query g:Profiler.

```r
source("run_all.R")
```

The scripts save tables and full-size plots in `results/`. To check the numbers in this README, open the following files.

| File | What it shows |
| --- | --- |
| `donor_pairs.csv` | Normalized M0 and M1 counts for each gene and donor, with the result of each comparison. |
| `donor_consistency.csv` | Number of matches, opposite responses and ties for each gene. |
| `enrichment_ID_mapping.csv` | Which genes had unique, missing or ambiguous matches. |
| `gprofiler_pathways.csv` | The counts used to calculate enrichment. For the interferon gamma example, find the row with `query = Higher` and `term_id = REAC:R-HSA-877300`. |

</details>

[Sergey Dadoyan](https://github.com/sda98) · [Original study](https://doi.org/10.1016/j.ebiom.2021.103578) · [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698) · [MIT license for the code](LICENSE)

