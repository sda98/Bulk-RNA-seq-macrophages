## How differently do our immune cells respond to inflammation?

Two people can develop the same infection and experience very different symptoms. Part of this difference comes from [how their immune systems respond](https://doi.org/10.1038/s41591-026-04483-7). Inflammation helps us fight infections, but an excessive inflammatory response can also [damage healthy tissues](https://doi.org/10.1007/s00018-013-1479-x).

One way to study differences in immune responses is to expose immune cells from different people to the same inflammatory signals under controlled laboratory conditions.

I reanalyzed [a study of human macrophages](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698), immune cells that help recognize and destroy invading microorganisms. Researchers exposed macrophages from three donors (one female and two male) to two signals they would encounter during a bacterial infection. One was a component of gram-negative bacteria (LPS), and the other was a protein released by immune cells (IFN-γ).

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

Interestingly, donor 1 was also the only female donor in the study. [Previous research](https://doi.org/10.3390/ijms26178670) has identified that estrogen may affect how macrophages respond to the exposure to LPS and IFN-γ. With only one female donor, however, I could not determine whether sex contributed to the differences observed here.

Some of these differences were small. For example, donor 1’s normalized *PTGS2* counts decreased by just 0.13%. I therefore considered the 15 genes candidates for further investigation.

Since I identified these genes using data from the same three donors, it remains unclear how many would show the same direction of change in a fourth donor.

## What would I test next?

1. **Test the same donors again.** Each donor contributed one sample per condition. Would fresh samples show the same 15 differences between donor 1 and the other two donors?

2. **Study more donors.** How common is each difference? For example, are donors whose *IRF4* activity decreases after stimulation more likely to show any of the other 14 changes seen in donor 1?

3. **Could biological sex play a role?** I would include similar numbers of male and female donors and investigate whether the 15 changes observed in donor 1 occur more frequently in either group.

## Results and methods

<details>
<summary><strong>Study design and data sources</strong></summary>

[Hoppstädter and colleagues](https://doi.org/10.1016/j.ebiom.2021.103578) studied macrophages from three donors under five experimental conditions, giving 15 samples in total.

| Condition | Treatment |
| --- | --- |
| M0 | No additional stimulation |
| M1 | Lipopolysaccharide (LPS) and interferon gamma (IFN-γ) |
| M2 (IL10) | Interleukin-10 |
| M2 (IL4) | Interleukin-4 |
| TAM-like | Culture medium previously used to grow lung cancer cells |

The researchers measured RNA levels after 24 hours.

I matched the [NCBI read counts](data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv) to a [sample table](data/GSE162698_metadata.csv) I built from the [GEO records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698).

### How similar were the samples?

I used principal component analysis (PCA) to explore whether samples with similar patterns of gene activity came from the same donor or shared the same experimental condition.

I included all 15 samples and the 500 genes with the greatest variation in expression after variance stabilization.

- **[PC1 and PC2](figures/PC1_vs_PC2.png)**

  Of the five experimental conditions, M1 showed the clearest separation from the others along PC1, which accounted for 55.3% of the variation.

- **[PC3 and PC4](figures/PC3_vs_PC4.png)**

  Across all five conditions, donor 1 had higher PC3 scores than donors 2 and 3. PC3 accounted for 9.9% of the variation between samples.

### Why focus on M1 and M0?

I focused on **M1** because it showed the clearest separation from the other four conditions along PC1. **M0** provided a natural reference group because it was the only condition without additional stimulation.

I then compared M1 and M0 within each donor to determine how often the changes in gene activity observed across the group also occurred in each donor individually.

### Which genes contributed most to these differences?

I examined the [gene loadings](figures/PC_loadings.png) to identify which genes contributed most to the position of samples along each PC axis. The figure shows the ten genes with the largest absolute loadings for each principal component.

For example, the two highest-ranking genes on PC3 were [*XIST*](https://www.ncbi.nlm.nih.gov/gene/7503) and [*KDM5D*](https://www.ncbi.nlm.nih.gov/gene/8284), located on the X and Y chromosomes, respectively.

The original study included one female donor (donor 1) and two male donors (donors 2 and 3). With only three donors, I could not determine how much of the observed variation was associated with sex.

</details>

<details>
<summary><strong>Gene expression and donor agreement</strong></summary>

### Across the three donors

I used DESeq2 to compare stimulated (M1) and unstimulated (M0) macrophages.

- **Model** · Raw RNA counts from all 15 samples, with `~ Donor + Polarization` to account for differences between donors.
- **Test** · Was expression in M1 more than twice or less than half the level in M0?
- **Cutoff** · Benjamini–Hochberg adjusted P value ≤ 0.01.

### Did individual donors show the same changes as the group?

For each of the 1,016 genes, I compared the normalized RNA counts in each donor’s M1 and M0 samples. I then checked whether the direction of change agreed with the result of the group analysis.

| Group result | Match | Opposite |
| --- | --- | --- |
| Higher RNA levels in M1 | M1 > M0 | M1 < M0 |
| Lower RNA levels in M1 | M1 < M0 | M1 > M0 |

Equal counts were classified as ties.

For individual donors, I considered only the direction of change. For example, if the group analysis showed an increase, even a 10% increase in an individual donor counted as a match.

To determine how much *IRF4* expression changed in each donor, I divided the normalized RNA count in their M1 sample by the corresponding count in their M0 sample.

### Reading the [volcano plot](figures/volcano_plot.png)

Each point represents one gene.

- **Horizontal axis** · Log₂ fold change in M1 relative to M0. I used [ashr](https://doi.org/10.1093/biostatistics/kxw041) to shrink less precise estimates toward zero.
- **Vertical axis** · −log₁₀ of the adjusted P value from the original DESeq2 test. Smaller adjusted P values appear higher.

</details>

<details>
<summary><strong>How I calculated pathway enrichment</strong></summary>

### Which genes did I use?

I started with the 19,606 genes for which DESeq2 reported an adjusted P value. I kept only one-to-one matches between Entrez and Ensembl gene IDs.

| Gene list | Before | After |
| :--- | ---: | ---: |
| All genes | 19,606 | **16,073** |
| Higher in M1 | 720 | **624** |
| Lower in M1 | 296 | **270** |

For each pathway and Gene Ontology term, I calculated the percentage of the 16,073 matched genes associated with it.

I then used [g:Profiler](https://biit.cs.ut.ee/gprofiler/) to test whether this percentage was significantly higher in either of the following groups, analyzed separately.

- The 624 genes with higher expression in M1.
- The 270 genes with lower expression in M1.

### What does fold enrichment mean?

For each pathway, I compared two numbers.

- **Observed count:** The number of genes in my list that belonged to the pathway.
- **Expected count:** The average number of genes belonging to that pathway if I randomly selected a list of the same size from all 16,073 matched genes.

I divided the observed count by the expected count to calculate **fold enrichment**.

### Which results appear in the figures?

- **Cutoff** · g:SCS-adjusted P value ≤ 0.001.
- **Ranking** · Up to six Gene Ontology terms or pathways per list, starting with the smallest adjusted P values.
- **Database** · [g:Profiler, March 20, 2026](https://biit.cs.ut.ee/gprofiler/page/news) (`e114_eg62_p19_9dc92ac8`). Later releases may give different results.

[Pathway results](figures/Pathways_M1_vs_M0.png) · [Gene Ontology results](figures/GO_M1_vs_M0.png)

</details>

<details>
<summary><strong>Which pathway stood out?</strong></summary>

### Interferon gamma signaling

One of the two inflammatory signals used in this study was [IFN-γ](https://doi.org/10.1038/s41577-018-0029-z), a protein that immune cells release to communicate with one another and coordinate their response to infection.

I was particularly interested in whether genes involved in the response to IFN-γ were unusually common among the genes with higher expression in M1.

Of the 624 genes included in this analysis, **29** belonged to the [interferon gamma signaling pathway](https://reactome.org/content/detail/R-HSA-877300), according to the Reactome database.

### How many would I expect by chance?

Of all 16,073 matched genes, 85 belonged to this pathway, approximately one in 190. At that frequency, a random selection of 624 genes would contain about three on average.

| Measure | Calculation |
| --- | --- |
| Expected count | 624 × (85 ÷ 16,073) ≈ **3.30** |
| Observed count | **29** |
| Fold enrichment | 29 ÷ 3.30 ≈ **8.8** |

Genes involved in interferon gamma signaling were therefore **nearly nine times as common as expected by chance** among genes with higher expression in M1.

### How should we interpret this finding?

This finding is consistent with the macrophages responding to IFN-γ. However, because the researchers added IFN-γ and LPS together, I could not determine how much each signal contributed to the observed changes in gene expression.

</details>

## Reproduce the analysis

<details>
<summary><strong>Run the analysis in RStudio</strong></summary>

### 1. Open the project folder

Download and unzip the repository or clone it with Git. Both input files are included.

In a fresh RStudio session, use **Session → Set Working Directory → Choose Directory**. Select the folder containing `data/` and `scripts/`.

### 2. Install missing packages

Run this block once in the R console with an internet connection.

```r
packages <- c(
  "BiocManager", "ashr",
  "dplyr", "ggplot2",
  "ggrepel",
  "gprofiler2", "matrixStats",
  "patchwork", "ragg",
  "readr", "scales",
  "stringr", "tibble",
  "tidyr", "tidytext"
)

to_install <- setdiff(
  packages,
  rownames(
    installed.packages()
  )
)
if (length(to_install)) {
  install.packages(to_install)
}
if (packageVersion("ggplot2") <
    "3.5.0") {
  install.packages("ggplot2")
}

BiocManager::install(
  c("DESeq2", "AnnotationDbi",
    "org.Hs.eg.db"),
  update = FALSE, ask = FALSE
)
```

### 3. Run the analysis

From the project folder, use [run_all.R](scripts/run_all.R) to run [scripts 01 to 08](scripts/) in order. Scripts 07 and 08 need internet access for g:Profiler.

```r
source("scripts/run_all.R")
```

</details>

<details>
<summary><strong>Find the output files</strong></summary>

The scripts save tables and full-size plots in `results/`.

### Donor comparisons

- `donor_pairs.csv` shows normalized M0 and M1 counts for each donor and gene.
- `donor_consistency.csv` counts matches, opposite responses and ties for each gene.

### Pathway analysis

- `enrichment_ID_mapping.csv` records unique, missing and ambiguous gene matches.
- `gprofiler_pathways.csv` contains each pathway’s observed count and the numbers used to calculate its expected count.
- `gprofiler_run.rds` saves the g:Profiler results and database release used in the latest run.

To verify the interferon gamma results in Excel, open `results/gprofiler_pathways.csv`, press **Ctrl + F** and search for `REAC:R-HSA-877300`.

The row containing `Higher` in the `query` column provides the values used to calculate the 8.8-fold enrichment reported above.

</details>

---

[Sergey Dadoyan](https://github.com/sda98) · [Original study](https://doi.org/10.1016/j.ebiom.2021.103578) · [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698) · [MIT license for the code](LICENSE)

