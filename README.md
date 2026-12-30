# Did all three donors’ immune cells respond alike?

I reanalyzed [a study of macrophages](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698), immune cells that help fight infection. The researchers grew cells from each of three donors with and without two inflammatory signals. I compared RNA levels after 24 hours to see which genes were more or less active in each donor’s stimulated cells.

The group analysis suggested that a gene called *IRF4* was more active in stimulated cells. I checked whether that held for each donor.

- For donors 2 and 3, stimulated cells had **over 80 times as much** *IRF4* RNA as unstimulated cells.
- For donor 1, they had **less than half as much**.

<p align="center">
  <a href="figures/macrophage_donor_comparison.png"><img src="figures/donor_summary.png" width="650" alt="IRF4 was higher overall but lower in donor 1. CXCL10 was higher in all three donors. FABP3 was lower in all three."></a>
</p>

[See the measurements for all three genes](figures/macrophage_donor_comparison.png)

## How often did all three donors agree?

I started with RNA counts for 39,376 genes. I narrowed the list to 1,016 genes with evidence that RNA levels more than doubled or fell by more than half with stimulation.

**For 999 of those 1,016 genes (98.3%), RNA levels were higher in all three donors or lower in all three.**

I used the same three donors to identify the genes and check agreement. The 98.3% describes what happened in these samples. It cannot tell us how a fourth donor would respond.

## What would I test next?

I’d follow up on *CXCL10* in a larger study. It was more active after stimulation in every donor. When I repeated the analysis with each possible pair of donors, *CXCL10* made the list all three times. *IRF4* made it only when I left out donor 1.

<details>
<summary><strong>What changed when I left out one donor?</strong></summary>

Each two-donor model still estimated the same direction of change as the three-donor model for all 1,016 genes. Only **280** met the statistical cutoff in all three repeats. With fewer donors, a change can be harder to distinguish from natural variation.

I then selected genes using only two donors at a time and checked how often the third donor showed the same direction of change. I normalized that donor’s five samples separately.

| Donors used | Donor left out | Genes selected | Matches in the donor left out |
| --- | --- | ---: | ---: |
| 2 and 3 | 1 | 2,505 | 2,137 (85.3%) |
| 1 and 3 | 2 | 367 | 366 (99.7%) |
| 1 and 2 | 3 | 352 | 352 (100%) |

Each pair produced a different list. The same three people appear throughout, so these are internal checks.

[View the sensitivity analysis](tools/check_donors.R)

</details>

<details>
<summary><strong>Which biological processes stood out?</strong></summary>

The two signals were lipopolysaccharide (LPS) and interferon gamma. Of the 720 genes with higher activity in stimulated cells, I matched 624 to unique database entries. Of those, **29 genes** belonged to the Reactome interferon gamma signaling pathway. A random list of 624 genes from the 16,073 I used for comparison would contain about **three** on average.

That pattern fits the experiment. The researchers added both signals together, so this comparison cannot separate their effects.

[Pathway results](figures/Pathways_M1_vs_M0.png) · [Gene Ontology results](figures/GO_M1_vs_M0.png)

</details>

<details>
<summary><strong>Data, methods and supporting figures</strong></summary>

[Hoppstädter and colleagues](https://doi.org/10.1016/j.ebiom.2021.103578) studied five conditions per donor, giving 15 samples in total. I matched the [NCBI read counts](data/GSE162698_raw_counts_GRCh38.p13_NCBI.tsv) to a [sample table](data/GSE162698_metadata.csv) I built from the [GEO records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698).

- **Samples.** I used the 500 most variable genes after variance stabilization to compare samples by principal component analysis. [PC1 and PC2](figures/PC1_vs_PC2.png) · [PC3 and PC4](figures/PC3_vs_PC4.png) · [Gene loadings](figures/PC_loadings.png)
- **Gene expression.** I used DESeq2 to account for differences between donors (`~ Donor + Polarization`) when analyzing raw counts from all 15 samples. I tested for a difference greater than twofold between stimulated (M1) and unstimulated (M0) cells. At a Benjamini–Hochberg adjusted P value of 0.01 or less, 720 genes had higher expression in M1 and 296 had lower expression. The [volcano plot](figures/volcano_plot.png) shows effect sizes after shrinkage with ashr and adjusted P values from the original test.
- **Agreement.** I compared each donor’s normalized M1 and M0 counts with the direction estimated by DESeq2. A match required the same direction, regardless of size. Donor 1 showed the opposite direction for 15 genes and zero counts in both samples for two genes. The *IRF4* ratios use normalized M1 counts divided by normalized M0 counts.
- **Enrichment.** Of 19,606 genes with adjusted P values, 16,073 had one-to-one Entrez and Ensembl ID matches. These formed the background for the higher (624) and lower (270) lists. I tested each list separately in g:Profiler (`e114_eg62_p19_9dc92ac8`, g:SCS-adjusted P ≤ 0.001). The figures show up to six terms per list, ranked by adjusted P value.

</details>

<details>
<summary><strong>Run the analysis in R</strong></summary>

Download or clone this repository. Open `Macrophages.Rproj` in RStudio or start R in the repository folder. Both input files are included. Scripts 07 and 08 send public gene IDs to [g:Profiler](https://biit.cs.ut.ee/gprofiler/) and require internet access.

Install missing packages once. The reference run used R 4.5.0, DESeq2 1.46.0, ggplot2 3.5.1 and gprofiler2 0.2.4.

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

In a fresh R session, run the [eight scripts](scripts/) with one command.

```r
source("run_all.R")
```

The [runner](run_all.R) saves tables, full-size figures, g:Profiler responses and software versions in `results/`. See `donor_pairs.csv` for individual counts and `donor_consistency.csv` for agreement by gene. Database updates can change annotations and enrichment results.

In the same session, you can run the optional [donor checks](tools/check_donors.R) and rebuild the [summary graphic](tools/plot_donor_summary.R).

```r
source("tools/check_donors.R")
source("tools/plot_donor_summary.R")
```

</details>

[Sergey Dadoyan](https://github.com/sda98) · [Original study](https://doi.org/10.1016/j.ebiom.2021.103578) · [GSE162698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162698) · [MIT license for the code](LICENSE)
