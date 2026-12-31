# Supplementary figures for Figure 4

YI (B) prepared these figures to show the distribution of differential expression, variation between samples, expression patterns for individual genes and enrichment of biological functions. The comparison is reconstructed EC relative to parental CEN.PK 113-5D, using the four paired-end RNA-seq libraries from [Espinosa et al. (2020)](https://doi.org/10.1038/s41467-020-19390-9).

The figures use the group's [differential expression analysis](../RNAseq/Differential_expression/README.md) and [GO and KEGG enrichment analysis](../RNAseq/Differential_expression/enrichment/README.md). The scripts read the existing analysis tables and the count matrix. The raw FASTQs are optional for this plotting step.

## Figures and findings

| Figure | Files | Interpretation |
|---|---|---|
| Volcano plot | [PDF](results/Volcano_plot.pdf) · [PNG](results/Volcano_plot.png) | Of 7,127 genes, 6,396 had a finite log2 fold change and adjusted p-value. The plot shows 106 upregulated genes in blue, 102 downregulated genes in yellow and 6,188 genes with adjusted p ≥ 0.01 in grey. The remaining 731 genes lacked an adjusted p-value. |
| Volcano detail | [PDF](results/Volcano_plot_detail.pdf) · [PNG](results/Volcano_plot_detail.png) | The full plot labels the 14 significant genes on the Figure 4 map. The detail centres on log2 fold changes from −2.5 to 2.5 and −log10 adjusted p-values from 0 to 10. It labels 13 genes. DAK2 lies outside this range. The legend totals refer to the full plot. |
| Sample PCA | [PDF](results/PCA_samples.pdf) · [PNG](results/PCA_samples.png) · [coordinates](results/PCA_coordinates.csv) | PC1 explained 78.9% of the variance and PC2 explained 17.2%. The two groups separated along PC1. The parental replicates were further apart than the EC replicates in this projection. |
| Expression heatmap | [PDF](results/Heatmap_top30.pdf) · [PNG](results/Heatmap_top30.png) · [values](results/Heatmap_top30_values.csv) | The 30 genes with the smallest adjusted p-values comprised 23 upregulated and 7 downregulated genes. Both EC replicates showed higher relative expression for HXT13, HXT15 and DAK2 than the parental replicates. |
| GO and KEGG enrichment | [PDF](results/Enrichment_dotplot.pdf) · [PNG](results/Enrichment_dotplot.png) · [selected terms](results/Enrichment_selected_terms.csv) | Carbohydrate transport was enriched among upregulated genes. The TCA cycle was enriched among downregulated genes in GO (9 hits, Holm-adjusted p = 4.67 × 10⁻⁷) and KEGG (8 hits, Holm-adjusted p = 3.86 × 10⁻⁷). |

Each PDF is a vector figure. The PNG versions are exported at 300 dpi.

## Reproduce the figures

1. Download or clone the **whole repository**. Keep `Supplementary_figures/` and `RNAseq/` next to each other. To preserve the supplied images for comparison, use a separate copy of the repository.
2. In RStudio, choose **Session → Set Working Directory → Choose Directory**. Select `Supplementary_figures` itself. The scripts read inputs from `../RNAseq/Differential_expression/` and write to `results/` in the current directory.
3. Check the paths and graphics support in the Console. Both checks should return `TRUE`.

```r
file.exists("../RNAseq/Differential_expression/input/counts.tsv")
capabilities("cairo")
```

4. Install any missing packages once. The figures were checked with R 4.6.1, DESeq2 1.52.0, ggplot2 4.0.4 and ggrepel 0.9.8 on Windows.

```r
packages <- c("ggplot2", "ggrepel")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("DESeq2", update = FALSE, ask = FALSE)
}
```

5. Run these commands in the Console. Each script runs independently. Run all four to regenerate the five figures and three CSV files.

```r
source("scripts/plot_volcano.R", encoding = "UTF-8")
source("scripts/plot_pca.R", encoding = "UTF-8")
source("scripts/plot_heatmap.R", encoding = "UTF-8")
source("scripts/plot_enrichment.R", encoding = "UTF-8")
```

To run a single script from the command line, use the same working directory. For example, run `Rscript --vanilla scripts/plot_pca.R` for the PCA.

## Inputs and processing

| Script | Repository inputs | Processing |
|---|---|---|
| [plot_volcano.R](scripts/plot_volcano.R) | [Complete DESeq2 table](../RNAseq/Differential_expression/results/fig4_deseq2_all.csv) and [Figure 4 genes](../RNAseq/Differential_expression/results/fig4_pathway_genes.csv) | The x-axis shows log2 fold change and the y-axis shows −log10 of the adjusted p-value. The dashed line at 2 marks adjusted p = 0.01. Significance uses adjusted p < 0.01, with the sign of the fold change defining the direction. |
| [plot_pca.R](scripts/plot_pca.R) | [Raw counts](../RNAseq/Differential_expression/input/counts.tsv) | DESeq2 variance stabilisation with `blind = TRUE`, followed by PCA on the 500 genes with the highest variance. The coordinates table identifies each run, group, replicate and PC score. |
| [plot_heatmap.R](scripts/plot_heatmap.R) | [Raw counts](../RNAseq/Differential_expression/input/counts.tsv), [significant genes](../RNAseq/Differential_expression/results/fig4_deseq2_significant.csv) and [gene names](../RNAseq/Differential_expression/input/paper_transcriptome.csv) | The same variance transformation is applied to the full matrix. The top 30 genes are ordered by adjusted p-value. Each row is centred and divided by its sample standard deviation across the four libraries. Red is above that gene's mean and blue is below it. The CSV contains the four row Z-scores and the original adjusted p-value. |
| [plot_enrichment.R](scripts/plot_enrichment.R) | Significant results for [GO up](../RNAseq/Differential_expression/enrichment/results/GO_up_significant.csv), [GO down](../RNAseq/Differential_expression/enrichment/results/GO_down_significant.csv), [KEGG up](../RNAseq/Differential_expression/enrichment/results/KEGG_up_significant.csv) and [KEGG down](../RNAseq/Differential_expression/enrichment/results/KEGG_down_significant.csv) | Each panel shows up to eight terms ranked by Holm-adjusted p-value below 0.05. The three GO root terms are excluded from display before ranking. The horizontal axis shows −log10 of the adjusted p-value. Point area represents the number of matching genes. The CSV records the 29 displayed terms. |

The heatmap columns, from left to right, are EC replicate 1 (SRR11318269), EC replicate 2 (SRR11318268), parental replicate 1 (SRR11318271) and parental replicate 2 (SRR11318270).

## Check the rerun

The plotting scripts were rerun in a clean directory using only the listed inputs. All three CSV tables matched their saved values, all five PNGs matched pixel for pixel and all five PDFs matched when rendered. The console should report 6,396 plotted genes, 14 Figure 4 labels and enrichment panel counts of 8, 8, 5 and 8 in the order GO up, GO down, KEGG up and KEGG down.

Font rendering and label positions can vary by system. A PCA axis may reverse sign across numerical libraries. Check the explained variance and relative positions of the samples when comparing PCA outputs.

