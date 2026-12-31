# Figure 4 — GO and pathway enrichment

This analysis tests which Gene Ontology (GO) terms and KEGG pathways are overrepresented among genes that changed expression in reconstructed EC relative to parental CEN.PK 113-5D. It uses the [DESeq2 results](../results/fig4_deseq2_significant.csv) for the four RNA-seq samples in [Figure 4](https://doi.org/10.1038/s41467-020-19390-9).

## Results

| Direction | DESeq2 genes | Matched IDs | Significant GO terms | Significant KEGG pathways |
|---|---:|---:|---:|---:|
| Upregulated | 106 | 101 | 40 | 5 |
| Downregulated | 102 | 100 | 45 | 9 |

The upregulated set was enriched for carbohydrate transmembrane transport (GO:0034219, 9 genes, adjusted p = 6.91 × 10⁻⁶) and fructose and mannose metabolism (sce00051, 6 genes, adjusted p = 4.17 × 10⁻⁵). The downregulated set was enriched for fungal-type cell wall (GO:0009277, 19 genes, adjusted p = 1.39 × 10⁻¹¹) and carbon metabolism (sce01200, 15 genes, adjusted p = 8.87 × 10⁻¹⁰). Eight downregulated genes mapped to the TCA cycle (sce00020, adjusted p = 3.86 × 10⁻⁷).

GO terms can share genes. The upregulated set had 25 biological process (BP), 13 molecular function (MF) and 2 cellular component (CC) terms. The downregulated set had 22 BP, 10 MF and 13 CC terms.

## Methods and inputs

The [paper](https://research-management.mq.edu.au/ws/portalfiles/portal/135659803/Publisher_version.pdf#page=9) used YeastMine, a genome-wide background and Holm–Bonferroni correction. [YeastMine closed in 2024](https://community.alliancegenome.org/t/yeastmine-shutting-down-july-15/7720). This implementation uses [SGD annotations via org.Sc.sgd.db](https://bioconductor.org/packages/release/data/annotation/html/org.Sc.sgd.db.html), GO.db and [KEGG yeast pathways](https://www.kegg.jp/kegg/rest/keggapi.html). The choice of annotation source can change the sets tested.

- [yeastmine_up.txt](input/yeastmine_up.txt) and [yeastmine_down.txt](input/yeastmine_down.txt) contain the systematic IDs selected at DESeq2 adjusted p < 0.01. The names reflect the original plan to use YeastMine.
- [kegg_gene_pathway.tsv](input/kegg_gene_pathway.tsv) and [kegg_pathway_names.tsv](input/kegg_pathway_names.tsv) are the saved responses from the [gene-to-pathway](https://rest.kegg.jp/link/pathway/sce) and [pathway name](https://rest.kegg.jp/list/pathway/sce) endpoints for *Saccharomyces cerevisiae*.
- The background comprises 8,021 unique nonempty ORF keys in org.Sc.sgd.db. The query lists were intersected with this background. Five upregulated IDs (RPR1, tG(GCC)D2, tL(UAG)L1, tN(GUU)P, tS(AGA)D2) and two downregulated IDs (Q0020, Q0158) were outside the background and were excluded from enrichment.
- GO sets include annotations to descendant terms. Each analysis tested all 8,034 GO terms with a name and at least one background gene, or all 143 KEGG pathways with at least one background gene. The one-sided hypergeometric test calculates the probability of observing at least the reported number of hits. Holm correction was applied separately to each direction and database, including terms with zero hits. The significance threshold was adjusted p < 0.05.

## Reproduce in RStudio

1. Copy the complete `enrichment` folder to a separate working directory. The script writes new output files to `results/` in that copy.
2. Choose **Session → Set Working Directory → Choose Directory** and select the copied folder containing `input/` and `scripts/`.
3. Install the packages once in the Console. The recorded run used R 4.6.1, org.Sc.sgd.db 3.22.0, GO.db 3.23.1 and AnnotationDbi 1.74.0. See [sessionInfo.txt](results/sessionInfo.txt) for the full environment. Newer annotations may change the results.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("org.Sc.sgd.db", "GO.db"), update = FALSE, ask = FALSE)
```

4. Run the [analysis script](scripts/run_enrichment.R). It uses the two saved KEGG files when present and downloads missing ones. Check the matched IDs and significant term counts against the table above.

```r
source("scripts/run_enrichment.R", encoding = "UTF-8")
```

From the same working directory, the command-line equivalent is `Rscript --vanilla scripts/run_enrichment.R`.

## Output files

| Analysis | All tests | Significant results |
|---|---|---|
| GO, up | [GO_up_all.csv](results/GO_up_all.csv) | [GO_up_significant.csv](results/GO_up_significant.csv) |
| GO, down | [GO_down_all.csv](results/GO_down_all.csv) | [GO_down_significant.csv](results/GO_down_significant.csv) |
| KEGG, up | [KEGG_up_all.csv](results/KEGG_up_all.csv) | [KEGG_up_significant.csv](results/KEGG_up_significant.csv) |
| KEGG, down | [KEGG_down_all.csv](results/KEGG_down_all.csv) | [KEGG_down_significant.csv](results/KEGG_down_significant.csv) |

Each row contains the term ID, name, category, hit count, matched query size, term size within the background, background size, raw p-value, Holm-adjusted p-value and semicolon-separated matching gene IDs. The significant tables retain rows with `adjusted_p < 0.05`.
