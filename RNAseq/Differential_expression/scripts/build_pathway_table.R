# Run from Differential_expression with Rscript scripts/build_pathway_table.R.
# Figure 4 gene labels and S288C locus IDs are in fig4_gene_map.csv.
mapping <- read.csv("input/fig4_gene_map.csv", stringsAsFactors = FALSE)
results <- read.csv("results/fig4_deseq2_all.csv", stringsAsFactors = FALSE)
stopifnot(nrow(mapping) == 59L, !anyDuplicated(mapping$gene),
          !anyDuplicated(mapping$gene_id), !anyDuplicated(results$gene_id))

index <- match(mapping$gene_id, results$gene_id)
if (anyNA(index)) {
  stop("Missing locus IDs: ", paste(mapping$gene_id[is.na(index)], collapse = ", "))
}
mapping$log2FoldChange <- results$log2FoldChange[index]
mapping$padj <- results$padj[index]
stopifnot(all(is.finite(mapping$log2FoldChange)), all(is.finite(mapping$padj)),
          all(mapping$padj >= 0 & mapping$padj <= 1))

mapping$status <- "未达显著阈值"
significant <- mapping$padj < 0.01
mapping$status[significant & mapping$log2FoldChange > 0] <- "上调"
mapping$status[significant & mapping$log2FoldChange < 0] <- "下调"
write.csv(mapping, "results/fig4_pathway_genes.csv", row.names = FALSE)
print(table(mapping$status))
