# Run from the directory containing results/ on CREATE.
# Published values: Espinosa et al. 2020, Supplementary File 1 (MOESM2).
paper <- read.csv("input/paper_transcriptome.csv", stringsAsFactors = FALSE)
ours <- read.csv("results/fig4_deseq2_all.csv", stringsAsFactors = FALSE)
pathway <- read.csv("results/fig4_pathway_genes.csv", encoding = "UTF-8")
stopifnot(!anyDuplicated(paper$gene_id), !anyDuplicated(ours$gene_id),
          nrow(pathway) == 59, !anyDuplicated(pathway$gene_id))

classify <- function(data, cutoff) {
  status <- rep("not_significant", nrow(data))
  status[is.na(data$padj) | is.na(data$log2FoldChange)] <- "not_tested"
  status[which(data$padj < cutoff & data$log2FoldChange > 0)] <- "up"
  status[which(data$padj < cutoff & data$log2FoldChange < 0)] <- "down"
  status
}

paper$paper_001 <- classify(paper, 0.01)
paper$paper_002 <- classify(paper, 0.02)
ours$ours_001 <- classify(ours, 0.01)
names(paper)[3:4] <- c("paper_log2FC", "paper_padj")
names(ours)[match(c("log2FoldChange", "padj"), names(ours))] <- c("our_log2FC", "our_padj")
comparison <- merge(paper, ours[c("gene_id", "our_log2FC", "our_padj", "ours_001")],
                    by = "gene_id", all = TRUE)
comparison$paper_001[is.na(comparison$paper_001)] <- "absent"
comparison$paper_002[is.na(comparison$paper_002)] <- "absent"
comparison$ours_001[is.na(comparison$ours_001)] <- "absent"
selected <- comparison[match(pathway$gene_id, comparison$gene_id), ]
stopifnot(!anyNA(selected$gene_id))
selected$gene <- pathway$gene
write.csv(comparison, "results/fig4_comparison.csv", row.names = FALSE)
write.csv(selected, "results/fig4_pathway_comparison.csv", row.names = FALSE)
for (direction in c("up", "down")) {
  ids <- ours$gene_id[ours$ours_001 == direction]
  writeLines(sort(ids), file.path("results", paste0("yeastmine_", direction, ".txt")))
}
for (column in c("paper_001", "paper_002", "ours_001")) {
  cat(column, "\n")
  print(table(comparison[[column]]))
}
print(table(comparison$paper_001, comparison$ours_001))
print(table(selected$paper_001, selected$ours_001))

