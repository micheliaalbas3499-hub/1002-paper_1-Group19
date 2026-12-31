suppressPackageStartupMessages(library(DESeq2))

samples <- c("SRR11318268", "SRR11318269", "SRR11318270", "SRR11318271")
tab <- read.delim("input/counts.tsv", check.names = FALSE)

stopifnot(
  identical(names(tab), c("gene_id", samples)),
  nrow(tab) > 0,
  !anyNA(tab$gene_id),
  all(nzchar(tab$gene_id)),
  anyDuplicated(tab$gene_id) == 0L
)

counts <- as.matrix(tab[, samples, drop = FALSE])
stopifnot(
  is.numeric(counts), all(is.finite(counts)),
  all(counts >= 0), all(counts == floor(counts)),
  all(colSums(counts) > 0)
)
rownames(counts) <- tab$gene_id

metadata <- data.frame(
  condition = factor(c("EC", "EC", "Parental", "Parental"),
                     levels = c("Parental", "EC")),
  row.names = samples
)

dds <- DESeqDataSetFromMatrix(counts, metadata, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "EC", "Parental"), alpha = 0.01)

all_genes <- data.frame(gene_id = rownames(res), as.data.frame(res))
deg <- subset(all_genes, !is.na(padj) & padj < 0.01)
deg$direction <- c("down", "zero", "up")[sign(deg$log2FoldChange) + 2]

dir.create("results", showWarnings = FALSE)
write.csv(all_genes, "results/fig4_deseq2_all.csv", row.names = FALSE)
write.csv(deg, "results/fig4_deseq2_significant.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "results/fig4_deseq2_session.txt")

cat("Significant genes:", nrow(deg), "\n")
cat("Up:", sum(deg$direction == "up"), "\n")
cat("Down:", sum(deg$direction == "down"), "\n")
