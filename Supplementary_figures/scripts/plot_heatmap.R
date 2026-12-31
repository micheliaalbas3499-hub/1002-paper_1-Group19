library(DESeq2)
library(ggplot2)

analysis_dir <- "../RNAseq/Differential_expression"
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

# Read the counts and the significant genes.
tab <- read.delim(file.path(analysis_dir, "input/counts.tsv"),
                  check.names = FALSE)
de <- read.csv(file.path(analysis_dir, "results/fig4_deseq2_significant.csv"))
samples <- c("SRR11318268", "SRR11318269", "SRR11318270", "SRR11318271")
stopifnot(identical(names(tab), c("gene_id", samples)),
          !anyDuplicated(tab$gene_id),
          !anyDuplicated(de$gene_id))

counts <- as.matrix(tab[, samples])
rownames(counts) <- tab$gene_id
metadata <- data.frame(
  condition = factor(c("EC", "EC", "Parental", "Parental")),
  row.names = samples
)

# Use the same variance stabilisation as the PCA.
dds <- DESeqDataSetFromMatrix(counts, metadata, design = ~ condition)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

# Select the 30 genes with the smallest adjusted p-values.
de <- de[!is.na(de$padj) & de$padj < 0.01, ]
stopifnot(nrow(de) >= 30)
top <- head(de[order(de$padj, de$gene_id), ], 30)
stopifnot(all(top$gene_id %in% rownames(counts)))

# Display replicate 1 before replicate 2 in each group.
sample_order <- c("SRR11318269", "SRR11318268", "SRR11318271", "SRR11318270")
sample_labels <- c("EC\nReplicate 1", "EC\nReplicate 2",
                   "Parental\nReplicate 1", "Parental\nReplicate 2")
mat <- assay(vsd)[top$gene_id, sample_order, drop = FALSE]

# Standardise expression across the four samples for each gene.
z <- t(scale(t(mat)))
stopifnot(all(is.finite(z)))

# Add gene symbols where available, retaining the systematic IDs.
paper <- read.csv(file.path(analysis_dir, "input/paper_transcriptome.csv"))
symbols <- paper$gene[match(top$gene_id, paper$gene_id)]
gene_labels <- top$gene_id
has_name <- !is.na(symbols) & nzchar(symbols) & symbols != top$gene_id
gene_labels[has_name] <- paste0(symbols[has_name], "  (",
                                top$gene_id[has_name], ")")

heat <- data.frame(
  sample = factor(rep(sample_labels, each = nrow(z)), levels = sample_labels),
  gene = factor(rep(gene_labels, times = ncol(z)), levels = rev(gene_labels)),
  value = as.vector(z)
)

p <- ggplot(heat, aes(sample, gene, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2766A7", mid = "#F7F7F7",
                       high = "#C74C38", midpoint = 0,
                       limits = c(-1.5, 1.5), name = "Row Z-score") +
  labs(title = "Expression of the top 30 differentially expressed genes",
       subtitle = "Genes ranked by adjusted p-value",
       x = NULL, y = NULL,
       caption = "Expression is standardised across samples for each gene.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold"),
        axis.text.x = element_text(face = "bold"),
        axis.text.y = element_text(colour = "#20364A"),
        legend.position = "right")

print(p)
write.csv(data.frame(gene_id = top$gene_id, gene = symbols,
                     padj = top$padj, z, check.names = FALSE),
          file.path(out_dir, "Heatmap_top30_values.csv"), row.names = FALSE)
ggsave(file.path(out_dir, "Heatmap_top30.pdf"), p,
       width = 8, height = 10, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Heatmap_top30.png"), p,
       width = 8, height = 10, dpi = 300, bg = "white")
