library(DESeq2)
library(ggplot2)
library(ggrepel)

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)
count_file <- "../RNAseq/Differential_expression/input/counts.tsv"

# Check the sample order before assigning conditions.
tab <- read.delim(count_file, check.names = FALSE)
samples <- c("SRR11318268", "SRR11318269", "SRR11318270", "SRR11318271")
stopifnot(identical(names(tab), c("gene_id", samples)),
          !anyDuplicated(tab$gene_id))

counts <- as.matrix(tab[, samples])
rownames(counts) <- tab$gene_id

metadata <- data.frame(
  condition = factor(c("Reconstructed EC", "Reconstructed EC",
                       "Parental", "Parental")),
  row.names = samples
)

# Stabilise the variance and use the 500 most variable genes for PCA.
dds <- DESeqDataSetFromMatrix(counts, metadata, design = ~ condition)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = "condition", ntop = 500, returnData = TRUE)
variance <- 100 * attr(pca, "percentVar")

pca$replicate <- c(2, 1, 2, 1)[match(pca$name, samples)]
pca$label <- paste0(pca$name, "\nReplicate ", pca$replicate)

print(pca[, c("name", "condition", "replicate", "PC1", "PC2")])
cat("PC1:", round(variance[1], 1), "%  PC2:", round(variance[2], 1), "%\n")

p <- ggplot(pca, aes(PC1, PC2, colour = condition)) +
  geom_hline(yintercept = 0, colour = "#D6DEE6") +
  geom_vline(xintercept = 0, colour = "#D6DEE6") +
  geom_point(size = 5) +
  geom_text_repel(aes(label = label), seed = 42,
                  size = 3.5, box.padding = 0.6, point.padding = 0.5,
                  min.segment.length = 0, show.legend = FALSE) +
  scale_colour_manual(values = c("Reconstructed EC" = "#2877BF",
                                 "Parental" = "#B66A10")) +
  scale_x_continuous(expand = expansion(mult = 0.25)) +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  labs(
    title = "RNA-seq sample PCA",
    subtitle = "500 most variable genes after variance stabilisation",
    x = sprintf("PC1 (%.1f%% of variance)", variance[1]),
    y = sprintf("PC2 (%.1f%% of variance)", variance[2]),
    colour = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

print(p)
write.csv(pca[, c("name", "condition", "replicate", "PC1", "PC2")],
          file.path(out_dir, "PCA_coordinates.csv"), row.names = FALSE)
ggsave(file.path(out_dir, "PCA_samples.pdf"), p,
       width = 8, height = 6, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "PCA_samples.png"), p,
       width = 8, height = 6, dpi = 300, bg = "white")
