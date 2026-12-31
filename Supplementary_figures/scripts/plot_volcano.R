library(ggplot2)
library(ggrepel)

data_dir <- "../RNAseq/Differential_expression/results"
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

# Read the complete DESeq2 table and the Figure 4 gene list.
de <- read.csv(file.path(data_dir, "fig4_deseq2_all.csv"))
pathway <- read.csv(file.path(data_dir, "fig4_pathway_genes.csv"),
                    encoding = "UTF-8")

# Keep genes with a valid fold change and adjusted p-value.
valid <- is.finite(de$log2FoldChange) & is.finite(de$padj)
plot_data <- de[valid, ]
stopifnot(all(plot_data$padj > 0), !anyDuplicated(plot_data$gene_id))

plot_data$score <- -log10(plot_data$padj)
plot_data$group <- "Not significant"
plot_data$group[plot_data$padj < 0.01 & plot_data$log2FoldChange > 0] <- "Upregulated"
plot_data$group[plot_data$padj < 0.01 & plot_data$log2FoldChange < 0] <- "Downregulated"

# Label the significant genes shown in the Figure 4 pathway map.
plot_data$gene <- pathway$gene[match(plot_data$gene_id, pathway$gene_id)]
labels <- subset(plot_data, !is.na(gene) & padj < 0.01)
counts <- table(plot_data$group)

print(counts)
cat("Genes plotted:", nrow(plot_data), "\n")
cat("Genes without valid results:", sum(!valid), "\n")
cat("Figure 4 genes labelled:", nrow(labels), "\n")

colours <- c("Upregulated" = "#3686D6",
             "Downregulated" = "#E1A51A",
             "Not significant" = "#BCC5CE")

base_plot <- ggplot(plot_data, aes(log2FoldChange, score)) +
  geom_hline(yintercept = 2, linetype = "dashed", colour = "#526578") +
  geom_vline(xintercept = 0, colour = "#D2D9E0") +
  geom_point(data = subset(plot_data, group == "Not significant"),
             colour = colours["Not significant"], size = 1.2, alpha = 0.55) +
  geom_point(data = subset(plot_data, group != "Not significant"),
             aes(colour = group), size = 2.1, alpha = 0.88) +
  scale_colour_manual(values = colours,
                      breaks = c("Upregulated", "Downregulated"),
                      labels = c(paste("Upregulated", counts["Upregulated"]),
                                 paste("Downregulated", counts["Downregulated"]))) +
  labs(title = "Differential gene expression",
       subtitle = "Reconstructed EC vs parental strain | DESeq2",
       x = expression(log[2] * " fold change"),
       y = expression(-log[10] * " adjusted p-value"),
       colour = NULL,
       caption = "Dashed line = adjusted p-value 0.01. Labels identify significant genes in Figure 4.") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(hjust = 0, size = 9))

p <- base_plot +
  geom_text_repel(data = labels, aes(label = gene),
                  seed = 42, max.overlaps = Inf, size = 3.2,
                  box.padding = 0.45, point.padding = 0.25,
                  min.segment.length = 0, segment.colour = "#718096",
                  colour = "#20364A")

print(p)
ggsave(file.path(out_dir, "Volcano_plot.pdf"), p,
       width = 10, height = 7, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Volcano_plot.png"), p,
       width = 10, height = 7, dpi = 300, bg = "white")

zoom_labels <- subset(labels, score <= 10)

zoom <- base_plot +
  coord_cartesian(xlim = c(-2.5, 2.5), ylim = c(0, 10)) +
  scale_y_continuous(breaks = seq(0, 10, 2)) +
  labs(
    title = "Differential gene expression — detail",
    caption = "Legend counts refer to the full dataset. Dashed line = adjusted p-value 0.01. DAK2 is shown in the full plot."
  ) +
  geom_label_repel(
    data = zoom_labels, aes(label = gene),
    seed = 42, max.overlaps = Inf, size = 3.2,
    box.padding = 0.5, point.padding = 0.3,
    min.segment.length = 0, segment.colour = "#718096",
    colour = "#20364A", fill = "white"
  )

print(zoom)
ggsave(file.path(out_dir, "Volcano_plot_detail.pdf"), zoom,
       width = 10, height = 7, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Volcano_plot_detail.png"), zoom,
       width = 10, height = 7, dpi = 300, bg = "white")
