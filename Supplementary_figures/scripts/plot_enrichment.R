library(ggplot2)

input_dir <- "../RNAseq/Differential_expression/enrichment/results"
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

# Read each significant results table and select up to eight terms.
read_terms <- function(database, direction) {
  filename <- paste0(database, "_", direction, "_significant.csv")
  tab <- read.csv(file.path(input_dir, filename))
  stopifnot(all(tab$adjusted_p > 0 & tab$adjusted_p < 0.05))
  tab <- tab[order(tab$adjusted_p, tab$id), ]
  if (database == "GO") {
    roots <- c("GO:0005575", "GO:0003674", "GO:0008150")
    tab <- tab[!tab$id %in% roots, ]
  }
  tab <- head(tab, 8)
  tab$database <- database
  tab$direction <- if (direction == "up") "Upregulated" else "Downregulated"
  tab
}

terms <- rbind(
  read_terms("GO", "up"),
  read_terms("GO", "down"),
  read_terms("KEGG", "up"),
  read_terms("KEGG", "down")
)

# Keep repeated terms distinct across panels.
terms$panel <- paste(terms$database, terms$direction, sep = " | ")
terms$panel <- factor(terms$panel, levels = unique(terms$panel))
terms$key <- paste(terms$panel, terms$id, sep = "__")
terms$key <- factor(terms$key, levels = rev(terms$key))
terms$score <- -log10(terms$adjusted_p)

wrapped <- vapply(terms$term, function(x) {
  paste(strwrap(x, width = 35), collapse = "\n")
}, character(1))
term_labels <- setNames(wrapped, as.character(terms$key))

p <- ggplot(terms, aes(score, key)) +
  geom_point(aes(size = hits, colour = direction), alpha = 0.9) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_y_discrete(labels = term_labels) +
  scale_colour_manual(values = c("Upregulated" = "#3686D6",
                                 "Downregulated" = "#D99A12")) +
  scale_size_area(max_size = 9, name = "Genes") +
  labs(
    title = "GO and KEGG enrichment",
    subtitle = "Reconstructed EC vs parental strain",
    x = expression(-log[10] * " Holm-adjusted p-value"),
    y = NULL, colour = NULL,
    caption = "Up to eight significant terms per panel, ranked by adjusted p-value. GO root terms are omitted from the plot."
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.spacing.x = grid::unit(1.2, "cm"),
        strip.text = element_text(face = "bold", size = 12),
        axis.text.y = element_text(colour = "#20364A", size = 9),
        plot.title = element_text(face = "bold"),
        legend.position = "bottom")

print(p)
print(table(terms$panel))

write.csv(terms[, c("database", "direction", "id", "term", "hits", "adjusted_p")],
          file.path(out_dir, "Enrichment_selected_terms.csv"), row.names = FALSE)
ggsave(file.path(out_dir, "Enrichment_dotplot.pdf"), p,
       width = 14, height = 10, device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Enrichment_dotplot.png"), p,
       width = 14, height = 10, dpi = 300, bg = "white")
