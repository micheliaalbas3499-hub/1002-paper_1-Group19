# Run from the enrichment directory using Rscript scripts/run_enrichment.R.
suppressPackageStartupMessages(library(org.Sc.sgd.db))
suppressPackageStartupMessages(library(GO.db))

up <- unique(trimws(readLines("input/yeastmine_up.txt")))
down <- unique(trimws(readLines("input/yeastmine_down.txt")))
stopifnot(length(up) == 106L, length(down) == 102L,
          length(intersect(up, down)) == 0L)

background <- unique(AnnotationDbi::keys(org.Sc.sgd.db, keytype = "ORF"))
background <- background[!is.na(background) & nzchar(background)]
go_sets <- as.list(org.Sc.sgdGO2ALLORFS)
go_info <- AnnotationDbi::select(
  GO.db, keys = names(go_sets), keytype = "GOID",
  columns = c("TERM", "ONTOLOGY")
)
go_info <- go_info[!is.na(go_info$TERM), ]
go_sets <- go_sets[go_info$GOID]

get_kegg <- function(url, path) {
  if (!file.exists(path)) download.file(url, path, mode = "wb")
  read.delim(path, header = FALSE, quote = "", comment.char = "")
}

links <- get_kegg("https://rest.kegg.jp/link/pathway/sce",
                  "input/kegg_gene_pathway.tsv")
terms <- get_kegg("https://rest.kegg.jp/list/pathway/sce",
                  "input/kegg_pathway_names.tsv")
path_sets <- split(sub("^sce:", "", links$V1),
                   sub("^path:", "", links$V2))
path_names <- setNames(sub(" - Saccharomyces cerevisiae.*", "", terms$V2),
                       terms$V1)

enrich <- function(genes, sets, labels, category) {
  query <- intersect(genes, background)
  stopifnot(length(query) > 0)
  sets <- lapply(sets, intersect, y = background)
  sets <- sets[lengths(sets) > 0]
  hits <- lapply(sets, intersect, y = query)
  size <- lengths(sets)
  count <- lengths(hits)
  p <- phyper(count - 1, size, length(background) - size,
              length(query), lower.tail = FALSE)
  out <- data.frame(
    id = names(sets),
    term = unname(labels[names(sets)]),
    category = unname(category[names(sets)]),
    hits = count,
    query_size = length(query),
    term_size = size,
    background_size = length(background),
    p_value = p,
    adjusted_p = p.adjust(p, method = "holm"),
    genes = vapply(hits, paste, collapse = ";", FUN.VALUE = character(1))
  )
  out[order(out$adjusted_p, out$p_value), ]
}

go_names <- setNames(go_info$TERM, go_info$GOID)
go_types <- setNames(go_info$ONTOLOGY, go_info$GOID)
path_types <- setNames(rep("KEGG", length(path_sets)), names(path_sets))

dir.create("results", showWarnings = FALSE)
for (direction in c("up", "down")) {
  genes <- if (direction == "up") up else down
  missing <- setdiff(genes, background)
  cat(direction, "matched:", length(intersect(genes, background)),
      "of", length(genes), "
")
  if (length(missing)) cat("Unmatched:", paste(missing, collapse = ", "), "
")

  go <- enrich(genes, go_sets, go_names, go_types)
  pathway <- enrich(genes, path_sets, path_names, path_types)

  for (kind in c("GO", "KEGG")) {
    tab <- if (kind == "GO") go else pathway
    sig <- subset(tab, adjusted_p < 0.05)
    prefix <- file.path("results", paste(kind, direction, sep = "_"))
    write.csv(tab, paste0(prefix, "_all.csv"), row.names = FALSE)
    write.csv(sig, paste0(prefix, "_significant.csv"), row.names = FALSE)
    cat(kind, direction, "significant terms:", nrow(sig), "
")
  }
}
capture.output(sessionInfo(), file = "results/sessionInfo.txt")
