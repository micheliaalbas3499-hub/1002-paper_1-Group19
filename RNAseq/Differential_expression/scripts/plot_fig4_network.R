# Figure 4 | RNA-seq of reconstructed EC versus parental yeast
# Run from Differential_expression with Rscript scripts/plot_fig4_network.R.
folder <- 'results'
input <- read.csv(file.path(folder, "fig4_pathway_genes.csv"),
                  encoding = "UTF-8", stringsAsFactors = FALSE)
stopifnot(nrow(input) == 59, !anyDuplicated(input$gene),
          !anyDuplicated(input$gene_id), all(is.finite(input$log2FoldChange)),
          all(is.finite(input$padj)), all(input$padj >= 0 & input$padj <= 1))
up <- input$padj < 0.01 & input$log2FoldChange > 0
down <- input$padj < 0.01 & input$log2FoldChange < 0
palette <- c(up = "#76B8F4", down = "#FFDC60", neutral = "#FFFFFF")
fills <- setNames(rep(palette["neutral"], nrow(input)), input$gene)
fills[up] <- palette["up"]
fills[down] <- palette["down"]

draw_network <- function() {
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans", lend = 1)
  plot.new()
  plot.window(c(0, 124), c(0, 160), asp = 1)
  ink <- "#172E40"
  edge <- "#466074"
  used <- character()

  label <- function(x, y, value, size = 0.89, bold = FALSE, col = ink) {
    text(x, y, value, cex = size, col = col, font = if (bold) 2 else 1)
  }
  arrow <- function(x1, y1, x2, y2, both = FALSE, dashed = FALSE) {
    arrows(x1, y1, x2, y2, length = 0.085, angle = 24, lwd = 1.45,
           col = edge, code = if (both) 3 else 2, lty = if (dashed) 2 else 1)
  }
  route <- function(x, y) {
    n <- length(x)
    lines(x[-n], y[-n], col = edge, lwd = 1.45)
    arrow(x[n-1], y[n-1], x[n], y[n])
  }
  genes <- function(x, y, names, step = 6.35) {
    ids <- strsplit(names, " ", fixed = TRUE)[[1]]
    stopifnot(all(ids %in% names(fills)))
    used <<- c(used, ids)
    centers <- x + (seq_along(ids) - 1) * step
    half <- pmax(2.94, strwidth(ids, cex = 0.73) / 2 + 0.55)
    rect(centers - half, y - 1.5, centers + half, y + 1.5,
         col = fills[ids], border = "#5E7383", lwd = 0.85)
    label(centers, y, ids, 0.73)
  }

  label(62, 155.5, "Central carbon metabolism", 1.45, TRUE)
  label(62, 151.2, "RNA-seq   |   Reconstructed EC vs parental strain   |   DESeq2, padj < 0.01", 0.93)
  lx <- c(13, 43, 74)
  rect(lx, 145, lx + 4, 148, col = palette, border = edge)
  text(lx + 5.2, 146.5, c(paste("Upregulated", sum(up)),
       paste("Downregulated", sum(down)), paste("Not significant", sum(!up & !down))),
       adj = 0, cex = 0.87, col = ink)

  rect(2, 89, 46, 142, col = "#F7ECF9", border = NA)
  rect(46, 50, 82, 142, col = "#FFF4E7", border = NA)
  rect(82, 89, 122, 142, col = "#EAF7ED", border = NA)
  rect(10, 1, 114, 49, col = "#EDF4FC", border = NA)
  label(24, 139, "Methanol metabolism", 1, TRUE, "#843793")
  label(64, 139, "Glycolysis", 1, TRUE, "#A45509")
  label(102, 139, "Pentose phosphate pathway", 1, TRUE, "#236F43")

  # Glycolysis and the reverse reaction catalysed by FBP1.
  nodes <- c("Glucose", "G6P", "F6P", "F1,6BP", "GAP",
             "1,3BPG", "3PG", "2PG", "PEP", "Pyruvate")
  y <- 134 - (0:9) * 9
  label(58, y, nodes)
  for (j in 1:9) {
    arrow(58, y[j] - 1.6, 58, y[j+1] + 1.6, both = j %in% c(2, 4:8))
  }
  genes(65, 129.5, "HXK1 HXK2 GLK1")
  genes(65, 120.5, "PGI1")
  genes(65, 111.5, "PFK1 PFK2")
  arrow(51, 108.5, 51, 114.5)
  genes(46.5, 111.5, "FBP1")
  genes(65, 102.5, "FBA1")
  genes(65, 93.5, "TDH1 TDH2 TDH3")
  genes(65, 84.5, "PGK1")
  genes(65, 75.5, "GPM1")
  genes(65, 66.5, "ENO1 ENO2")
  genes(65, 57.5, "PYK1 PYK2")

  # Methanol oxidation and proposed assimilation.
  label(8, 116, "MeOH")
  label(24, 116, "FORM")
  label(24, 125, "Formate")
  label(24, 134, "CO2")
  arrow(12, 116, 20, 116, dashed = TRUE)
  label(16, 118.1, "?")
  genes(16, 112.6, "ADH2")
  arrow(24, 117.6, 24, 123.4)
  arrow(24, 126.6, 24, 132.4)
  genes(8, 121.5, "SFA1 YJL068C", step = 8.2)
  genes(16, 129.5, "FDH1")
  label(36, 125, "Xu5P")
  label(36, 106, "?")
  arrow(36, 123.3, 36, 108, dashed = TRUE)
  arrow(27, 114.5, 34.5, 107.5, dashed = TRUE)
  arrow(34, 105, 11, 99.3, dashed = TRUE)
  arrow(38, 105, 54, 99.3, dashed = TRUE)
  label(8, 98, "DHA")
  label(36, 98, "DHAP")
  arrow(11, 98, 32, 98)
  genes(17, 93.5, "DAK1 DAK2")
  arrow(40, 98, 54, 98, both = TRUE)
  genes(47, 93.5, "TPI1")
  text(4, 85.5, "Dashed arrows indicate proposed reactions.", adj = 0, cex = 0.78, col = edge)

  # Oxidative and non-oxidative pentose phosphate pathways.
  route(c(61.5, 85, 85, 88), c(125, 125, 133, 133))
  label(92, 133, "6PGL")
  label(106, 133, "6PGC")
  label(106, 125, "Ru5P")
  arrow(96, 133, 102, 133)
  arrow(106, 131.5, 106, 126.5)
  label(91, 116, "Xu5P")
  label(115, 116, "R5P")
  arrow(102.5, 124, 94, 117.5, both = TRUE)
  arrow(108.5, 123.5, 113, 117.5, both = TRUE)
  genes(91, 121.5, "RPE1")
  genes(117, 121.5, "RKI1")
  label(103, 108, "S7P + GAP")
  arrow(93, 114.5, 99, 109.6)
  arrow(113, 114.5, 107, 109.6)
  genes(100, 115, "TKL1 TKL2")
  label(103, 100, "F6P + E4P")
  arrow(103, 106.4, 103, 101.6, both = TRUE)
  genes(111, 104, "TAL1 NQM1")
  label(103, 91.5, "F6P + GAP")
  arrow(103, 98.4, 103, 93.1)
  genes(111, 96, "TKL1 TKL2")
  label(91, 96, "Xu5P")
  arrow(92, 94.4, 97, 92.4)
  route(c(97, 84, 84, 61.5), c(100, 100, 116, 116))
  route(c(97, 86, 86, 61.5), c(91.5, 91.5, 98, 98))

  # Fermentation branch.
  label(89, 53, "ACAL")
  label(113, 53, "Acetate")
  label(89, 78, "Ethanol")
  arrow(64, 53, 85, 53)
  genes(68, 49.5, "PDC1 PDC5 PDC6")
  arrow(93, 53, 107, 53)
  genes(100, 49.5, "ALD6")
  arrow(89, 55, 89, 76, both = TRUE)
  genes(97, 68, "ADH1 ADH2 ADH3")
  genes(97, 63, "ADH4 ADH5 SFA1")
  text(12, 52, "Cytosol", adj = 0, cex = 0.85, col = edge)
  text(12, 46, "Mitochondria", adj = 0, cex = 0.9, font = 2, col = edge)
  arrow(58, 51, 58, 47.5)
  label(58, 46, "Pyruvate")
  arrow(58, 44.6, 58, 42.1)
  genes(65, 43.5, "PDA1")
  label(58, 40.5, "ACCoA")

  # TCA cycle, clockwise from oxaloacetate. Each arc ends before the next label.
  center <- c(58, 21.5)
  radius <- 16
  angle <- seq(-22.5, 337.5, by = 45)
  point <- function(degrees, r = radius) {
    a <- degrees * pi / 180
    cbind(center[1] + r * sin(a), center[2] + r * cos(a))
  }
  arc <- function(start, end, r = radius, both = FALSE) {
    xy <- point(seq(start, end, length.out = 65), r)
    lines(xy, col = edge, lwd = 1.55)
    arrow(xy[61,1], xy[61,2], xy[65,1], xy[65,2])
    if (both) arrow(xy[5,1], xy[5,2], xy[1,1], xy[1,2])
  }
  xy <- point(angle[1:8])
  xy[5, 1] <- xy[5, 1] + 1.4
  xy[6, 1] <- xy[6, 1] - 0.6
  label(xy[,1], xy[,2], c("OA", "CIT", "ICI", "AKG", "SUCCCoA", "SUCC", "FUM", "MAL"),
        0.94, TRUE)
  for (j in 1:8) {
    start <- angle[j] + if (j == 5) 14 else 9
    end <- angle[j+1] - if (j == 4) 14 else 9
    arc(start, end, both = j %in% c(2, 7, 8))
  }
  arrow(58, 39.1, 58, 37.5)
  genes(71, 39.5, "CIT1 CIT2")
  genes(77, 33, "ACO1 ACO2")
  genes(80, 21.5, "IDH1 IDH2 IDP1")
  genes(78, 10, "KGD1 KGD2")
  genes(54.8, 2.9, "LSC1 LSC2")
  genes(21, 10, "SDH1 SDH2 SDH3 SDH4")
  arc(238, 216, r = 13.2)
  genes(28, 16, "OSM1 FRD1")
  genes(34, 22.5, "FUM1")
  genes(37, 33, "MDH1")
  route(c(40, 29, 29, 52), c(27.6, 27.6, 46, 46))
  genes(35, 41, "MAE1")
  label(100, 5, "TCA cycle", 1.12, TRUE, "#275985")
  key <- c(ACCoA = "Acetyl-CoA", OA = "Oxaloacetate", CIT = "Citrate",
           ICI = "Isocitrate", GLYOX = "Glyoxylate", AKG = "2-Oxoglutarate",
           SUCCCoA = "Succinyl-CoA", SUCC = "Succinate", FUM = "Fumarate", MAL = "Malate")
  key_y <- 43 - (0:9) * 3.5
  text(98, key_y, names(key), adj = 0, cex = 0.69, col = edge, font = 2)
  text(105.5, key_y, key, adj = 0, cex = 0.69, col = edge)

  # Glyoxylate shunt: ICI splits into succinate and glyoxylate.
  # Glyoxylate and a second acetyl-CoA feed malate synthesis.
  label(58, 27.6, "GLYOX", 0.88, TRUE)
  label(58, 33.2, "ACCoA", 0.8)
  arrow(69.7, 27.6, 62.7, 27.6)
  route(c(66, 66, 52, 52), c(27.6, 14, 14, 8.7))
  arrow(53.3, 27.6, 46.8, 27.6)
  route(c(54, 49, 49), c(33.2, 33.2, 27.6))
  label(57.5, 19.5, "Glyoxylate shunt", 0.75, FALSE, "#3C657F")
  stopifnot(setequal(used, input$gene))
}

render <- function(path) {
  if (endsWith(path, ".pdf")) {
    cairo_pdf(path, width = 12.4, height = 16, pointsize = 12)
  } else {
    png(path, width = 12.4, height = 16, units = "in", res = 300,
        type = "cairo", pointsize = 12)
  }
  on.exit(dev.off())
  draw_network()
}
for (ext in c(".pdf", ".png")) {
  path <- file.path(folder, paste0("Figure4_RNAseq_network", ext))
  render(path)
  message("Saved ", path)
}

