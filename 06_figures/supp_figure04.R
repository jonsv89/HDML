## Supplementary Figure 4: shared genes under the curveball null.
##
## Usage: Rscript supp_figure04.R [RobustComorbidity_dir] [curveball_dir]
## Options: HDML_NOPSY_DIR (analysis without PsyGeNET-only associations)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gtable)
})
args <- commandArgs(trailingOnly = TRUE)
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
find_dir <- function(rel) sub("/$", "", rel)
dR <- find_dir(if (length(args) >= 1 && nzchar(args[1])) args[1] else "MultiplexAnalysis/RobustComorbidity")
dC <- find_dir(if (length(args) >= 2 &&
  nzchar(args[2])) args[2] else "MultiplexAnalysis/LayerComplementarity_curveball")
dN <- Sys.getenv("HDML_NOPSY_DIR", "")
if (!nzchar(dN)) {
  g <- Sys.glob(file.path("MultiplexAnalysis", "RobustComorbidity*[Pp]sy[Gg]enet*"))
  if (length(g)) dN <- g[1]
}
TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(d, f) {
  p <- paste0(sub("/$", "", d), "/", f)
  if (!file.exists(p)) stop("Missing ", p)
  fread(p)
}
G <- rd(dR, "A_group_comparison_filtered.txt")[comparison == "replicated vs Catalonia only"][
  ,
  source := "All DisGeNET associations"
]
if (nzchar(dN) && file.exists(paste0(dN, "/A_group_comparison_filtered.txt"))) {
  GN <- fread(paste0(dN, "/A_group_comparison_filtered.txt"))[comparison == "replicated vs Catalonia only"][
    ,
    source := "Without PsyGeNET-only associations"
  ]
  G <- rbind(G, GN)
  cat("Without-PsyGeNET analysis read from", dN, "\n")
} else cat("No analysis without PsyGeNET-only associations found: panel a shows the DisGeNET analysis only\n")
FL <- c(
  "all pairs" = "All pairs", "no same block" = "Without pairs in the same\nICD-10 block",
  "no same block, no R codes" = "Without same block and\nsymptom/sign (R) codes",
  "different letter only" = "Pairs of different\nICD-10 chapter letter"
)
G <- G[filter %in% names(FL)]
G[, `:=`(
  filter = factor(FL[filter], rev(unname(FL))),
  source = factor(source, c("All DisGeNET associations", "Without PsyGeNET-only associations"))
)]
B <- rd(dC, "B_redundancy_Replicated.txt")
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs_chembl = "Drugs (ChEMBL)", drugs_ctd = "Drugs (CTD)", microbiome = "Microbiome",
  metabolome = "Metabolome", methylome = "Methylome"
)
CLS <- c(
  "shared with another layer" = "Shared with another layer",
  "exclusive (others testable)" = "Exclusive to the layer",
  "coverage only (no other layer testable)" = "Only layer able to test"
)
CCOL <- c(
  "Shared with another layer" = "#D3DCE6", "Exclusive to the layer" = "#7FA3C7",
  "Only layer able to test" = "#EDEDED"
)
ZC <- c("All DisGeNET associations" = "#C97B57", "Without PsyGeNET-only associations" = "#7C73B5")
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0, margin = margin(l = 16, b = 6)),
  plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0),
  panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank()
)
G[, `:=`(lab = sprintf("%.1f", OR_adj), yy = as.integer(filter) +
  if (nlevels(droplevels(source)) > 1) ifelse(source == "All DisGeNET associations", 0.17, -0.17) else 0)]
pa <- ggplot(G, aes(OR_adj, yy)) +
  geom_hline(yintercept = seq(0.5, nlevels(G$filter) + 0.5, 1), colour = "grey88", linewidth = 0.3) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = source), linewidth = 0.8) +
  geom_point(aes(fill = source, colour = source), shape = 21, size = 2.8, stroke = 0.5) +
  geom_text(aes(x = hi, label = lab, colour = source),
    hjust = -0.3, size = 3, fontface = "bold",
    show.legend = FALSE
  ) +
  scale_colour_manual(values = c(
    "All DisGeNET associations" = "#8F4A2B",
    "Without PsyGeNET-only associations" = "#5A5190"
  ), name = NULL, guide = "none") +
  scale_fill_manual(values = ZC, name = NULL, drop = TRUE) +
  guides(fill = guide_legend(
    nrow = 2,
    override.aes = list(
      shape = 21,
      colour = c("#8F4A2B", "#5A5190")[seq_len(nlevels(droplevels(G$source)))], size = 2.8
    )
  )) +
  scale_y_continuous(
    breaks = seq_len(nlevels(G$filter)), labels = levels(G$filter),
    limits = c(0.5, nlevels(G$filter) + 0.5), expand = c(0, 0)
  ) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20), expand = expansion(mult = c(0.05, 0.2))) +
  labs(
    title = "    Genes shared above the curveball null", x = "Odds ratio (log scale)", y = NULL,
    tag = "a"
  ) +
  base_th
B[, class := factor(CLS[class], names(CCOL))]
tot <- B[, .(total = sum(n)), by = layer][order(-total)]
lay <- tot$layer
nL <- length(lay)
ypos <- setNames(rev(seq_len(nL)), lay)
Ba <- copy(B)[, y := ypos[layer]]
setorder(Ba, layer, class)
Ba[, `:=`(xmax = cumsum(n), xmin = cumsum(n) - n), by = layer]
Ba[, lab := ifelse(class == "Exclusive to the layer" & n >= 0.07 * max(tot$total),
  formatC(n, big.mark = ",", format = "d"), ""
)]
Ta <- tot[, y := ypos[layer]]
pb <- ggplot(Ba) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.38, ymax = y + 0.38, fill = class),
    colour = "grey35",
    linewidth = 0.25
  ) +
  geom_text(aes(x = (xmin + xmax) / 2, y = y, label = lab), size = 2.9) +
  geom_text(
    data = Ta, aes(x = total, y = y, label = formatC(total, big.mark = ",", format = "d")),
    hjust = -0.2, size = 3
  ) +
  scale_fill_manual(values = CCOL, name = NULL, guide = guide_legend(nrow = 3, byrow = TRUE)) +
  scale_y_continuous(
    breaks = unname(ypos),
    labels = ifelse(names(ypos) %in% names(LAB), LAB[names(ypos)], names(ypos)), limits = c(0.5, nL + 0.5),
    expand = c(0, 0)
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.17)), labels = scales::comma) +
  labs(
    title = "    Replicated pairs supported by each layer", x = "Replicated pairs supported", y = NULL,
    tag = "b"
  ) +
  base_th +
  theme(panel.grid.major.y = element_blank())
ga <- ggplotGrob(pa)
gb <- ggplotGrob(pb)
if (length(ga$heights) == length(gb$heights)) {
  h <- grid::unit.pmax(ga$heights, gb$heights)
  ga$heights <- h
  gb$heights <- h
}
pdf(paste0(out_dir, "SupplementaryFigure4", if (nzchar(TAG)) paste0("_", TAG), ".pdf"),
  width = 7.2,
  height = 4.2, useDingbats = FALSE
)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1, 1), "null"))))
pushViewport(viewport(layout.pos.col = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(layout.pos.col = 2))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
fwrite(G[, .(source, filter, comparison, OR_adj, lo, hi, p)],
  paste0(out_dir, "SupplementaryFigure4_source_data_a.txt"),
  sep = "\t"
)
fwrite(B, paste0(out_dir, "SupplementaryFigure4_source_data_b.txt"), sep = "\t")
cat("Outputs in ", out_dir, "\n")
