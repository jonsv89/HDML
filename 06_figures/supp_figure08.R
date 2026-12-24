## Supplementary Figure 8: layers of HDML that predict the genetic layer. Odds ratio (95% CI) of
## a genetic-layer edge for an edge in each layer; circles also adjust for literature, open symbols
## are not significant.
##
## Usage: Rscript supp_figure08.R [GeneticCorrelation_dir]
## Input : C_layers.txt of 03_genetics/06_genetic_layer.R
## Output: MultiplexAnalysis/Figures/SupplementaryFigure8.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "MultiplexAnalysis/GeneticCorrelation_chembl_noleak_q001"
out_dir <- "MultiplexAnalysis/Figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

LAYER <- c(
  symptom = "Symptoms", drugs = "Drugs", gene = "Genes", miRNA = "miRNA",
  microbiome = "Microbiome", metabolome = "Metabolome", transcriptome = "Transcriptome"
)
SOURCE <- c(finngen = "FinnGen", ukb = "UK Biobank", replicated = "Replicated (both)")
COL <- c("FinnGen" = "#5A9BD5", "UK Biobank" = "#E59A63", "Replicated (both)" = "#6FB58A")
ADJ <- c("+ literature" = "adjusted: degree, precision, literature", "degrees + precision" = "adjusted: degree, precision")

d <- fread(file.path(dir, "C_layers.txt"))
d <- d[pairs == "all clean pairs" & layer %in% names(LAYER) & genetic %in% names(SOURCE)]
d[, `:=`(
  row = match(layer, rev(names(LAYER))), source = factor(SOURCE[genetic], SOURCE),
  adj = factor(ADJ[adjustment], ADJ)
)]
d[, y := row + ifelse(adj == ADJ[1], 0.17, -0.17)]
## the axis is cut at 0.1 and 100; arrows mark the intervals that go beyond ##
d[, `:=`(lo_cut = pmax(lo, 0.1), hi_cut = pmin(hi, 100), or_cut = ifelse(OR >= 0.1 & OR <= 100, OR, NA))]
## filled symbols for the significant estimates ##
d[, sig := ifelse(!is.na(q) & q <= 0.05, genetic, "ns")]

## layers without any estimate in a source ##
none <- CJ(row = seq_along(LAYER), source = factor(levels(d$source), levels(d$source)))[!d, on = .(row, source)]
## extra legend key for the open symbols ##
KEY <- "open: not significant"
key <- data.table(or_cut = NA_real_, y = NA_real_, adj = factor(KEY, c(ADJ, KEY)), source = d$source[1])
d[, adj := factor(adj, c(ADJ, KEY))]

tip <- arrow(length = unit(0.05, "inches"))
p <- ggplot(d, aes(or_cut, y, colour = source)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#8A8A8A", linewidth = 0.3) +
  geom_segment(aes(x = lo_cut, xend = hi_cut, yend = y), linewidth = 0.45) +
  geom_segment(data = d[lo < 0.1], aes(x = 1, xend = 0.1, yend = y), linewidth = 0.45, arrow = tip) +
  geom_segment(data = d[hi > 100], aes(x = 1, xend = 100, yend = y), linewidth = 0.45, arrow = tip) +
  geom_point(aes(shape = adj, fill = sig), size = 1.8, na.rm = TRUE) +
  geom_point(data = key, aes(shape = adj), colour = "#8A8A8A", na.rm = TRUE) +
  facet_wrap(~source, nrow = 1) +
  scale_x_log10(limits = c(0.1, 100), breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100")) +
  scale_y_continuous(breaks = seq_along(LAYER), labels = rev(unname(LAYER)), limits = c(0.5, length(LAYER) + 0.5)) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_shape_manual(values = c(21, 24, 22), drop = FALSE) +
  scale_fill_manual(values = c(setNames(COL, names(SOURCE)), ns = "white"), guide = "none") +
  guides(shape = guide_legend(override.aes = list(colour = "#8A8A8A", fill = c("#8A8A8A", "#8A8A8A", "white"), size = 2))) +
  labs(x = "Odds ratio (95% CI) of a genetic-layer edge for an edge in the layer (log scale)", y = NULL) +
  theme_classic(base_size = 8) +
  theme(
    axis.text = element_text(colour = "black"), strip.background = element_blank(),
    strip.text = element_text(face = "bold"), legend.title = element_blank(), legend.position = "bottom"
  )
if (nrow(none)) {
  p <- p + geom_text(data = none, aes(x = 3.2, y = row), label = "not estimable", colour = "#8A8A8A", size = 2.2, inherit.aes = FALSE)
}
ggsave(file.path(out_dir, "SupplementaryFigure8.pdf"), p, width = 7.2, height = 3.2)
