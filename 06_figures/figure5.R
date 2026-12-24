## Figure 5: recovery of replicated, Danish-only and Catalan-only pairs.
##
## Usage: Rscript figure5.R [dir_0_5_years] [dir_0_1_year]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gtable)
})
args <- commandArgs(trailingOnly = TRUE)
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
d05 <- if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "MultiplexAnalysis/LayerComplementarity_chembl_noleak_clean"
d01 <- if (length(args) >= 2 &&
  nzchar(args[2])) args[2] else "MultiplexAnalysis/LayerComplementarity_chembl_noleak_clean_cat01"
TAG <- Sys.getenv("HDML_OUT_TAG", "")
PASTEL <- Sys.getenv("HDML_PALETTE", "pastel") != "okabe"
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(d) {
  f <- paste0(sub("/$", "", d), "/F_robust_vs_specific.txt")
  if (!file.exists(f)) stop("Missing ", f)
  fread(f)
}
F5 <- rd(d05)
F1 <- rd(d01)
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
disp <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
SCOL <- if (PASTEL) c(
  "Replicated" = "#E6B8A2", "Denmark only" = "#B7D3A8",
  "Catalonia only" = "#B9B3D6"
) else c(
  "Replicated" = "#d95f02", "Denmark only" = "#66a61e",
  "Catalonia only" = "#7570b3"
)
SDARK <- if (PASTEL) c(
  "Replicated" = "#C97B57", "Denmark only" = "#6FA055",
  "Catalonia only" = "#7C73B5"
) else SCOL
lay <- union(F5$layer, F1$layer)
r5 <- F5[set == "Replicated"]$fold_recovered[match(lay, F5[set == "Replicated"]$layer)]
ord <- lay[order(-r5, na.last = TRUE)]
nL <- length(ord)
ypos <- setNames(rev(seq_len(nL)), ord)
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0),
  panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank()
)
panel <- function(FG, title, tag, ylab) {
  Fb <- copy(FG)[, y := ypos[layer] +
    c("Replicated" = 0.26, "Denmark only" = 0, "Catalonia only" = -0.26)[set]]
  Fb[, `:=`(
    set = factor(set, names(SCOL)), sig = q_recovered <= 0.05,
    lab = ifelse(q_recovered <= 0.05, sprintf("%.1f*", fold_recovered), "")
  )]
  ggplot(Fb, aes(fold_recovered, y)) +
    geom_hline(yintercept = seq(0.5, nL + 0.5, 1), colour = "grey88", linewidth = 0.3) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
    geom_point(aes(fill = set, colour = set, shape = sig), size = 2.6, stroke = 0.5) +
    geom_text(aes(label = lab, colour = set),
      hjust = -0.35, size = 3, fontface = "bold",
      show.legend = FALSE
    ) +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 1), guide = "none") +
    scale_fill_manual(values = SCOL, name = NULL) +
    scale_colour_manual(values = SDARK, name = NULL, guide = "none") +
    scale_y_continuous(
      breaks = unname(ypos), labels = if (ylab) disp(names(ypos)) else NULL,
      limits = c(0.5, nL + 0.5), expand = c(0, 0)
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.12)), breaks = scales::pretty_breaks(5)) +
    guides(fill = guide_legend(
      nrow = 3, byrow = TRUE,
      override.aes = list(shape = 21, colour = unname(SDARK), size = 2.8)
    )) +
    labs(
      title = paste0("    ", title),
      x = "Fold over rewired layer\n(* BH q <= 0.05; open symbols, not significant)", y = NULL, tag = tag
    ) +
    base_th
}
pa <- panel(F5, "Catalonia, 0-5 years", "a", TRUE)
pb <- panel(F1, "Catalonia, 0-1 years", "b", FALSE)
ga <- ggplotGrob(pa)
gb <- ggplotGrob(pb)
if (length(ga$heights) == length(gb$heights)) {
  h <- grid::unit.pmax(ga$heights, gb$heights)
  ga$heights <- h
  gb$heights <- h
}
pdf(paste0(out_dir, "Figure5", if (nzchar(TAG)) paste0("_", TAG), ".pdf"), width = 7.2, height = 4.4)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.2, 1), "null"))))
pushViewport(viewport(layout.pos.col = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(layout.pos.col = 2))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
fwrite(rbind(F5[, window := "0-5"], F1[, window := "0-1"], fill = TRUE),
  paste0(out_dir, "Figure5_source_data.txt"),
  sep = "\t"
)
cat("Outputs in ", out_dir, "\n")
