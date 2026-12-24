## Supplementary Figure 1: ChEMBL against CTD as source of the drugs layer.
##
## Usage: Rscript supp_figure01.R [dir_ChEMBL] [dir_CTD]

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
dC <- if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "MultiplexAnalysis/LayerComplementarity_chembl_clean"
dT <- if (length(args) >= 2 &&
  nzchar(args[2])) args[2] else "MultiplexAnalysis/LayerComplementarity_ctd_clean"
dC <- find_dir(dC)
dT <- find_dir(dT)
TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(d, src) {
  f <- paste0(sub("/$", "", d), "/E_exclusive_null.txt")
  if (!file.exists(f)) stop("Missing ", f)
  E <- fread(f)[set %in% c("Denmark", "Catalonia", "Replicated")]
  E[, `:=`(
    source = src, fold_rec = obs_recovered / null_recovered, q_rec = p.adjust(p_recovered, "BH"),
    q_exc = p.adjust(p_exclusive, "BH"),
    fold_exc = ifelse(null_exclusive > 0, obs_exclusive / null_exclusive, NA_real_)
  )]
  E
}
E <- rbind(rd(dC, "ChEMBL"), rd(dT, "CTD"))
SRC <- c("ChEMBL" = "#9DBFDB", "CTD" = "#EBC58F")
SRCD <- c("ChEMBL" = "#4F86B5", "CTD" = "#B97A2A")
SETS <- c("Replicated", "Denmark", "Catalonia")
SETL <- c(Replicated = "Replicated", Denmark = "Denmark", Catalonia = "Catalonia 0-5 y")
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0),
  strip.background = element_rect(fill = "grey93", colour = NA),
  strip.text = element_text(face = "bold", size = 8.5), panel.grid.major.y = element_blank(),
  axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.spacing = unit(0.5, "lines")
)
panel <- function(D, xcol, qcol, title, tag, ylab, facet = FALSE) {
  D <- copy(D)
  D[, `:=`(fold = get(xcol), q = get(qcol), set = factor(set, SETS))]
  D[, y := (4 - as.integer(set)) + ifelse(source == "ChEMBL", 0.17, -0.17)]
  D[, `:=`(
    sig = !is.na(q) & q <= 0.05,
    lab = ifelse(is.na(fold), "", sprintf("%.1f%s", fold, ifelse(!is.na(q) & q <= 0.05, "*", ""))),
    source = factor(source, names(SRC))
  )]
  p <- ggplot(D, aes(fold, y)) +
    geom_hline(yintercept = c(0.5, 1.5, 2.5, 3.5), colour = "grey88", linewidth = 0.3) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
    geom_point(aes(fill = source, colour = source, shape = sig), size = 2.7, stroke = 0.6) +
    geom_text(aes(label = lab, colour = source),
      hjust = -0.35, size = 3, fontface = "bold",
      show.legend = FALSE
    ) +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 1), guide = "none") +
    scale_fill_manual(values = SRC, name = NULL) +
    scale_colour_manual(values = SRCD, guide = "none") +
    scale_y_continuous(
      breaks = 3:1, labels = if (ylab) SETL[SETS] else NULL, limits = c(0.5, 3.5),
      expand = c(0, 0)
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.3)), breaks = scales::pretty_breaks(4)) +
    guides(fill = guide_legend(
      nrow = 1,
      override.aes = list(shape = 21, colour = unname(SRCD), size = 2.8)
    )) +
    labs(title = paste0("    ", title), x = "Fold over rewired layer", y = NULL, tag = tag) +
    base_th
  if (facet) p <- p + facet_wrap(~layer_lab, nrow = 1, scales = "free_x")
  p
}
Da <- E[layer == "drugs"]
Db <- E[layer %in% c("drugs", "gene")][
  ,
  layer_lab := factor(ifelse(layer == "drugs", "Drugs", "Genes"), c("Drugs", "Genes"))
]
pa <- panel(Da, "fold_rec", "q_rec", "Drugs layer: pairs recovered", "a", TRUE)
pb <- panel(Db, "fold_exc", "q_exc", "Exclusive pairs", "b", FALSE, TRUE)
ga <- ggplotGrob(pa)
gb <- ggplotGrob(pb)
if (length(ga$heights) == length(gb$heights)) {
  h <- grid::unit.pmax(ga$heights, gb$heights)
  ga$heights <- h
  gb$heights <- h
}
pdf(paste0(out_dir, "SupplementaryFigure1", if (nzchar(TAG)) paste0("_", TAG), ".pdf"),
  width = 7.2,
  height = 3.8, useDingbats = FALSE
)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1, 1.8), "null"))))
pushViewport(viewport(layout.pos.col = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(layout.pos.col = 2))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
fwrite(E[
  layer %in% c("drugs", "gene"),
  .(
    source, set, layer, obs_recovered, null_recovered, fold_rec, q_rec, obs_exclusive, null_exclusive,
    fold_exc, q_exc
  )
], paste0(out_dir, "SupplementaryFigure1_source_data.txt"), sep = "\t")
cat("Outputs in ", out_dir, "\n")
