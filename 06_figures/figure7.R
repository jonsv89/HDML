## Figure 7: hidden annotations predicted from comorbid neighbours.
##
## Usage: Rscript figure7.R [NeighborHoldout_dir]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gtable)
})
args <- commandArgs(trailingOnly = TRUE)
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
dr <- sub("/$", "", if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "MultiplexAnalysis/NeighborHoldout")
TAG <- Sys.getenv("HDML_OUT_TAG", "")
PASTEL <- Sys.getenv("HDML_PALETTE", "pastel") != "okabe"
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
SM <- fread(paste0(dr, "/summary.txt"))
TT <- if (file.exists(paste0(dr, "/tests.txt"))) fread(paste0(dr, "/tests.txt")) else NULL
LAB <- c(
  symptom = "Symptoms", drugs = "Drugs", gene = "Genes", miRNA = "miRNAs", metabolome = "Metabolome",
  microbiome = "Microbiome", transcriptome = "Transcriptome", methylome = "Methylome"
)
SETS <- c("Replicated", "Denmark only", "Catalonia only")
if (!any(SETS %in% SM$set)) SETS <- unique(SM$set)
SM <- SM[set %in% SETS]
lay <- intersect(names(LAB), unique(SM$layer))
lay <- c(lay, setdiff(unique(SM$layer), lay))
SM[, `:=`(
  layer = factor(layer, lay, labels = ifelse(lay %in% names(LAB), LAB[lay], lay)),
  set = factor(set, SETS), lo = mean_auc_strat - 1.96 * se_strat, hi = mean_auc_strat + 1.96 * se_strat
)]
CA <- if (PASTEL) c(
  "Random neighbours" = "#A6A6A6",
  "Comorbid neighbours" = "#C97B57"
) else c(
  "Random neighbours" = "grey55",
  "Comorbid neighbours" = "#d95f02"
)
CB <- if (PASTEL) c(
  "Own-layer similarity" = "#6FA3A0", "+ random neighbours" = "#A6A6A6",
  "+ comorbid neighbours" = "#C97B57"
) else c(
  "Own-layer similarity" = "#1b9e77",
  "+ random neighbours" = "grey55", "+ comorbid neighbours" = "#d95f02"
)
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0),
  panel.spacing.x = unit(0.35, "cm"),
  panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3)
)
stars <- function(contrast) {
  if (is.null(TT)) return(NULL)
  t <- TT[contrast == get("contrast", parent.frame()) | TRUE][0]
  NULL
}
star_tab <- function(ctr) {
  if (is.null(TT)) return(data.table(layer = character(), set = character(), star = logical()))
  TT[contrast == ctr & !is.na(q), .(layer, set, star = q <= 0.05 & delta > 0)]
}
mk <- function(types, cols, ctr, title, tag, ylab, xlab, newn) {
  D <- SM[type %in% names(types)]
  D[, tp := factor(types[type], names(cols))]
  S <- star_tab(ctr)
  S[, `:=`(
    layer = factor(layer, lay, labels = ifelse(lay %in% names(LAB), LAB[lay], lay)),
    set = factor(set, SETS)
  )]
  top <- D[, .(y = max(hi, na.rm = TRUE)), by = .(layer, set)]
  S <- merge(S[star == TRUE], top, by = c("layer", "set"))
  p <- ggplot(D, aes(set, mean_auc_strat, colour = tp)) +
    {
      if (tag == "a") geom_hline(yintercept = 0.5, linetype = 2, colour = "grey50", linewidth = 0.4)
    } +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.65), size = 0.3, linewidth = 0.5) +
    scale_colour_manual(values = cols, name = NULL) +
    facet_grid(. ~ layer) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.1))) +
    labs(title = paste0("    ", title), x = NULL, y = ylab, tag = tag) +
    base_th
  if (nrow(S)) p <- p + geom_text(
    data = S, aes(set, y + 0.02, label = "*"), inherit.aes = FALSE, size = 5,
    vjust = 0.4
  )
  if (!xlab) p <- p + theme(axis.text.x = element_blank())
  if (xlab) p <- p + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  list(p = p, D = D, S = S)
}
A <- mk(
  c(random = "Random neighbours", comorbid = "Comorbid neighbours"), CA, "comorbid - random",
  "Hidden annotations predicted from comorbid neighbours", "a", "Adjusted AUC", FALSE
)
B <- mk(
  c(
    sim_same = "Own-layer similarity", `sim_same+random` = "+ random neighbours",
    `sim_same+comorbid` = "+ comorbid neighbours"
  ), CB,
  "own-layer similarity + comorbid - own-layer similarity",
  "Added value of comorbid neighbours over own-layer similarity", "b", "Adjusted AUC", TRUE
)
ga <- ggplotGrob(A$p)
gb <- ggplotGrob(B$p)
if (length(ga$widths) == length(gb$widths)) {
  w <- grid::unit.pmax(ga$widths, gb$widths)
  ga$widths <- w
  gb$widths <- w
}
pdf(paste0(out_dir, "Figure7", if (nzchar(TAG)) paste0("_", TAG), ".pdf"), width = 7.2, height = 6.6)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.9, 1.2), "null"))))
pushViewport(viewport(layout.pos.row = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(layout.pos.row = 2))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
SD <- rbind(
  A$D[, .(panel = "a", layer, set, type, n_diseases, mean_auc_strat, se_strat)],
  B$D[, .(panel = "b", layer, set, type, n_diseases, mean_auc_strat, se_strat)]
)
fwrite(SD, paste0(out_dir, "Figure7_source_data.txt"), sep = "\t")
cat("Outputs in ", out_dir, "\n")
