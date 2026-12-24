## Supplementary Figure 2: comorbid pairs added by transcriptomic subgroups against random partitions.
##
## Usage: Rscript supp_figure02.R [TranscriptomeStratNull_dir]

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
d <- sub("/$", "", if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "MultiplexAnalysis/TranscriptomeStratNull")
d <- find_dir(d)
TAG <- Sys.getenv("HDML_OUT_TAG", "")
CLN <- Sys.getenv("HDML_CLEAN_PAIRS", "0") == "1"
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) {
  p <- paste0(d, "/", f)
  if (!file.exists(p)) stop("Missing ", p)
  fread(p)
}
SETS <- c("Replicated", "Denmark", "Catalonia")
SETL <- c(Replicated = "Replicated", Denmark = "Denmark", Catalonia = "Catalonia 0-5 y")
RED <- "#C97B57"
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank()
)
panel <- function(fm, fs, title, tag, ylab) {
  M <- rd(fm)
  S <- rd(fs)
  M <- M[clean == CLN & set %in% SETS]
  S <- S[clean == CLN & metric == "new_comorbid" & set %in% SETS]
  M[, y := 4 - as.integer(factor(set, SETS))]
  R <- M[net != "real"]
  Rl <- M[net == "real"]
  Rl[, z := S$z[match(set, S$set)]]
  Rl[, lab := sprintf("%d (z = %.1f)", new_comorbid, z)]
  Q <- R[, .(lo = quantile(new_comorbid, 0.025), hi = quantile(new_comorbid, 0.975), mn = mean(new_comorbid)),
    by = y
  ]
  set.seed(1)
  R[, yj := y + runif(.N, -0.22, 0.22)]
  p <- ggplot() +
    geom_hline(yintercept = c(0.5, 1.5, 2.5, 3.5), colour = "grey88", linewidth = 0.3) +
    geom_point(data = R, aes(new_comorbid, yj), colour = "grey70", size = 1, alpha = 0.7) +
    geom_linerange(data = Q, aes(xmin = lo, xmax = hi, y = y), colour = "grey30", linewidth = 0.9) +
    geom_point(data = Q, aes(mn, y), shape = 18, size = 2.6, colour = "grey25") +
    geom_point(
      data = Rl, aes(new_comorbid, y), shape = 21, size = 3.4, fill = RED, colour = "#8F4A2B",
      stroke = 0.5
    ) +
    geom_text(
      data = Rl, aes(new_comorbid, y,
        label = lab,
        hjust = ifelse(new_comorbid > 0.55 * max(Rl$new_comorbid), 1.2, -0.2)
      ), vjust = 0.5, size = 3,
      colour = "#8F4A2B", fontface = "bold"
    ) +
    scale_y_continuous(
      breaks = 3:1, labels = if (ylab) SETL[SETS] else NULL, limits = c(0.5, 3.5),
      expand = c(0, 0)
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.22)), breaks = scales::pretty_breaks(5)) +
    labs(title = paste0("    ", title), x = "New edges that are comorbid pairs", y = NULL, tag = tag) +
    base_th
  list(p = p, src = rbind(
    R[, .(panel = tag, set, net, new_comorbid)],
    Rl[, .(panel = tag, set, net, new_comorbid)]
  ))
}
A <- panel("null_metrics.txt", "null_summary.txt", "All stratified diseases", "a", TRUE)
B <- panel(
  "null_metrics_excl_J45-F31-G30-I73.txt", "null_summary_excl_J45-F31-G30-I73.txt",
  "Without J45, F31, G30, I73", "b", FALSE
)
ga <- ggplotGrob(A$p)
gb <- ggplotGrob(B$p)
if (length(ga$heights) == length(gb$heights)) {
  h <- grid::unit.pmax(ga$heights, gb$heights)
  ga$heights <- h
  gb$heights <- h
}
pdf(paste0(out_dir, "SupplementaryFigure2", if (nzchar(TAG)) paste0("_", TAG), ".pdf"),
  width = 7.2,
  height = 3.2, useDingbats = FALSE
)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.25, 1), "null"))))
pushViewport(viewport(layout.pos.col = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(layout.pos.col = 2))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
fwrite(rbind(A$src, B$src), paste0(out_dir, "SupplementaryFigure2_source_data.txt"), sep = "\t")
cat("Outputs in ", out_dir, "\n")
