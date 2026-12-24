## Supplementary Figure 11: classes of paths and intermediate diseases between COVID-19 and neurodegenerative diseases.
##
## Usage: HDML_SRC=<chembl|chemblall|ctd> Rscript supp_figure11.R
## Options: HDML_SRC_DIR, HDML_TOP

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gtable)
})
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
find_dir <- function(rel) sub("/$", "", rel)
SRC <- Sys.getenv("HDML_DRUGS", "chembl")
d <- sub("/$", "", Sys.getenv("HDML_PATHS_DIR", paste0("MultiplexAnalysis/NetworkPaths_", SRC, "_v2")))
d <- find_dir(d)
TAG <- Sys.getenv("HDML_OUT_TAG", if (SRC != "chembl") SRC else "")
TOP <- as.integer(Sys.getenv("HDML_TOP", "30"))
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) {
  p <- paste0(d, "/", f)
  if (!file.exists(p)) stop("Missing ", p)
  fread(p)
}
TP <- rd("typed_paths.txt")
NF <- rd("node_flow.txt")
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNA", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
lab_type <- function(x) sapply(
  strsplit(x, ">", fixed = TRUE),
  function(p) paste(ifelse(p %in% names(LAB), LAB[p], p), collapse = " > ")
)
RED <- "#C97B57"
REDD <- "#8F4A2B"
GREY <- "#B8B8B8"
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8), axis.title = element_text(size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0)
)
#### Panel a ####
A <- TP[len == 3 & nm_only == TRUE & q <= 0.05][order(-fold)][seq_len(min(TOP, .N))]
A[, `:=`(lab = lab_type(type), txt = sprintf("%.1f (%s)", fold, formatC(obs, big.mark = ",", format = "d")))]
A[, lab := factor(lab, rev(lab))]
pa <- ggplot(A, aes(fold, lab)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_segment(aes(x = 1, xend = fold, yend = lab), colour = "grey80", linewidth = 0.4) +
  geom_point(shape = 21, size = 2.5, fill = RED, colour = REDD, stroke = 0.4) +
  geom_text(aes(label = txt), hjust = -0.15, size = 2.6) +
  scale_x_continuous(
    expand = expansion(mult = c(0.04, 0.3)), limits = c(0.9, NA),
    breaks = scales::pretty_breaks(4)
  ) +
  labs(title = "    Classes of paths of length 3", x = "Fold over rewired layers", y = NULL, tag = "a") +
  base_th +
  theme(
    panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.3),
    axis.text.y = element_text(size = 7.2)
  )
#### Panel b ####
B <- NF[net == "nomirna" & through > 0]
B[, nm := pmax(null_mean, 0.1)]
B[, arrow := ifelse(xT_Replicated, "Arrow replicated in both cohorts", "Other intermediate diseases")]
B[, arrow := factor(arrow, c("Other intermediate diseases", "Arrow replicated in both cohorts"))]
B <- B[order(arrow)]
lim <- range(c(B$through, B$nm))
pb <- ggplot(B, aes(nm, through)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_point(aes(fill = arrow, colour = arrow, size = arrow), shape = 21, stroke = 0.3) +
  scale_fill_manual(values = c(
    "Other intermediate diseases" = GREY,
    "Arrow replicated in both cohorts" = RED
  ), name = NULL) +
  scale_colour_manual(values = c(
    "Other intermediate diseases" = "grey50",
    "Arrow replicated in both cohorts" = REDD
  ), guide = "none") +
  scale_size_manual(values = c(1.4, 2.8), guide = "none") +
  scale_x_log10(
    limits = lim, breaks = c(0.1, 1, 10, 100, 1000),
    labels = c("<=0.1", "1", "10", "100", "1,000")
  ) +
  scale_y_log10(
    limits = lim, breaks = c(0.1, 1, 10, 100, 1000),
    labels = c("<=0.1", "1", "10", "100", "1,000")
  ) +
  guides(fill = guide_legend(
    nrow = 2,
    override.aes = list(shape = 21, size = 2.8, colour = c("grey50", REDD))
  )) +
  labs(
    title = "    Paths through intermediate diseases", x = "Rewired layers (mean paths)",
    y = "Observed paths", tag = "b"
  ) +
  base_th
LB <- B[xT_Replicated == TRUE]
pb <- if (requireNamespace("ggrepel", quietly = TRUE)) pb +
  ggrepel::geom_text_repel(
    data = LB, aes(label = d), size = 2.8, colour = REDD, min.segment.length = 0.1,
    max.overlaps = Inf, seed = 1
  ) else pb +
  geom_text(data = LB, aes(label = d), size = 2.6, colour = REDD, vjust = -0.8, check_overlap = TRUE)
ga <- ggplotGrob(pa)
gb <- ggplotGrob(pb)
Hh <- max(4.6, 0.15 * nrow(A) + 1.6)
pdf(paste0(out_dir, "SupplementaryFigure11", if (nzchar(TAG)) paste0("_", TAG), ".pdf"),
  width = 7.2,
  height = Hh, useDingbats = FALSE
)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.3, 1), "null"))))
pushViewport(viewport(layout.pos.col = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(
  layout.pos.col = 2, y = unit(0.5, "npc"), height = unit(min(1, 3.8 / Hh), "npc"),
  just = "centre"
))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
fwrite(A[, .(type, len, obs, null_mean, null_sd, fold, z, p_ge, q)],
  paste0(out_dir, "SupplementaryFigure11_source_data_a.txt"),
  sep = "\t"
)
fwrite(B[, .(net, d, name, through, null_mean, null_sd, fold, z, p_ge, q, xT_Replicated)],
  paste0(out_dir, "SupplementaryFigure11_source_data_b.txt"),
  sep = "\t"
)
cat("Outputs in ", out_dir, "\n")
