## Figure 8: disease trajectories, direction and paths from COVID-19.
##
## Usage: Rscript figure8.R [DirectedTrajectories_dir] [NetworkPaths_dir]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gtable)
})
args <- commandArgs(trailingOnly = TRUE)
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
d45 <- sub("/$", "", if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "MultiplexAnalysis/DirectedTrajectories_chembl_v2")
d46 <- sub("/$", "", if (length(args) >= 2 &&
  nzchar(args[2])) args[2] else "MultiplexAnalysis/NetworkPaths_chembl_v2")
TAG <- Sys.getenv("HDML_OUT_TAG", "")
PASTEL <- Sys.getenv("HDML_PALETTE", "pastel") != "okabe"
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(d, f) {
  p <- paste0(d, "/", f)
  if (!file.exists(p)) stop("Missing ", p)
  fread(p)
}
SBL <- rd(d45, "steps_by_layer.txt")
AR <- rd(d46, "arrow_alignment.txt")
GS <- rd(d46, "group_stats.txt")
LOW <- if (PASTEL) "#7FA3C7" else "#2166ac"
HIGH <- if (PASTEL) "#E39A7E" else "#b2182b"
th0 <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0, margin = margin(b = 4)),
  plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8), legend.title = element_text(size = 8),
  legend.key.size = unit(0.4, "cm"), strip.background = element_blank(),
  strip.text = element_text(face = "bold", size = 8.5)
)
#### Panel a ####
GR <- c(
  "steps" = "Trajectory steps", "steps_replicated_arrow" = "  with a replicated arrow",
  "steps_catalonia_arrow" = "  with a Catalan arrow",
  "steps_no_catalonia_arrow" = "  without a Catalan arrow",
  "nonadj2" = "Pairs 2 positions apart", "nonadj3" = "Pairs 3 positions apart",
  "danish_other" = "Danish pairs in no trajectory", "none (background)" = "Background"
)
CL <- c(
  "any layer" = "Any layer", "any layer (no miRNA)" = "Any layer, no miRNAs", "symptom" = "Symptoms",
  "gene" = "Genes", "drugs" = "Drugs", "metabolome" = "Metabolome", "methylome" = "Methylome",
  "microbiome" = "Microbiome", "transcriptome" = "Transcriptome", "miRNA" = "miRNAs"
)
P <- SBL[group %in% names(GR) & layer %in% names(CL)]
P[, `:=`(
  star = ifelse(!is.na(q) & q <= 0.01, "**", ifelse(!is.na(q) & q <= 0.05, "*", "")),
  l2 = log2(pmin(pmax(fold, 0.25), 4)), g = factor(GR[group], rev(GR)), l = factor(CL[layer], CL)
)]
pa <- ggplot(P, aes(l, g, fill = l2)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = star), size = 3.6, vjust = 0.75) +
  scale_fill_gradient2(
    low = LOW, mid = "white", high = HIGH, midpoint = 0, limits = c(-2, 2),
    na.value = "grey92", name = "log2 fold (capped)"
  ) +
  scale_x_discrete(position = "top") +
  labs(title = "    Layers support the steps of disease trajectories", x = NULL, y = NULL, tag = "a") +
  th0 +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 0), legend.position = "right",
    plot.margin = margin(5, 10, 5, 5)
  )
#### Panel b ####
B <- AR[group == "NDD" & len %in% c(2, 3)]
B <- rbind(
  B[, .(net, set, len, kind = "Arrow followed", fold = fwd_fold, p = p_fwd)],
  B[, .(net, set, len, kind = "Arrow reversed", fold = rev_fold, p = NA_real_)]
)
SO <- intersect(c("Denmark", "Catalonia", "Replicated"), unique(B$set))
SO <- c(SO, setdiff(unique(B$set), SO))
RL <- as.vector(t(outer(SO, c(2, 3), sprintf, fmt = "%s, length %d")))
B[, `:=`(
  row = factor(sprintf("%s, length %d", set, len), rev(RL)),
  net = factor(ifelse(net == "all", "All layers", "Without miRNAs"), c("All layers", "Without miRNAs")),
  kind = factor(kind, c("Arrow followed", "Arrow reversed"))
)]
CK <- if (PASTEL) c(
  "Arrow followed" = "#C97B57",
  "Arrow reversed" = "#6FA3A0"
) else c("Arrow followed" = "#d95f02", "Arrow reversed" = "#1b9e77")
pb <- ggplot(B, aes(fold, row, colour = kind)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.4) +
  geom_line(aes(group = row), colour = "grey80", linewidth = 0.6) +
  geom_point(size = 2.6) +
  facet_grid(. ~ net) +
  scale_colour_manual(values = CK, name = NULL) +
  scale_x_continuous(breaks = scales::pretty_breaks(3)) +
  labs(title = "    No direction in the layers", x = "Fold over rewired layers", y = NULL, tag = "b") +
  th0 +
  theme(
    legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-4, 0, 0, 0),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3)
  )
#### Panel c ####
C <- GS[stat == "n3"]
C[, `:=`(net = factor(
  ifelse(net == "all", "All layers", "Without miRNAs"),
  c("All layers", "Without miRNAs")
), gtype = factor(gtype, c("random", "chapter", "member", "NDD")))]
C[, rk := frank(z, ties.method = "first"), by = net]
CC <- if (PASTEL) c(
  random = "#C8C8C8", chapter = "#7FA3C7", member = "#F2B49B",
  NDD = "#B03A3A"
) else c(random = "grey70", chapter = "#2166ac", member = "#f4a582", NDD = "#b2182b")
pc <- ggplot(C[order(gtype)], aes(rk, z, colour = gtype, size = gtype)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(alpha = 0.9) +
  facet_wrap(~net, scales = "free_y", ncol = 1) +
  scale_colour_manual(
    values = CC, name = NULL,
    labels = c(
      random = "Random sets", chapter = "Chapters", member = "Single diseases",
      NDD = "Target set"
    )
  ) +
  scale_size_manual(values = c(random = 0.7, chapter = 1.7, member = 1.7, NDD = 3.4), guide = "none") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 2.5))) +
  labs(
    title = "    COVID-19 to neurodegenerative diseases", x = "Destinations ranked by z",
    y = "z of paths of length 3 over rewired layers", tag = "c"
  ) +
  th0 +
  theme(
    legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-4, 0, 0, 0), axis.text.x = element_blank(), axis.ticks.x = element_blank()
  )
fn <- paste0(out_dir, "Figure8", if (nzchar(TAG)) paste0("_", TAG), ".pdf")
pdf(fn, width = 7.2, height = 7.8)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2,
  heights = unit(c(1, 1.15), "null"),
  widths = unit(c(1, 1), "null")
)))
print(pa, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
print(pb, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
print(pc, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
invisible(dev.off())
fwrite(P[, .(group, layer, n_pairs, n_testable, obs_recovered, null_recovered, fold, z, p, q)],
  paste0(out_dir, "Figure8_source_data_a.txt"),
  sep = "\t"
)
fwrite(AR[group == "NDD"], paste0(out_dir, "Figure8_source_data_b.txt"), sep = "\t")
fwrite(C[, .(net, group, gtype, obs, null_mean, null_sd, fold, z, p_ge, rk)],
  paste0(out_dir, "Figure8_source_data_c.txt"),
  sep = "\t"
)
cat("Outputs in ", out_dir, "\n")
