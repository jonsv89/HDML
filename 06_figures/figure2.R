## Figure 2: comorbid pairs recovered by each layer and z over rewired layers.
##
## Usage: Rscript figure2.R [LayerComplementarity_dir]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gtable)
})
args <- commandArgs(trailingOnly = TRUE)
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
dr <- if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "MultiplexAnalysis/LayerComplementarity_chembl_noleak_clean"
if (!grepl("/$", dr)) dr <- paste0(dr, "/")
TAG <- Sys.getenv("HDML_OUT_TAG", "")
PASTEL <- Sys.getenv("HDML_PALETTE", "pastel") != "okabe"
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fB <- paste0(dr, "B_redundancy_Replicated.txt")
fF <- paste0(dr, "F_robust_vs_specific.txt")
for (f in c(fB, fF)) if (!file.exists(f)) stop(
  "Missing ", f,
  " (run 02_layer_recovery.R with HDML_NULL > 0 first)"
)
B <- fread(fB)
FG <- fread(fF)
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
CLS <- c(
  "shared with another layer" = "Shared with another layer",
  "exclusive (others testable)" = "Exclusive to the layer",
  "coverage only (no other layer testable)" = "Only layer able to test"
)
CCOL <- if (PASTEL) c(
  "Shared with another layer" = "#D3DCE6", "Exclusive to the layer" = "#7FA3C7",
  "Only layer able to test" = "#EDEDED"
) else
  c(
    "Shared with another layer" = "#1b9e77", "Exclusive to the layer" = "#d95f02",
    "Only layer able to test" = "#bdbdbd"
  )
SCOL <- if (PASTEL) c(
  "Replicated" = "#E6B8A2", "Denmark only" = "#B7D3A8",
  "Catalonia only" = "#B9B3D6"
) else c(
  "Replicated" = "#d95f02", "Denmark only" = "#66a61e",
  "Catalonia only" = "#7570b3"
)
# darker tone for the points (pastel fills are too faint on white)
SDARK <- if (PASTEL) c(
  "Replicated" = "#C97B57", "Denmark only" = "#6FA055",
  "Catalonia only" = "#7C73B5"
) else SCOL
B[, class := factor(CLS[class], names(CCOL))]
tot <- B[, .(total = sum(n), excl = sum(n[class == "Exclusive to the layer"])), by = layer]
lay <- union(FG$layer, B$layer)
# same order in both panels (by pairs recovered)
ord <- lay[order(-tot$total[match(lay, tot$layer)], na.last = TRUE)]
nL <- length(ord)
ypos <- setNames(rev(seq_len(nL)), ord)
disp <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0, margin = margin(l = 16, b = 6)),
  plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0),
  panel.grid.major.y = element_blank()
)
#### Panel a ####
Ba <- copy(B)[, y := ypos[layer]]
setorder(Ba, layer, class)
Ba[, `:=`(xmax = cumsum(n), xmin = cumsum(n) - n), by = layer]
Ba[, lab := ifelse(class == "Exclusive to the layer" & n >= 0.07 * max(tot$total),
  formatC(n, big.mark = ",", format = "d"), ""
)]
Ta <- tot[, y := ypos[layer]]
pa <- ggplot(Ba) +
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
    breaks = unname(ypos), labels = disp(names(ypos)), limits = c(0.5, nL + 0.5),
    expand = c(0, 0)
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.17)), labels = scales::comma) +
  labs(
    title = "    Replicated pairs recovered by each layer", x = "Replicated comorbid pairs recovered",
    y = NULL, tag = "a"
  ) +
  base_th
#### Panel b: replicated pairs only, z over the degree-preserving rewired layer (Figure 5 shows the fold for the three pair sets) ####
Fb <- copy(FG)[set == "Replicated"][, y := ypos[layer]]
Fb[, `:=`(sig = factor(
  ifelse(!is.na(q_recovered) & q_recovered <= 0.05, "BH q <= 0.05", "Not significant"),
  c("BH q <= 0.05", "Not significant")
), lab = sprintf("%.1f", z_recovered))]
cat("Panel b, z over the rewired layer (replicated pairs):\n")
print(Fb[order(-z_recovered), .(layer,
  z = round(z_recovered, 1), fold = round(fold_recovered, 2),
  q = signif(q_recovered, 2)
)])
ZC <- if (PASTEL) "#C97B57" else "#d95f02"
pb <- ggplot(Fb, aes(z_recovered, y)) +
  geom_hline(yintercept = seq(0.5, nL + 0.5, 1), colour = "grey88", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = 1.96, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = z_recovered, yend = y), colour = "grey70", linewidth = 0.5) +
  geom_point(aes(fill = sig), shape = 21, colour = ZC, size = 2.8, stroke = 0.6) +
  geom_text(aes(x = pmax(z_recovered, 0), label = lab), hjust = -0.4, size = 3, colour = "black") +
  scale_fill_manual(values = c("BH q <= 0.05" = ZC, "Not significant" = "white"), name = NULL, drop = FALSE) +
  scale_y_continuous(breaks = unname(ypos), labels = NULL, limits = c(0.5, nL + 0.5), expand = c(0, 0)) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.14)), breaks = scales::pretty_breaks(5)) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 2.8))) +
  labs(
    title = "    Replicated pairs vs rewired layer", x = "z over rewired layer (dashed line, z = 1.96)",
    y = NULL, tag = "b"
  ) +
  base_th +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank())
#### Align the two plots (same panel heights even if legends differ) and draw side by side ####
ga <- ggplotGrob(pa)
gb <- ggplotGrob(pb)
h <- grid::unit.pmax(ga$heights, gb$heights)
ga$heights <- h
gb$heights <- h
pdf(paste0(out_dir, "Figure2", if (nzchar(TAG)) paste0("_", TAG), ".pdf"), width = 7.2, height = 4.4)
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
SD <- rbind(B[, .(panel = "a", layer, group = class, value = n)],
  FG[, .(
    panel = "b", layer, group = set, value = fold_recovered, testable, obs_recovered, null_recovered,
    q_recovered
  )],
  fill = TRUE
)
fwrite(SD, paste0(out_dir, "Figure2_source_data.txt"), sep = "\t")
cat("Outputs in ", out_dir, "\n")
