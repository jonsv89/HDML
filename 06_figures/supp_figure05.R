## Supplementary Figure 5: support of the layers for comorbidities found in one, two or three
## populations.
##
## a. Fold over the rewired layer by number of populations.
## b. The same for every combination of populations (* BH q <= 0.05).
##
## Usage: Rscript supp_figure05.R [ThreeCohorts_dir]
## Input : A_fold_by_set.txt of 02_comorbidity/04_three_populations.R
## Output: MultiplexAnalysis/Figures/SupplementaryFigure5.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "MultiplexAnalysis/ThreeCohorts_chembl_noleak"
out_dir <- "MultiplexAnalysis/Figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## the methylome layer has too few testable pairs to be drawn ##
LAYER <- c(
  symptom = "Symptoms", drugs = "Drugs", gene = "Genes", miRNA = "miRNA",
  microbiome = "Microbiome", metabolome = "Metabolome", transcriptome = "Transcriptome"
)
COMBO <- c(
  "All three" = "All three", "Denmark + Catalonia" = "Denmark +\nCatalonia",
  "Denmark + Austria" = "Denmark +\nAustria", "Catalonia + Austria" = "Catalonia +\nAustria",
  "Denmark only" = "Denmark\nonly", "Catalonia only" = "Catalonia\nonly", "Austria only" = "Austria\nonly"
)
A <- fread(file.path(dir, "A_fold_by_set.txt"))[layer %in% names(LAYER)]
A[, name := factor(LAYER[layer], LAYER)]
th <- theme_classic(base_size = 8) + theme(
  plot.tag = element_text(face = "bold", size = 11), axis.text = element_text(colour = "black"),
  strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.title = element_blank()
)

#### a. number of populations ####
N <- A[set %in% c("1 cohort", "2 cohorts", "3 cohorts")]
N[, `:=`(n = as.integer(substr(set, 1, 1)), sig = ifelse(q <= 0.05, "q <= 0.05", "not significant"))]
pa <- ggplot(N, aes(n, fold)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#8A8A8A", linewidth = 0.3) +
  geom_line(colour = "#5A9BD5", linewidth = 0.5) +
  geom_point(aes(fill = sig), shape = 21, colour = "#5A9BD5", size = 1.8) +
  facet_wrap(~name, nrow = 2) +
  scale_x_continuous(breaks = 1:3, limits = c(0.7, 3.3)) +
  scale_y_log10(breaks = c(1, 2, 4)) +
  scale_fill_manual(values = c("q <= 0.05" = "#5A9BD5", "not significant" = "white")) +
  labs(tag = "a", x = "Number of populations in which the pair is comorbid", y = "Fold over rewired layer") +
  th +
  theme(legend.position = c(0.88, 0.2))

#### b. combinations of populations ####
H <- A[set %in% names(COMBO)]
H[, `:=`(
  column = factor(COMBO[set], COMBO), name = factor(name, rev(LAYER)),
  text = sprintf("%.2f%s", fold, ifelse(q <= 0.05, "*", ""))
)]
pb <- ggplot(H, aes(column, name)) +
  geom_tile(aes(fill = pmax(pmin(log2(fold), 2), -1))) +
  geom_text(aes(label = text), size = 2.4) +
  scale_fill_gradient2(low = "#8FB8DE", mid = "#F7F7F7", high = "#EE9A5F", midpoint = 0, limits = c(-1, 2), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(tag = "b", x = NULL, y = NULL) +
  th +
  theme(axis.line = element_blank(), axis.ticks = element_blank())

pdf(file.path(out_dir, "SupplementaryFigure5.pdf"), width = 7.2, height = 6.6)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(1.35, 1), "null"))))
print(pa, vp = viewport(layout.pos.row = 1))
print(pb, vp = viewport(layout.pos.row = 2))
invisible(dev.off())
