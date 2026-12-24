## Figure 4: agreement between layers marks reproducible comorbidities.
##
## a. Replicated pairs recovered as layers are added, against the rewired layers.
## b. Share of pairs that are replicated, by number of layers joining them.
## c, d. Observed over expected pairs by number of layers, for the Denmark-Catalonia and the
##       three-population pair sets.
##
## Usage: Rscript figure4.R [Integration70_dir]
## Input : tables of 02_comorbidity/03_layer_union_and_agreement.R
## Output: MultiplexAnalysis/Figures/Figure4.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "MultiplexAnalysis/Integration70"
out_dir <- "MultiplexAnalysis/Figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) fread(file.path(dir, f), colClasses = list(character = intersect("layers", names(fread(file.path(dir, f), nrows = 0)))))

LAYER <- c(
  symptom = "Symptoms", drugs = "Drugs", gene = "Genes", microbiome = "Microbiome",
  metabolome = "Metabolome", transcriptome = "Transcriptome", methylome = "Methylome", miRNA = "miRNA"
)
FILL <- c("#E6B29C", "#B5D3A7", "#BAB3D5", "#D4D4D4")
LINE <- c("#B8643F", "#5E8C46", "#6A5DA8", "#777777")
th <- theme_classic(base_size = 8) + theme(
  plot.title = element_text(face = "bold", size = 8.5), plot.tag = element_text(face = "bold", size = 12),
  axis.text = element_text(colour = "black"), legend.title = element_blank(),
  legend.background = element_blank(), legend.key.height = unit(0.35, "cm")
)

#### a. union of layers, replicated pairs ####
A <- rd("A_union_DK_CAT.txt")[set == "Replicated DK and CAT" & !grepl("^all layers", union)]
A[, key := sub("^\\+ ", "", union)]
A[, lab := paste0(ifelse(grepl("^\\+", union), "+ ", ""), LAYER[key])]
A[, `:=`(lab = factor(lab, lab), observed = 100 * share, rewired = 100 * share * expected / recovered)]
AL <- melt(A, id.vars = "lab", measure.vars = c("observed", "rewired"))
AL[, variable := factor(variable, c("observed", "rewired"), c("Observed", "Rewired layers (mean)"))]
mark <- AL[lab %in% levels(lab)[c(1, 3, nlevels(lab))]]
pa <- ggplot(AL, aes(lab, value, group = variable)) +
  geom_line(aes(linetype = variable, colour = variable), linewidth = 0.6) +
  geom_point(aes(colour = variable), size = 1.8) +
  geom_text(data = mark, aes(label = sprintf("%.0f%%", value), vjust = ifelse(variable == "Observed", -0.9, 1.8)), size = 2.4) +
  scale_colour_manual(values = c(LINE[1], LINE[4])) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  scale_y_continuous(limits = c(0, max(AL$value) * 1.2)) +
  labs(title = "Union of layers, Denmark-Catalonia", tag = "a", x = NULL, y = "Replicated pairs recovered (%)") +
  th +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = c(0.3, 0.92))

#### b. share of replicated pairs by number of layers ####
LEV <- c("0", "1", "2", "3+")
XLAB <- c("0", "1", "2", "3 or more")
B <- rd("B_nlayers_DK_CAT.txt")
R <- B[set == "Replicated DK and CAT"][match(LEV, layers)]
R[, `:=`(
  x = factor(layers, LEV, sprintf("%s\n%s", XLAB, format(signif(n_pairs_with_n_layers, 3), big.mark = ",", trim = TRUE, scientific = FALSE))),
  observed = 100 * share_of_pairs_with_n_layers, degree = 100 * expected / n_pairs_with_n_layers
)]
pb <- ggplot(R, aes(x)) +
  geom_col(aes(y = observed, fill = "Observed"), width = 0.66, colour = LINE[1], linewidth = 0.3) +
  geom_point(aes(y = degree, shape = "Expected from disease degrees"), size = 7) +
  geom_text(aes(y = pmax(observed, degree), label = sprintf("%.1f%%", observed)), vjust = -0.6, size = 2.4) +
  scale_fill_manual(values = c(Observed = FILL[1])) +
  scale_shape_manual(values = c("Expected from disease degrees" = 95)) +
  scale_y_continuous(limits = c(0, max(R$observed, R$degree) * 1.18), expand = c(0, 0)) +
  labs(title = "Agreement between layers", tag = "b", x = "Layers with an edge (pairs below)", y = "Pairs that are replicated (%)") +
  th +
  theme(legend.position = c(0.34, 0.9), legend.spacing.y = unit(0, "cm"))

#### c, d. fold by number of layers ####
folds <- function(d, sets, labels, title, tag) {
  d <- d[set %in% sets]
  d[, `:=`(x = factor(layers, LEV, XLAB), group = factor(set, sets, labels))]
  ggplot(d, aes(x, fold, group = group, colour = group, fill = group, shape = group)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = LINE[4], linewidth = 0.35) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 1.9) +
    geom_text(data = d[x == XLAB[4]], aes(label = sprintf("%.1f", fold)), hjust = -0.6, size = 2.4, colour = "black") +
    scale_colour_manual(values = LINE) +
    scale_fill_manual(values = FILL) +
    scale_shape_manual(values = c(21, 22, 24, 23)) +
    coord_cartesian(ylim = c(0.6, max(d$fold, na.rm = TRUE) * 1.1), clip = "off") +
    labs(title = title, tag = tag, x = "Layers with an edge", y = "Pairs, observed / expected") +
    th +
    theme(legend.position = c(0.3, 0.84))
}
pc <- folds(
  B, c("Replicated DK and CAT", "Danish only", "Catalan only", "Not comorbid"),
  c("Replicated", "Denmark only", "Catalonia only", "Not comorbid"), "Denmark-Catalonia pair sets", "c"
)
pd <- folds(
  rd("B_nlayers_three_populations.txt"), c("Comorbid in 3", "Comorbid in 2", "Comorbid in 1", "Not comorbid"),
  c("3 populations", "2 populations", "1 population", "None"), "Three populations", "d"
)

pdf(file.path(out_dir, "Figure4.pdf"), width = 7.2, height = 6)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2)))
panels <- list(pa, pb, pc, pd)
for (i in 1:4) print(panels[[i]], vp = viewport(layout.pos.row = (i + 1) %/% 2, layout.pos.col = 2 - i %% 2))
invisible(dev.off())
