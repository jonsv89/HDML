## Figure 6: genetic support by number of populations, odds ratios and concordance of the two biobanks.
##
## Usage: Rscript figure6.R main=<folder> [h2z4=<folder> n4500=<folder> both=<folder>] [out=file.pdf]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
kv <- strsplit(args, "=")
nm <- sapply(kv, `[`, 1)
vl <- sapply(kv, function(x) paste(x[-1], collapse = "="))
arg <- function(k, d = NA) if (k %in% nm) vl[nm == k] else d
MAIN <- arg("main")
if (is.na(MAIN)) stop("Usage: Rscript figure6.R main=<genetic layer folder with finngen+ukb> [h2z4=.. n4500=.. both=..] [out=file.pdf]")
QLAB <- arg("qlab", "BH q <= 0.001")
OUT <- arg("out", file.path(dirname(MAIN), "Figure6.pdf"))
ptn <- function(f) if (file.exists(f)) fread(f) else NULL
A <- ptn(file.path(MAIN, "A_fold.txt"))
B <- ptn(file.path(MAIN, "B_models.txt"))
P <- ptn(file.path(MAIN, "pairs.txt"))
src_lab <- c(finngen = "FinnGen", ukb = "UK Biobank", replicated = "Replicated (both)")
pal <- c("FinnGen" = "#8FB8DE", "UK Biobank" = "#F4A582", "Replicated (both)" = "#B2DF8A")
th <- theme_bw(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(), legend.position = "bottom", legend.key.size = unit(0.3, "cm"),
    plot.title = element_text(size = 8, face = "bold"), strip.background = element_blank()
  )

#### A. fold by number of cohorts ####
SETS <- c("Not comorbid", "1 cohort", "2 cohorts", "3 cohorts")
Aa <- A[layer %in% names(src_lab) & set %in% SETS & testable >= 30]
Aa[, `:=`(
  src = factor(src_lab[layer], src_lab), set = factor(set, SETS), lo = null_lo / null_mean,
  hi = null_hi / null_mean
)]
Aa[, lab := sprintf("%d/%d", obs, testable)]
pa <- ggplot(Aa, aes(set, fold, colour = src)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(0.6), linewidth = 3.2, alpha = 0.3) +
  geom_point(aes(shape = !is.na(q) & q <= 0.05), position = position_dodge(0.6), size = 2.2) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.08))) +
  scale_colour_manual(values = pal, name = NULL) +
  scale_shape_manual(
    values = c(`TRUE` = 19, `FALSE` = 1),
    labels = c(`TRUE` = "fold test, BH q <= 0.05", `FALSE` = "n.s."), name = NULL
  ) +
  labs(
    x = "Number of cohorts in which the pair is comorbid",
    y = paste0("Genetic-layer edges: fold over rewired layer (", QLAB, ")"),
    title = "a  Genetic support grows with replication",
    caption = "pale bars: 95% range of the degree-preserving rewired layers, same colour as the source"
  ) +
  theme(plot.caption = element_text(size = 5, colour = "grey40")) +
  th

#### B. forest ####
CON <- c(
  "Replicated DK-CAT vs Catalonia only" = "Replicated vs Catalonia-only",
  "per additional cohort (comorbid pairs)" = "Per additional cohort",
  "per unit Austrian log OR (comorbid pairs)" = "Per unit Austrian log OR"
)
ADJ <- c("+ literature" = "+ literature", "degree + precision" = "degree + precision")
rows <- list()
add <- function(d, lab, lay) if (!is.null(d)) {
  x <- d[layer == lay & contrast %in% names(CON) & adjustment %in% names(ADJ)]
  if (nrow(x)) rows[[length(rows) + 1]] <<- x[, row := lab]
}
add(B, "FinnGen (main)", "finngen")
add(B, "UK Biobank", "ukb")
add(B, "Replicated (both)", "replicated")
VAR <- c(h2z4 = "FinnGen, h2 z >= 4", n4500 = "FinnGen, >= 4,500 cases", both = "FinnGen, both filters")
for (k in intersect(names(VAR), nm)) add(ptn(file.path(arg(k), "B_models.txt")), VAR[[k]], "finngen")
R <- rbindlist(rows)
ORD <- c("FinnGen (main)", VAR[names(VAR) %in% nm], "UK Biobank", "Replicated (both)")
R <- R[is.finite(OR) & is.finite(lo) & is.finite(hi) & hi / lo < 1e3]
R[, `:=`(row = factor(row, rev(ORD)), con = factor(CON[contrast], CON), adj = factor(adjustment, names(ADJ)))]
R[, kind := fifelse(
  row == "UK Biobank", "UK Biobank",
  fifelse(row == "Replicated (both)", "Replicated (both)", "FinnGen")
)]
pd <- position_dodge(0.6)
pb <- ggplot(R, aes(OR, row, colour = kind, shape = adj, group = adj)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), position = pd, linewidth = 0.5, orientation = "y") +
  geom_point(position = pd, size = 1.7, fill = "white") +
  facet_wrap(~con, nrow = 1) +
  scale_shape_manual(values = c("+ literature" = 19, "degree + precision" = 24), name = "Adjusted for") +
  scale_x_log10(breaks = c(0.5, 1, 3, 10, 30, 100)) +
  scale_colour_manual(values = pal, guide = "none") +
  coord_cartesian(xlim = c(0.4, 120)) +
  labs(
    x = "Odds ratio (95% CI) of a genetic-layer edge, q <= 0.001 (log scale)", y = NULL,
    title = "b  Effect of replication on genetic support across sources and thresholds"
  ) +
  th +
  theme(strip.text = element_text(size = 6.5), axis.text.x = element_text(size = 5.5))

#### C. concordance of rg ####
pc <- NULL
if (!is.null(P) && all(c("rg_finngen", "rg_ukb") %in% names(P))) {
  Cc <- P[is.finite(rg_finngen) & is.finite(rg_ukb)]
  Cc[, grp := factor(
    fifelse(
      n_cohorts >= 2, "Comorbid in >= 2 cohorts",
      fifelse(n_cohorts == 1, "Comorbid in 1 cohort", "Not comorbid")
    ),
    c("Not comorbid", "Comorbid in 1 cohort", "Comorbid in >= 2 cohorts")
  )]
  r <- cor(Cc$rg_finngen, Cc$rg_ukb)
  lim <- c(-0.6, 1.1)
  pc <- ggplot(Cc[order(grp)], aes(rg_finngen, rg_ukb, colour = grp)) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_point(size = 0.7, alpha = 0.6) +
    scale_colour_manual(values = c("grey70", "#FDD49E", "#B2DF8A"), name = NULL) +
    coord_fixed(xlim = lim, ylim = lim) +
    annotate("text",
      x = lim[1] + 0.05, y = lim[2] - 0.05, hjust = 0, vjust = 1, size = 2.3,
      label = sprintf("%d pairs; Pearson r = %.2f", nrow(Cc), r)
    ) +
    labs(
      x = "rg in FinnGen", y = "rg in UK Biobank",
      title = "c  Genetic correlations agree between biobanks"
    ) +
    th +
    guides(colour = guide_legend(nrow = 3, override.aes = list(size = 1.8, alpha = 1)))
}

#### Layout (grid only): a and c on top, b below ####
pdf(OUT, width = 7.2, height = 7.6)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2,
  widths = unit(c(1.25, 1), "null"),
  heights = unit(c(1, 0.85), "null")
)))
pr <- function(p, r, c) if (!is.null(p)) print(p, vp = viewport(layout.pos.row = r, layout.pos.col = c))
pr(pa, 1, 1)
pr(pc, 1, 2)
if (!is.null(pb)) print(pb, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))
invisible(dev.off())
cat("written", OUT, "\n")
