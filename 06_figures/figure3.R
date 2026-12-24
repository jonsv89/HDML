## Figure 3: exclusive pairs of each layer and their ICD-10 chapter combinations.
##
## Usage: Rscript figure3.R [dir_0_5_years] [dir_0_1_year]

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
rd <- function(d, f) {
  p <- paste0(sub("/$", "", d), "/", f)
  if (!file.exists(p)) stop("Missing ", p)
  fread(p)
}
E5 <- rd(d05, "E_exclusive_null.txt")[set == "Replicated"]
E1 <- rd(d01, "E_exclusive_null.txt")[set == "Replicated"]
CH <- rd(d05, "C_chapter_enrichment_Replicated.txt")
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
disp <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
CHN <- c(
  infect = "Infectious", neopl = "Neoplasms", blood = "Blood", endoc = "Endocrine", mental = "Mental",
  nerv = "Nervous", eye = "Eye", ear = "Ear", circ = "Circulatory", resp = "Respiratory",
  digest = "Digestive", skin = "Skin", musc = "Musculoskel.", genit = "Genitourin.", preg = "Pregnancy",
  perin = "Perinatal", congen = "Congenital", sympt = "Symptoms/signs", injury = "Injury",
  extern = "External", factors = "Health factors", special = "Special"
)
chn <- function(x) {
  w <- sub("^[IVXL]+ ", "", trimws(x))
  ifelse(w %in% names(CHN), CHN[w], w)
}
nice_pair <- function(cp) sapply(
  strsplit(cp, " - ", fixed = TRUE),
  function(p) paste(chn(p[1]), "-", chn(p[2]))
)
COLO <- if (PASTEL) "#C97B57" else "#d95f02"
COLN <- "grey55"
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8.5), axis.title = element_text(size = 9),
  legend.position = "bottom", legend.text = element_text(size = 8), legend.title = element_text(size = 8),
  legend.key.size = unit(0.4, "cm"), legend.margin = margin(0, 0, 0, 0),
  legend.box.margin = margin(-2, 0, 0, 0)
)
#### Panel a ####
A <- rbind(E5[, window := "Catalonia 0-5 years"], E1[, window := "Catalonia 0-1 years"])
ord <- E5[order(-obs_exclusive)]$layer
ord <- c(ord, setdiff(unique(A$layer), ord))
nL <- length(ord)
ypos <- setNames(rev(seq_len(nL)), ord)
A[, `:=`(
  y = ypos[layer] + ifelse(window == "Catalonia 0-5 years", 0.17, -0.17),
  window = factor(window, c("Catalonia 0-5 years", "Catalonia 0-1 years"))
)]
A[, `:=`(
  xr = pmax(obs_exclusive, null_hi),
  lab = ifelse(is.na(fold_exclusive) | !is.finite(fold_exclusive), "",
    sprintf("x%.1f%s", fold_exclusive, ifelse(!is.na(p_exclusive) & p_exclusive <= 0.05, "*", ""))
  )
)]
pt <- scales::pseudo_log_trans(base = 10, sigma = 1)
pa <- ggplot(A) +
  geom_hline(yintercept = seq(0.5, nL + 0.5, 1), colour = "grey88", linewidth = 0.3) +
  geom_linerange(aes(xmin = null_lo, xmax = null_hi, y = y), colour = COLN, linewidth = 0.9) +
  geom_point(aes(x = null_exclusive, y = y), shape = 18, size = 2.4, colour = "grey35") +
  geom_point(aes(x = obs_exclusive, y = y, shape = window), size = 2.8, colour = COLO, fill = COLO) +
  geom_text(aes(x = xr, y = y, label = lab), hjust = -0.25, size = 2.9, colour = "black") +
  scale_shape_manual(values = c("Catalonia 0-5 years" = 16, "Catalonia 0-1 years" = 15), name = NULL) +
  scale_y_continuous(
    breaks = unname(ypos), labels = disp(names(ypos)), limits = c(0.5, nL + 0.5),
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    trans = pt, breaks = c(0, 10, 100, 1000), labels = c("0", "10", "100", "1,000"),
    expand = expansion(mult = c(0.02, 0.2))
  ) +
  guides(shape = guide_legend(override.aes = list(colour = COLO))) +
  labs(
    title = "    Exclusive replicated pairs", x = "Exclusive replicated pairs (log scale)", y = NULL,
    tag = "a"
  ) +
  base_th +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank())
#### Panel b ####
S <- CH[q <= 0.05]
if (!nrow(S)) stop("No chapter combination with q <= 0.05 in ", d05)
S[, `:=`(
  cp = nice_pair(chapter_pair), l2 = pmax(pmin(log2OR, 3), -3),
  layer = factor(layer, intersect(ord, unique(layer)))
)]
rk <- S[, .(m = max(log2OR), nl = .N), by = cp][order(-nl, -m)]
S[, cp := factor(cp, rev(rk$cp))]
pb <- ggplot(S, aes(layer, cp, fill = l2)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = n_exclusive), size = 2.9) +
  scale_fill_gradient2(
    low = if (PASTEL) "#8FB8D8" else "#2166ac", mid = "white",
    high = if (PASTEL) "#E39A7E" else "#b2182b", midpoint = 0, limits = c(-3, 3),
    name = "log2 odds ratio (capped at 3)"
  ) +
  scale_x_discrete(labels = disp, drop = TRUE) +
  labs(title = "    Chapter pairs among exclusive pairs", x = NULL, y = NULL, tag = "b") +
  guides(fill = guide_colourbar(
    title.position = "top", barwidth = unit(3.2, "cm"),
    barheight = unit(0.3, "cm")
  )) +
  base_th +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1), axis.line = element_blank(),
    axis.ticks = element_blank()
  )
ga <- ggplotGrob(pa)
gb <- ggplotGrob(pb)
if (length(ga$heights) == length(gb$heights)) {
  h <- grid::unit.pmax(ga$heights, gb$heights)
  ga$heights <- h
  gb$heights <- h
}
H <- max(4.6, 0.19 * nlevels(S$cp) + 2.2)
pdf(paste0(out_dir, "Figure3", if (nzchar(TAG)) paste0("_", TAG), ".pdf"), width = 7.2, height = H)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.05, 1), "null"))))
pushViewport(viewport(layout.pos.col = 1))
grid.draw(ga)
popViewport()
pushViewport(viewport(layout.pos.col = 2))
grid.draw(gb)
popViewport()
popViewport()
invisible(dev.off())
fwrite(A[, .(
  window, layer, obs_exclusive, null_exclusive, null_lo, null_hi, fold_exclusive, p_exclusive,
  q_exclusive
)], paste0(out_dir, "Figure3_source_data_a.txt"), sep = "\t")
fwrite(S[, .(layer, chapter_pair, n_exclusive, share_exclusive, share_background, log2OR, p, q)],
  paste0(out_dir, "Figure3_source_data_b.txt"),
  sep = "\t"
)
cat("Outputs in ", out_dir, "\n")
