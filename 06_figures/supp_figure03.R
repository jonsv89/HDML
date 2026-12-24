## Supplementary Figure 3: ICD-10 chapter combinations of the exclusive pairs, by pair set.
##
## Usage: Rscript supp_figure03.R [LayerComplementarity_dir]
## Options: HDML_MIN_N, HDML_PER_LAYER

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
  nzchar(args[1])) args[1] else "MultiplexAnalysis/LayerComplementarity_chembl_noleak_clean")
d <- find_dir(d)
TAG <- Sys.getenv("HDML_OUT_TAG", "")
MINN <- as.integer(Sys.getenv("HDML_MIN_N", "3"))
KPER <- as.integer(Sys.getenv("HDML_PER_LAYER", "3"))
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
LORD <- names(LAB)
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
base_th <- theme_classic(base_size = 9) + theme(
  plot.title = element_text(face = "bold", size = 9.5, hjust = 0), plot.title.position = "plot",
  plot.tag = element_text(face = "bold", size = 13), plot.tag.position = c(0, 1),
  axis.text = element_text(colour = "black", size = 8), axis.title = element_text(size = 9),
  legend.position = "none", axis.line = element_blank(), axis.ticks = element_blank(),
  axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
)
FILL <- scale_fill_gradient2(
  low = "#8FB8D8", mid = "white", high = "#E39A7E", midpoint = 0,
  limits = c(-3, 3), name = "log2 odds ratio (capped at +/-3)"
)
rdf <- function(s) {
  p <- paste0(d, "/C_chapter_enrichment_", s, ".txt")
  if (!file.exists(p)) stop("Missing ", p)
  x <- fread(p)
  x[, set := s]
  x
}
SPEC <- list(
  list("Denmark", "Denmark", "a"), list("Denmark_only", "Denmark only", "b"),
  list("Catalonia", "Catalonia", "c"), list("Catalonia_only", "Catalonia only", "d")
)
allsig <- rbindlist(lapply(SPEC, function(s) rdf(s[[1]])[q <= 0.05]))
lay_present <- LORD[LORD %in% allsig$layer]
mk <- function(s) {
  S <- rdf(s[[1]])[q <= 0.05 & n_exclusive >= MINN]
  nall <- nrow(S)
  S <- S[order(q)][, head(.SD, KPER), by = layer]
  S[, `:=`(cp = nice_pair(chapter_pair), l2 = pmax(pmin(log2OR, 3), -3), layer = factor(layer, lay_present))]
  rk <- S[, .(n = sum(n_exclusive)), by = cp][order(-n)]
  S[, cp := factor(cp, rev(rk$cp))]
  ttl <- paste0("    ", s[[2]], if (nall > nrow(S)) sprintf(" (%d of %d)", nrow(S), nall) else "")
  p <- ggplot(S, aes(layer, cp, fill = l2)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = n_exclusive), size = 2.7) +
    FILL +
    scale_x_discrete(labels = disp, drop = FALSE) +
    labs(title = ttl, x = NULL, y = NULL, tag = s[[3]]) +
    base_th
  list(p = p, n = nlevels(S$cp), S = S, leg = nall)
}
P <- lapply(SPEC, mk)
## legend taken from a panel drawn with it
leg <- gtable_filter(ggplotGrob(P[[1]]$p +
  theme(
    legend.position = "bottom", legend.title = element_text(size = 8),
    legend.text = element_text(size = 8)
  ) +
  guides(fill = guide_colourbar(
    title.position = "top", barwidth = unit(3.4, "cm"),
    barheight = unit(0.3, "cm")
  ))), "guide-box")
CELL <- 0.17
OV <- 1.0
hgt <- function(n) n * CELL + OV
hL <- c(hgt(P[[1]]$n), hgt(P[[2]]$n))
hR <- c(hgt(P[[3]]$n), hgt(P[[4]]$n))
H <- max(sum(hL), sum(hR)) + 0.1
pdf(paste0(out_dir, "SupplementaryFigure3", if (nzchar(TAG)) paste0("_", TAG), ".pdf"),
  width = 7.2,
  height = H, useDingbats = FALSE
)
grid.newpage()
place <- function(g, x0, y0top, w, h) {
  pushViewport(viewport(
    x = unit(x0, "in"), y = unit(H - y0top, "in"), width = unit(w, "in"),
    height = unit(h, "in"), just = c("left", "top")
  ))
  grid.draw(g)
  popViewport()
}
W <- 3.6
place(ggplotGrob(P[[1]]$p), 0, 0, W, hL[1])
place(ggplotGrob(P[[2]]$p), 0, hL[1], W, hL[2])
place(ggplotGrob(P[[3]]$p), W, 0, W, hR[1])
place(ggplotGrob(P[[4]]$p), W, hR[1], W, hR[2])
if (length(leg$grobs)) {
  y0 <- sum(hL) + 0.1
  place(leg, 0.3, y0, 3.0, 0.8)
}
invisible(dev.off())
fwrite(
  rbindlist(lapply(SPEC, function(s) rdf(s[[1]])[q <= 0.05][
    ,
    .(set, layer, chapter_pair, n_exclusive, share_exclusive, share_background, log2OR, p, q)
  ])),
  paste0(out_dir, "SupplementaryFigure3_source_data.txt"),
  sep = "\t"
)
cat("Outputs in ", out_dir, "\n")
