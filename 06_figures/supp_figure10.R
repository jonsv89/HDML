## Supplementary Figure 10: gene modules behind replicated comorbidities.
##
## Usage: Rscript supp_figure10.R [res_dir] [n_modules=4] [pairs_per_module=3]
## Options: HDML_MODULES, HDML_MODULE_LABELS, HDML_PAIR_GENES, HDML_DROP_PATTERN, HDML_COMP_DIR

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "MultiplexAnalysis/RobustComorbidity/"
if (!grepl("/$", res_dir)) res_dir <- paste0(res_dir, "/")
n_mod <- if (length(args) >= 2 && nzchar(args[2])) as.integer(args[2]) else 4L
n_pp <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 3L
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
# HDML_PALETTE=okabe switches to the Okabe-Ito colours
PASTEL <- Sys.getenv("HDML_PALETTE", "pastel") != "okabe"
COL <- if (PASTEL) c(
  symptom = "#F6C28B", miRNA = "#A9D4EE", gene = "#9FD8B7", transcriptome = "#F4E79A",
  drugs = "#9DB4E0", microbiome = "#EFA9A0", metabolome = "#DDB3D6",
  methylome = "#CFCFCF"
) else c(
  symptom = "#E69F00", miRNA = "#56B4E9", gene = "#009E73",
  transcriptome = "#F0E442", drugs = "#0072B2", microbiome = "#D55E00", metabolome = "#CC79A7",
  methylome = "#999999"
)
LAB <- c(
  drugs_ctd = "Drugs (CTD)", drugs_chembl = "Drugs (ChEMBL)", drugs_chemblall = "Drugs (ChEMBL ext.)",
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome", drugs = "Drugs",
  microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
SETF <- if (PASTEL) c(
  "Replicated" = "#E6B8A2", "Catalonia only" = "#B9B3D6", "Denmark only" = "#B7D3A8",
  "neither" = "#E3E3E3"
) else c(
  "Replicated" = "#D95F02", "Catalonia only" = "#7570B3",
  "Denmark only" = "#66A61E", "neither" = "grey85"
)
th <- theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0), plot.title.position = "plot")
need <- function(f) {
  if (!file.exists(f)) stop("missing ", f, " (run the curveball and gene module scripts first)")
  fread(f)
}
SRC <- list()

#### Panel a ####
comp_dir <- Sys.getenv("HDML_COMP_DIR", res_dir)
# panel a can come from another run of the curveball script (e.g. RobustComorbidity_alllayers)
if (!grepl("/$", comp_dir)) comp_dir <- paste0(comp_dir, "/")
CT <- need(paste0(comp_dir, "complementarity_layers.txt"))
A <- rbind(
  CT[, .(layer, set = "Replicated", share = rep_share, n = rep_testable)],
  CT[, .(layer, set = "Catalonia only", share = cat_only_share, n = NA_real_)]
)
A[, layer := factor(layer, CT[order(-rep_share)]$layer)]
A[, set := factor(set, c("Replicated", "Catalonia only"))]
orl <- CT[, .(
  layer = factor(layer, levels(A$layer)),
  lab = ifelse(is.na(OR_rep_vs_cat_only), "", sprintf("OR %.2g", OR_rep_vs_cat_only)),
  y = pmax(rep_share, cat_only_share)
)]
SRC$a <- CT
pa <- ggplot(A, aes(layer, 100 * share, fill = set)) +
  geom_col(position = position_dodge(0.75), width = 0.7, colour = "grey35", linewidth = 0.3) +
  geom_text(data = orl, aes(layer, 100 * y, label = lab), inherit.aes = FALSE, vjust = -0.5, size = 2.7) +
  scale_fill_manual(values = SETF[c("Replicated", "Catalonia only")], name = NULL) +
  scale_x_discrete(labels = function(x) ifelse(x %in% names(LAB), LAB[x], x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "a", x = NULL, y = "Pairs with shared variables above\nthe curveball null (%)") +
  th +
  theme(legend.position = c(0.8, 0.85), axis.text.x = element_text(angle = 30, hjust = 1))

#### Panel b ####
MODS <- need(paste0(res_dir, "B_modules.txt"))
MPP <- need(paste0(res_dir, "B_module_pairs.txt"))
MPP <- MPP[module > 0 & !(same_block | sign_code)]
if (!"name_a" %in% names(MPP)) MPP[, `:=`(name_a = a, name_b = b)]
MPP[is.na(name_a) | name_a == "", name_a := a][is.na(name_b) | name_b == "", name_b := b]
dp <- Sys.getenv("HDML_DROP_PATTERN", "")
# e.g. "postural orthostatic": leave out pairs whose disease name matches (example pairs only; does not change panels a and c)
if (nzchar(dp)) MPP <- MPP[!(grepl(dp, name_a, ignore.case = TRUE) | grepl(dp, name_b, ignore.case = TRUE))]
sel <- Sys.getenv("HDML_MODULES", "")
mods <- if (nzchar(sel)) as.integer(strsplit(sel, ",")[[1]]) else head(MPP[, .(np = uniqueN(paste(a, b))),
  by = module
][order(-np)]$module, n_mod)
lab_f <- Sys.getenv("HDML_MODULE_LABELS", "")
ML <- if (nzchar(lab_f) && file.exists(lab_f)) fread(lab_f) else NULL
mlabel <- function(m) {
  if (!is.null(ML) && m %in% ML$module) return(ML[module == m]$label[1])
  tp <- if ("top_pathways" %in% names(MODS)) MODS[module == m]$top_pathways else ""
  tp <- if (length(tp) && !is.na(tp) && nzchar(tp)) strsplit(tp, " \\| ")[[1]][1] else ""
  g <- MODS[module == m]$genes
  g <- if (length(g)) paste(head(strsplit(g, ",")[[1]], 3), collapse = ", ") else ""
  sprintf("Module %d: %s", m, if (nzchar(tp)) (if (nchar(tp) > 52) paste0(
    substr(tp, 1, 51),
    "…"
  ) else tp) else g)
}
# e.g. "36:GCG,INS;9:TNNI3,TNNT2": in those modules show the pairs that share those genes (most of them first)
pg <- Sys.getenv("HDML_PAIR_GENES", "")
PG <- list()
if (nzchar(pg)) for (e in strsplit(pg, ";")[[1]]) {
  kv <- strsplit(e, ":")[[1]]
  PG[[kv[1]]] <- strsplit(kv[2], ",")[[1]]
}
B <- rbindlist(lapply(mods, function(m) {
  x <- MPP[module == m]
  if (as.character(m) %in% names(PG)) {
    gg <- PG[[as.character(m)]]
    x[, ng := vapply(strsplit(module_genes, ","), function(z) sum(z %in% gg), 1L)]
    x <- x[ng > 0][order(-ng, -n_module_genes, shared_gene_q)]
  } else x <- x[order(-n_module_genes, shared_gene_q)]
  x <- unique(x, by = c("a", "b"))
  x <- head(x, n_pp)
  if (!nrow(x)) return(NULL)
  x[, .(gene = unlist(strsplit(module_genes, ","))), by = .(module, a, b, name_a, name_b)][,
    mod_lab := mlabel(module[1]),
    by = module
  ]
}))
if (is.null(B) || !nrow(B)) {
  pb <- ggplot() +
    theme_void() +
    labs(title = "b") +
    annotate("text", x = 0, y = 0, label = "no module with clean replicated pairs")
} else {
  tr <- function(x, n = 30) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
  B[, pair_lab := sprintf("%s /\n%s", tr(name_a), tr(name_b))]
  B[, mod_lab := factor(mod_lab, unique(mod_lab))]
  ord_g <- B[, .N, by = gene][order(-N, gene)]$gene
  B[, gene := factor(gene, ord_g)]
  SRC$b <- B
  pb <- ggplot(B, aes(gene, pair_lab)) +
    geom_point(size = 2.6, colour = if (PASTEL) "#6FBF93" else COL["gene"]) +
    facet_wrap(~mod_lab, scales = "free", ncol = 1) +
    labs(title = "b", x = "Gene shared by both diseases", y = NULL) +
    th +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5),
      axis.text.y = element_text(size = 7), strip.text = element_text(size = 8.5, face = "bold"),
      strip.background = element_rect(fill = "grey93", colour = NA),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.25)
    )
}

#### Panel c ####
G <- need(paste0(res_dir, "C_ppi_groups.txt"))
G[, group := factor(group, c("neither", "Catalonia only", "Denmark only", "replicated"))]
SRC$c <- G
sh <- G[, .(n = .N, share = mean(p <= 0.05), top = quantile(z, 0.99)), by = group]
pc <- ggplot(G, aes(group, z, fill = group)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3, width = 0.65, colour = "grey35") +
  geom_text(
    data = sh, aes(group, Inf, label = sprintf("%.0f%% p<0.05\nn=%d", 100 * share, n)),
    inherit.aes = FALSE, vjust = 1.2, size = 2.8, lineheight = 0.9
  ) +
  scale_fill_manual(values = c(
    "neither" = SETF[["neither"]], "Catalonia only" = SETF[["Catalonia only"]],
    "Denmark only" = SETF[["Denmark only"]], "replicated" = SETF[["Replicated"]]
  ), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(title = "c", x = NULL, y = "z of PPI links between the genes\nnot shared by the two diseases") +
  th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

vp <- function(r, c, rs = 1, cs = 1) viewport(
  layout.pos.row = r:(r + rs - 1),
  layout.pos.col = c:(c + cs - 1)
)
pdf(paste0(out_dir, "SupplementaryFigure10", if (nzchar(TAG)) paste0("_", TAG), ".pdf"),
  width = 7.2,
  height = 6.8
)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2,
  heights = unit(c(1, 1), "null"),
  widths = unit(c(0.9, 1.1), "null")
)))
print(pa, vp = vp(1, 1))
print(pb, vp = vp(1, 2, 2, 1))
print(pc, vp = vp(2, 1))
invisible(dev.off())
fwrite(rbindlist(lapply(names(SRC), function(k) {
  d <- as.data.table(SRC[[k]])
  d[, panel := k]
  d
}), fill = TRUE), paste0(out_dir, "SupplementaryFigure10_source_data.txt"), sep = "\t")
cat("Outputs in", out_dir, "\n")
