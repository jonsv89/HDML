## Figure 1: design of the study (schematic, clean comorbid pairs and edges per layer).
##
## Usage: Rscript figure1.R [ml=chembl_noleak] [dk_file] [cat_file]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
ml <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "chembl_noleak"
dk_f <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "EHR/comorbidity_denmark.txt"
cat_f <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "EHR/comorbidity_cat_0_5.txt"
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
TAG <- Sys.getenv("HDML_OUT_TAG", "")
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
## pastel colours; HDML_PALETTE=okabe switches to Okabe-Ito ##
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
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
VT <- c(
  symptom = "Symptoms - PubMed co-mentions", miRNA = "miRNAs", gene = "Genes",
  transcriptome = "Transcriptome - expression signatures", drugs = "Drugs - ChEMBL indications",
  microbiome = "Microbiome - signed microbes", metabolome = "Metabolome",
  methylome = "Methylome - CpG sites"
)
ORDER <- c("symptom", "miRNA", "gene", "transcriptome", "drugs", "microbiome", "metabolome", "methylome")
## default values, replaced below by the ones read from the data ##
COV <- data.table(
  layer = ORDER, diseases = c(607, 526, 621, 78, 349, 112, 149, 76),
  variables = c(312, 1463, 7304, 19827, 1963, 1106, 21330, 352042),
  edges = c(36205, 36675, 15689, 2062, 1881, 1052, 743, 236)
)
lt_f <- paste0("MultiplexAnalysis/layer_list_", ml, ".tsv")
if (file.exists(lt_f)) {
  lt <- fread(lt_f, header = FALSE, sep = "\t")
  for (i in seq_len(nrow(lt))) if (lt[[2]][i] %in% COV$layer && file.exists(lt[[1]][i])) {
    e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
    colnames(e) <- c("a", "b")
    e <- unique(data.table(a = pmin(e$a, e$b), b = pmax(e$a, e$b))[a != b])
    COV[layer == lt[[2]][i], edges := nrow(e)]
  }
}
ann <- c(
  gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
  microbiome = "ICD10_microbiome.txt", methylome = "ICD10_methylome.txt",
  transcriptome = "ICD10_transcriptome.txt", symptom = "ICD10_mksymptom.txt", drugs = "ICD10_drugchembl.txt"
)
for (l in names(ann)) if (file.exists(paste0(DATA, ann[[l]]))) {
  x <- fread(paste0(DATA, ann[[l]]), header = "auto")
  if (ncol(x) >= 2) COV[layer == l, `:=`(diseases = uniqueN(x[[1]]), variables = uniqueN(x[[2]]))]
}
K <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

#### Panel b: clean comorbid pairs of the three sets ####
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
read_como <- function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "disease1", "a"))
  cb <- cn(d, c("disease_b", "disease2", "b"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  a <- toupper(as.character(d[[ca]]))
  b <- toupper(as.character(d[[cb]]))
  keep <- rep(TRUE, nrow(d))
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce <- cn(d, c("cases_event", "caseswith"))
    keep <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce)) TRUE else d[[ce]] >= 100)
  }
  keep[is.na(keep)] <- FALSE
  list(a = a[keep], b = b[keep], universe = unique(c(a, b)))
}
clean_keep <- function(x1, x2) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(x1, 1, 1)
  l2 <- substr(x2, 1, 1)
  !(l1 == l2 & tn(x1) == tn(x2)) & l1 != "R" & l2 != "R"
}
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
DK <- read_como(dk_f)
CA <- read_como(cat_f)
U2 <- intersect(DK$universe, CA$universe)
sdk <- unique(pk(DK$a, DK$b))
sca <- unique(pk(CA$a, CA$b))
inU <- function(k) {
  s <- tstrsplit(k, " ")
  k[s[[1]] %in% U2 & s[[2]] %in% U2 & clean_keep(s[[1]], s[[2]])]
}
rep_ <- inU(intersect(sdk, sca))
dko <- inU(setdiff(sdk, sca))
cao <- inU(setdiff(sca, sdk))
PB <- data.table(set = factor(
  c("Replicated", "Denmark only", "Catalonia only"),
  c("Replicated", "Denmark only", "Catalonia only")
), pairs = c(length(rep_), length(dko), length(cao)))
npairs <- choose(length(U2), 2)
cat(sprintf(
  "universe of both networks: %d diseases; clean pairs: replicated %d, Denmark only %d, Catalonia only %d\n",
  length(U2), PB$pairs[1], PB$pairs[2], PB$pairs[3]
))
fwrite(
  rbind(
    data.table(panel = "b", item = as.character(PB$set), value = PB$pairs),
    data.table(panel = "c", item = COV$layer, value = COV$edges)
  ), paste0(out_dir, "Figure1_source_data.txt"),
  sep = "\t"
)
SCOL <- if (PASTEL) c(
  "Replicated" = "#E6B8A2", "Denmark only" = "#B7D3A8",
  "Catalonia only" = "#B9B3D6"
) else c(
  "Replicated" = "#D95F02", "Denmark only" = "#66A61E",
  "Catalonia only" = "#7570B3"
)
th <- theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0), plot.title.position = "plot")
pb <- ggplot(PB, aes(set, pairs, fill = set)) +
  geom_col(width = 0.65, colour = "grey35", linewidth = 0.25) +
  geom_text(aes(label = K(pairs)), vjust = -0.4, size = 3) +
  scale_fill_manual(values = SCOL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)), labels = scales::comma) +
  scale_x_discrete(expand = expansion(add = 0.7)) +
  labs(title = "b", x = NULL, y = "Clean comorbid pairs") +
  th
pcd <- COV[, layer := factor(layer, COV[order(-edges)]$layer)]
pc <- ggplot(pcd, aes(layer, edges, fill = layer)) +
  geom_col(width = 0.7, colour = "grey35", linewidth = 0.25) +
  geom_text(aes(label = K(edges)), vjust = -0.4, size = 2.5) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_x_discrete(labels = LAB) +
  scale_y_log10(breaks = 10^(2:5), labels = K) +
  coord_cartesian(xlim = c(-0.1, 8.6), ylim = c(100, 2e5), expand = FALSE) +
  annotation_logticks(
    sides = "l", size = 0.25, short = unit(0.07, "cm"), mid = unit(0.12, "cm"),
    long = unit(0.2, "cm")
  ) +
  labs(title = "c", x = NULL, y = "Edges per layer (log scale)") +
  th +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

#### Panel a: schematic ####
n <- length(ORDER)
y0 <- rev(seq(0.6, by = 1, length.out = n))
bh <- 0.8
BX <- data.table(
  layer = ORDER, y = y0, lab = VT[ORDER],
  cov = sprintf(
    "%s diseases, %s variables", K(COV$diseases[match(ORDER, as.character(COV$layer))]),
    K(COV$variables[match(ORDER, as.character(COV$layer))])
  )
)
mid <- mean(range(y0))
pa <- ggplot() +
  coord_cartesian(xlim = c(0, 12), ylim = c(-0.2, n + 0.2), expand = FALSE) +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0), plot.title.position = "plot") +
  labs(title = "a") +
  geom_rect(
    data = BX, aes(xmin = 0.1, xmax = 4.6, ymin = y - bh / 2, ymax = y + bh / 2, fill = layer),
    colour = "grey35", linewidth = 0.25
  ) +
  geom_text(data = BX, aes(x = 0.25, y = y + 0.14, label = lab), hjust = 0, size = 2.9, fontface = "bold") +
  geom_text(data = BX, aes(x = 0.25, y = y - 0.17, label = cov), hjust = 0, size = 2.5) +
  scale_fill_manual(values = COL, guide = "none") +
  geom_segment(data = BX, aes(x = 4.6, xend = 5.5, y = y, yend = mid), colour = "grey40", linewidth = 0.3) +
  annotate("rect",
    xmin = 5.5, xmax = 8.1, ymin = mid - 1.5, ymax = mid + 1.5, fill = "white",
    colour = "black", linewidth = 0.35
  ) +
  annotate("text", x = 6.8, y = mid + 0.95, label = "Disease similarity", fontface = "bold", size = 3) +
  annotate("text",
    x = 6.8, y = mid - 0.15,
    label = "inside each layer:\nweighted Jaccard or cosine\n(chosen with Denmark)\n10,000 permutations,\nBonferroni",
    size = 2.6, lineheight = 0.95
  ) +
  annotate("segment",
    x = 8.1, xend = 8.8, y = mid, yend = mid, arrow = arrow(length = unit(0.12, "inches")),
    linewidth = 0.4
  ) +
  annotate("rect",
    xmin = 8.8, xmax = 11.9, ymin = mid - 1.5, ymax = mid + 1.5, fill = "white",
    colour = "black", linewidth = 0.35
  ) +
  annotate("text", x = 10.35, y = mid + 0.95, label = "HDML multiplex", fontface = "bold", size = 3) +
  annotate("text",
    x = 10.35, y = mid - 0.15,
    label = "1,004 ICD-10 diseases\n8 layers + interlayers\nrandom walk with restart\nnulls: rewired layers\n(degree preserved)",
    size = 2.6, lineheight = 0.95
  ) +
  annotate("segment",
    x = 10.35, xend = 10.35, y = mid - 1.5, yend = 1.45,
    arrow = arrow(length = unit(0.12, "inches")), linewidth = 0.4
  ) +
  annotate("rect",
    xmin = 8.8, xmax = 11.9, ymin = 0.05, ymax = 1.45, fill = "#F2F2F2", colour = "black",
    linewidth = 0.35
  ) +
  annotate("text", x = 10.35, y = 1.05, label = "Validation", fontface = "bold", size = 2.9) +
  annotate("text",
    x = 10.35, y = 0.5,
    label = "Denmark: metric choice\nCatalonia (0-1 to 0-5): independent\nreplicated vs cohort-specific pairs",
    size = 2.4, lineheight = 0.95
  )
vp <- function(r, c, rs = 1, cs = 1) viewport(
  layout.pos.row = r:(r + rs - 1),
  layout.pos.col = c:(c + cs - 1)
)
pdf(paste0(out_dir, "Figure1", if (nzchar(TAG)) paste0("_", TAG), ".pdf"), width = 7.2, height = 8.2)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2,
  heights = unit(c(1.25, 0.8), "null"),
  widths = unit(c(0.9, 1.1), "null")
)))
print(pa, vp = vp(1, 1, 1, 2))
print(pb, vp = vp(2, 1))
print(pc, vp = vp(2, 2))
invisible(dev.off())
cat("Outputs in ", out_dir, "\n")
