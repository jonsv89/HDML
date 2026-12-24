## What separates the patient subgroups?
##
## Cell-type and stress marker scores (tissue composition or sample handling) and association of the
## GEO sample annotations with the subgroups.
##
## Usage: Rscript 04_subgroup_annotation.R <expression_dir> <stratification_dir> [GEO.sqlite] [cores=8]
## Output: <stratification_dir>/Annotation/

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(parallel)
})
options(datatable.optimize = 1)
args <- commandArgs(trailingOnly = TRUE)
SHDC <- if (length(args) >= 1 && nzchar(args[1])) sub("/?$", "/", args[1]) else "Data/SHDC/"
SD <- if (length(args) >= 2 && nzchar(args[2])) sub(
  "/?$", "/",
  args[2]
) else "MultiplexAnalysis/TranscriptomeStrat_export100/"
GEODB <- if (length(args) >= 3 && nzchar(args[3])) args[3] else ""
CORES <- if (length(args) >= 4) as.integer(args[4]) else 8L
COMP <- Sys.getenv("HDML_TSTRAT_COMPARISON", "Adjusted")
base <- paste0(SHDC, "Microarrays/ICD10/Comparisons/", COMP, "/")
od <- paste0(SD, "Annotation/")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
report <- paste0(od, "report.txt")
cat("", file = report)
log_cat <- function(...) {
  s <- sprintf(...)
  cat(s)
  cat(s, file = report, append = TRUE)
}
log_print <- function(x) {
  o <- capture.output(print(x))
  cat(o, sep = "\n")
  cat(o, sep = "\n", file = report, append = TRUE)
}
MEM <- fread(paste0(SD, "members.txt"))
INFO <- if (file.exists(paste0(SD, "subgroups.txt"))) fread(paste0(SD, "subgroups.txt")) else NULL
dis <- unique(MEM$disease)
log_cat(
  "43 subgroup annotation | %s | %d stratified diseases, %d subgroups | GEOmetadb: %s\n",
  format(Sys.time()), length(dis), uniqueN(MEM$subgroup), if (nzchar(GEODB)) GEODB else "not given"
)

#### Marker sets (cell types and programs) ####
MK <- list(
  neuron_excitatory = c("SLC17A7", "SATB2", "NRGN", "CAMK2A", "NEUROD6", "SLC17A6"),
  neuron_inhibitory = c("GAD1", "GAD2", "PVALB", "SST", "VIP", "CCK", "NPY"),
  astrocyte = c("GFAP", "AQP4", "SLC1A2", "SLC1A3", "ALDH1L1", "GJA1"),
  oligodendrocyte = c("MBP", "PLP1", "MOG", "MOBP", "MAG", "CNP"),
  microglia = c("P2RY12", "CX3CR1", "TMEM119", "CSF1R", "C1QB"),
  neutrophil = c("FCGR3B", "CXCR2", "CSF3R", "S100A12", "MNDA", "FPR1"),
  monocyte_macrophage = c("CD14", "CD68", "CD163", "LYZ", "MS4A7", "FCGR1A"),
  T_cell = c("CD3E", "CD3D", "CD2", "CD247", "IL7R", "TRAT1"),
  B_cell = c("MS4A1", "CD79A", "CD19", "CD22", "BANK1"),
  plasma_cell = c("MZB1", "JCHAIN", "IGJ", "TNFRSF17", "IGHM"),
  NK_cell = c("GNLY", "NKG7", "KLRD1", "PRF1", "GZMB"),
  erythrocyte = c("HBB", "HBA1", "HBA2", "ALAS2", "CA1", "SLC4A1"),
  platelet = c("PPBP", "PF4", "ITGA2B", "GP9", "TUBB1"),
  fibroblast = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
  endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5", "EMCN"),
  smooth_muscle = c("ACTA2", "MYH11", "DES", "CNN1", "TAGLN"),
  epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"),
  keratinocyte = c("KRT5", "KRT14", "KRT1", "KRT10", "LOR"),
  hepatocyte = c("ALB", "APOA1", "APOC3", "TF", "CYP3A4"),
  adipocyte = c("ADIPOQ", "LEP", "PLIN1", "CIDEA", "LPL"),
  interferon = c("IFI27", "IFI44L", "RSAD2", "IFIT1", "MX1", "ISG15"),
  proliferation = c("MKI67", "TOP2A", "CCNB1", "BIRC5", "CDK1"),
  stress_immediate_early = c("FOS", "FOSB", "JUN", "EGR1", "IER2", "ATF3", "DUSP1")
)

read_rn <- function(f) {
  h <- strsplit(readLines(f, n = 2), "\t", fixed = TRUE)
  d <- fread(f, sep = "\t", header = FALSE, skip = 1, data.table = FALSE, quote = "")
  names(d) <- if (length(h[[1]]) == length(h[[2]]) - 1) c("rn", h[[1]]) else c("rn", h[[1]][-1])
  rn <- as.character(d$rn)
  d$rn <- NULL
  m <- as.matrix(d)
  suppressWarnings(storage.mode(m) <- "double")
  rownames(m) <- rn
  m[!duplicated(rn), , drop = FALSE]
}
eta2 <- function(x, g) {
  ok <- is.finite(x)
  x <- x[ok]
  g <- g[ok]
  if (length(unique(g)) < 2) return(NA_real_)
  mt <- mean(x)
  sum(tapply(x, g, function(v) length(v) * (mean(v) - mt)^2)) / sum((x - mt)^2)
}

#### A. marker scores ####
one <- function(cd) {
  tg <- fread(paste0(base, "Targets/", cd, ".txt"), sep = "\t", data.table = FALSE)
  tg <- tg[!duplicated(tg$Sample), ]
  E <- read_rn(paste0(base, "GeneExpressionMatrix/", cd, ".txt"))
  tg <- tg[tg$Sample %in% colnames(E), ]
  E <- E[, tg$Sample, drop = FALSE]
  cas <- tg$Category == "Case"
  ctl <- tg$Category == "Control"
  st <- paste(tg$Study, tg$Sex)
  Z <- matrix(NA_real_, nrow(E), sum(cas), dimnames = list(rownames(E), tg$Sample[cas]))
  for (s in unique(st[cas])) {
    ki <- which(cas & st == s)
    ci <- which(ctl & st == s)
    if (length(ci) < 3) ci <- which(ctl & tg$Study == tg$Study[ki[1]])
    if (length(ci) < 3) ci <- which(ctl)
    mu <- rowMeans(E[, ci, drop = FALSE])
    v <- rowSums((E[, ci, drop = FALSE] - mu)^2) / (length(ci) - 1)
    sv <- squeezeVar(v, df = length(ci) - 1)$var.post
    sv[!is.finite(sv) | sv <= 0] <- median(sv[is.finite(sv) & sv > 0])
    Z[, tg$Sample[ki]] <- (E[, ki, drop = FALSE] - mu) / sqrt(sv)
  }
  Z[Z > 10] <- 10
  Z[Z < -10] <- -10
  m <- MEM[disease == cd]
  m <- m[sample %in% colnames(Z)]
  g <- sub(".*__", "", m$subgroup)
  rbindlist(lapply(names(MK), function(ct) {
    gg <- intersect(MK[[ct]], rownames(Z))
    if (length(gg) < 2) return(NULL)
    sc <- colMeans(Z[gg, m$sample, drop = FALSE])
    mm <- tapply(sc, g, mean)
    data.table(
      disease = cd, celltype = ct, n_markers = length(gg), subgroup = names(mm), mean_z = as.numeric(mm),
      eta2 = eta2(sc, g), p = tryCatch(kruskal.test(sc, factor(g))$p.value, error = function(e) NA_real_)
    )
  }))
}
A <- rbindlist(mclapply(dis, function(cd) tryCatch(one(cd), error = function(e) {
  message(cd, ": ", conditionMessage(e))
  NULL
}), mc.cores = CORES))
if (!nrow(A)) stop("no marker genes found in the expression matrices (check gene symbols)")
fwrite(A, paste0(od, "celltype_scores.txt"), sep = "\t")
SEP <- unique(A[, .(disease, celltype, n_markers, eta2, p)])[, q := p.adjust(p, "BH")]
SEP <- merge(SEP, A[, .(
  high = subgroup[which.max(mean_z)], low = subgroup[which.min(mean_z)],
  range_z = max(mean_z) - min(mean_z)
), by = .(disease, celltype)], by = c("disease", "celltype"))
SEP <- SEP[order(disease, -eta2)]
fwrite(SEP, paste0(od, "celltype_separation.txt"), sep = "\t")
TOPA <- SEP[, .SD[1:min(3, .N)], by = disease][,
  .(
    top_celltypes = paste(sprintf("%s %.2f (%s>%s)", celltype, eta2, high, low), collapse = "; "),
    max_eta2 = max(eta2, na.rm = TRUE)
  ),
  by = disease
]

#### B. GEO annotations ####
TOPB <- NULL
if (nzchar(GEODB) && file.exists(GEODB) && requireNamespace("RSQLite", quietly = TRUE)) {
  MEM[, gsm := {
    x <- regmatches(sample, regexpr("GSM[0-9]+", sample))
    y <- rep(NA_character_, .N)
    y[grepl("GSM[0-9]+", sample)] <- x
    y
  }]
  log_cat("samples with a GSM id in the file name: %d / %d\n", sum(!is.na(MEM$gsm)), nrow(MEM))
  con <- DBI::dbConnect(RSQLite::SQLite(), GEODB)
  ids <- unique(na.omit(MEM$gsm))
  G <- rbindlist(lapply(
    split(ids, ceiling(seq_along(ids) / 900)),
    function(x) as.data.table(DBI::dbGetQuery(con, sprintf(
      "select gsm, series_id, source_name_ch1, characteristics_ch1, title from gsm where gsm in (%s)",
      paste0("'", x, "'", collapse = ",")
    )))
  ))
  DBI::dbDisconnect(con)
  fwrite(G, paste0(od, "geo_samples.txt"), sep = "\t")
  ## long table of attributes: source_name + every "key: value" of characteristics
  L <- rbindlist(lapply(seq_len(nrow(G)), function(i) {
    ch <- trimws(unlist(strsplit(G$characteristics_ch1[i], ";\t|;\\s(?=[A-Za-z ]+:)", perl = TRUE)))
    ch <- ch[nzchar(ch) & grepl(":", ch)]
    kv <- if (length(ch)) data.table(
      attr = tolower(trimws(sub(":.*", "", ch))),
      value = tolower(trimws(sub("^[^:]*:", "", ch)))
    ) else NULL
    rbind(data.table(attr = "source_name", value = tolower(trimws(G$source_name_ch1[i]))), kv)[
      ,
      gsm := G$gsm[i]
    ]
  }))
  L <- unique(L, by = c("gsm", "attr"))
  B <- rbindlist(lapply(dis, function(cd) {
    m <- MEM[disease == cd & !is.na(gsm)]
    if (!nrow(m)) return(NULL)
    x <- merge(m[, .(gsm, sg = sub(".*__", "", subgroup))], L, by = "gsm")
    rbindlist(lapply(unique(x$attr), function(k) {
      y <- x[attr == k]
      if (nrow(y) < 0.8 * nrow(m) || uniqueN(y$value) < 2) return(NULL)
      num <- suppressWarnings(as.numeric(sub("[^0-9.].*$", "", y$value)))
      if (mean(is.finite(num)) >= 0.8 && uniqueN(num) > 10) {
        ok <- is.finite(num)
        return(data.table(
          disease = cd, attribute = k, type = "numeric", n = sum(ok), n_levels = uniqueN(num[ok]),
          effect = eta2(num[ok], y$sg[ok]),
          p = tryCatch(kruskal.test(num[ok], factor(y$sg[ok]))$p.value, error = function(e) NA_real_),
          by_subgroup = paste(sprintf(
            "%s: median %.3g", names(tapply(num[ok], y$sg[ok], median)),
            tapply(num[ok], y$sg[ok], median)
          ), collapse = " | ")
        ))
      }
      if (uniqueN(y$value) > 25 || uniqueN(y$value) >= 0.8 * nrow(y)) return(NULL)
      tb <- table(y$sg, y$value)
      cv <- sqrt(suppressWarnings(chisq.test(tb, correct = FALSE)$statistic) / (sum(tb) * (min(dim(tb)) - 1)))
      p <- tryCatch(fisher.test(tb, simulate.p.value = TRUE, B = 5000)$p.value, error = function(e) NA_real_)
      top <- apply(tb, 1, function(r) paste(head(sprintf(
        "%s %d", names(sort(r, decreasing = TRUE)),
        sort(r, decreasing = TRUE)
      ), 3), collapse = ", "))
      data.table(
        disease = cd, attribute = k, type = "categorical", n = sum(tb), n_levels = ncol(tb),
        effect = as.numeric(cv), p = p,
        by_subgroup = paste(sprintf("%s: %s", names(top), top), collapse = " | ")
      )
    }))
  }))
  if (nrow(B)) {
    B[, q := p.adjust(p, "BH")]
    B <- B[order(disease, -effect)]
    fwrite(B, paste0(od, "geo_attributes.txt"), sep = "\t")
    TOPB <- B[q <= 0.05, .SD[1:min(2, .N)], by = disease][,
      .(top_geo = paste(sprintf("%s %.2f", attribute, effect), collapse = "; "), max_geo = max(effect)),
      by = disease
    ]
  }
} else log_cat("GEOmetadb not given or not found: part B skipped\n")

#### Summary per disease ####
S <- merge(data.table(disease = dis), TOPA, by = "disease", all.x = TRUE)
if (!is.null(TOPB)) S <- merge(S, TOPB, by = "disease", all.x = TRUE)
if (!is.null(INFO)) S <- merge(INFO[, .(disease, n_cases, n_studies, k, silhouette)], S,
  by = "disease",
  all.y = TRUE
)
mg <- if ("max_geo" %in% names(S)) S$max_geo else rep(NA_real_, nrow(S))
S[, verdict := fifelse(
  !is.na(mg) & mg >= 0.7, "subgroups ~ GEO annotation",
  fifelse(
    !is.na(max_eta2) & max_eta2 >= 0.5, "subgroups ~ cell composition / program",
    "no single dominant driver"
  )
)]
S <- S[order(-max_eta2)]
fwrite(S, paste0(od, "summary.txt"), sep = "\t")
log_cat("\n== Drivers of the subgroups (eta2 = share of the case-to-case variance of the score explained by the subgroups; GEO = Cramer's V)\n")
log_print(S[, intersect(c(
  "disease", "n_cases", "n_studies", "k", "silhouette", "top_celltypes", "top_geo",
  "verdict"
), names(S)), with = FALSE])
log_cat("\ncell types/programs that separate subgroups most often (eta2 >= 0.3, q <= 0.05):\n")
log_print(SEP[eta2 >= 0.3 & q <= 0.05, .N, by = celltype][order(-N)])

## heatmap: subgroup x cell type mean z
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  H <- copy(A)[, sg := paste0(disease, "_", subgroup)][, mean_z := pmax(-3, pmin(3, mean_z))]
  H[, celltype := factor(celltype, names(MK))]
  p <- ggplot(H, aes(celltype, sg, fill = mean_z)) +
    geom_tile() +
    scale_fill_gradient2(
      low = "#2b6cb0", mid = "white", high = "#c53030", limits = c(-3, 3),
      name = "mean z vs controls"
    ) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      x = NULL, y = NULL,
      title = "Marker scores of each patient subgroup (z vs controls of the same study and sex)"
    )
  tryCatch(
    ggsave(paste0(od, "celltype_heatmap.pdf"), p,
      width = 10, height = max(6, 0.14 * uniqueN(H$sg)),
      device = "pdf", limitsize = FALSE
    ),
    error = function(e) log_cat("[heatmap skipped: %s]\n", conditionMessage(e))
  )
}
log_cat(
  "\nwritten: %s (report.txt, summary.txt, celltype_separation.txt, celltype_scores.txt%s, celltype_heatmap.pdf)\n",
  od, if (!is.null(TOPB)) ", geo_attributes.txt" else ""
)
