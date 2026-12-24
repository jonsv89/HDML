## Multiplex similarity against simpler and published disease-similarity scores: shared variables,
## Jaccard, idf-weighted cosine, mean rank across layers, network separation (Menche et al., 2015)
## and a genes + symptoms multiplex.
##
## Usage: Rscript 03_published_scores.R <ml> <comorbidity_files> [sims_dir] [ppi] [n_sub=200] [min_genes=5]
## Output: MultiplexAnalysis/Baselines_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
options(width = 230, datatable.print.nrows = 300, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
sims_dir <- if (length(args) >= 3 && nzchar(args[3])) args[3] else paste0(
  "MultiplexAnalysis/LayerSubsetRWR_",
  ml, "/"
)
if (!grepl("/$", sims_dir)) sims_dir <- paste0(sims_dir, "/")
ppi_f <- if (length(args) >= 4 && nzchar(args[4])) args[4] else "none"
n_sub <- if (length(args) >= 5 && nzchar(args[5])) as.integer(args[5]) else 200L
min_g <- if (length(args) >= 6 && nzchar(args[6])) as.integer(args[6]) else 5L
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
out_dir <- paste0("MultiplexAnalysis/Baselines_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
report <- paste0(out_dir, "report.txt")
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
symptom_top <- 25L

sm <- readRDS(paste0(sims_dir, "sims.rds"))
common <- sm$common
nC <- length(common)
log_cat(
  "HDML similarities from %s: %d diseases; variants: %s\n", sims_dir, nC,
  paste(names(sm$SIMS), collapse = ", ")
)

#### Evaluation networks (same construction and seed as 31) ####
# HDML_CROSS_CHAPTER=1: evaluate only pairs from different ICD-10 chapters (approximate, letter-based, as in 28)
cross <- Sys.getenv("HDML_CROSS_CHAPTER", "0") == "1"
chap <- function(x) {
  l <- substr(x, 1, 1)
  n <- suppressWarnings(as.integer(substr(x, 2, 3)))
  ifelse(l %in% c("A", "B"), "I",
    ifelse(l == "C" | (l == "D" & !is.na(n) & n <= 48), "II",
      ifelse(l == "D", "III", ifelse(l == "H" & !is.na(n) & n >= 60, "VIII",
        ifelse(l == "S" | l == "T", "XIX", ifelse(l %in% c("V", "W", "X", "Y"), "XX", l))
      ))
    )
  )
}
if (cross) log_cat("evaluation restricted to pairs from different ICD-10 chapters\n")
CLEAN <- Sys.getenv("HDML_CLEAN", "0") == "1" # 1 = clean pairs only (no same ICD-10 block, no R code)
clean_keep <- function(x1, x2) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(x1, 1, 1)
  l2 <- substr(x2, 1, 1)
  !(l1 == l2 & tn(x1) == tn(x2)) & l1 != "R" & l2 != "R"
}
if (CLEAN) log_cat("HDML_CLEAN=1: evaluation restricted to clean pairs\n")
tags <- sub("\\.[^.]*$", "", basename(files))
NET <- list()
set.seed(20251204)
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  a <- toupper(as.character(cm[[1]]))
  b <- toupper(as.character(cm[[2]]))
  U <- sort(intersect(common, unique(c(a, b))))
  nU <- length(U)
  ij <- which(upper.tri(matrix(0, nU, nU)), arr.ind = TRUE)
  ia <- match(a, U)
  ib <- match(b, U)
  ok <- !is.na(ia) & !is.na(ib) & ia != ib
  ek <- unique((pmin(ia, ib)[ok] - 1) * nU + pmax(ia, ib)[ok])
  y <- as.integer(((ij[, 1] - 1) * nU + ij[, 2]) %in% ek)
  rn <- runif(nrow(ij))
  if (cross) {
    kp <- chap(U[ij[, 1]]) != chap(U[ij[, 2]])
    ij <- ij[kp, , drop = FALSE]
    y <- y[kp]
    rn <- rn[kp]
  }
  if (CLEAN) {
    kp <- clean_keep(U[ij[, 1]], U[ij[, 2]])
    ij <- ij[kp, , drop = FALSE]
    y <- y[kp]
    rn <- rn[kp]
  }
  NET[[tags[k]]] <- list(U = U, ij = ij, y = y, rnd = rn, nU = nU, ix = match(U, common))
  log_cat("network %s: %d diseases, %d pairs, %d comorbid (%.2f%%)\n", tags[k], nU, nrow(ij), sum(y), 100 *
    mean(y))
}
metrics <- function(s, y, rnd) {
  o <- order(-s, rnd, method = "radix")
  yy <- y[o]
  N <- as.numeric(length(yy))
  np <- as.numeric(sum(yy))
  nn <- N - np
  rp <- which(yy == 1)
  auc <- 1 - (sum(as.numeric(rp)) - np * (np + 1) / 2) / (np * nn)
  prec <- cumsum(yy) / seq_len(N)
  ap <- sum(prec[rp]) / np
  k1 <- ceiling(0.01 * N)
  c(
    AUROC = auc, AUPRC_over_base = ap / (np / N), P1pct = sum(yy[seq_len(k1)]) / k1,
    Rprec = sum(yy[seq_len(np)]) / np
  )
}

#### Methods: named list of nC x nC score matrices (higher = more similar) ####
METH <- list()
FAM <- character()
add_m <- function(nm, S, fam) {
  METH[[nm]] <<- S
  FAM[nm] <<- fam
}
for (v in names(sm$SIMS)) add_m(paste0("HDML: ", v), sm$SIMS[[v]], "HDML")

lay_file <- c(
  gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
  microbiome = "ICD10_microbiome.txt",
  drugs = switch(sub("_noleak$", "", ml),
    ctd = "ICD10_drug.txt",
    chembl = "ICD10_drugchembl.txt",
    chemblall = "ICD10_drugchembl2.txt",
    "ICD10_drug.txt"
  ),
  symptom = "ICD10_mksymptom.txt", methylome = "ICD10_methylome.txt",
  transcriptome = "ICD10_transcriptome.txt"
)
read_layer <- function(lay) {
  f <- paste0(DATA, lay_file[[lay]])
  if (!file.exists(f)) return(NULL)
  tab <- fread(f, stringsAsFactors = FALSE)
  bt <- data.table(dis = toupper(as.character(tab[[1]])), base = toupper(trimws(as.character(tab[[2]]))))
  bt[, key := base]
  if (lay == "symptom") {
    wc <- intersect(c("tfidf", "tf_idf", "weight", "fs", "ifs"), names(tab))
    if (!length(wc)) wc <- names(tab)[-(1:2)][sapply(tab[, -(1:2)], is.numeric)][1]
    if (length(wc) && !is.na(wc[1])) {
      bt[, val := abs(as.numeric(tab[[wc[1]]]))]
      bt <- bt[!is.na(val) & val > 0][order(dis, -val)][, head(.SD, symptom_top), by = dis]
      bt[, val := NULL]
    }
  }
  if (lay == "microbiome") {
    dcol <- intersect(c("direction", "fsd", "ifsd"), names(tab))[1]
    if (!is.na(dcol)) {
      dd <- if (dcol == "direction") as.character(tab[[dcol]]) else ifelse(as.numeric(tab[[dcol]]) < 0,
        "down", "up"
      )
      bt[, key := paste0(base, "|", dd)]
    }
  }
  bt <- unique(bt[!is.na(dis) & !is.na(base) & dis != "" & base != "" & base != "NA" & dis %in% common],
    by = c("dis", "key")
  )
  keys <- sort(unique(bt$key))
  X <- sparseMatrix(
    i = match(bt$dis, common), j = match(bt$key, keys), x = 1, dims = c(nC, length(keys)),
    dimnames = list(common, keys)
  )
  list(X = X[, , drop = FALSE], bt = bt)
}
rowcos <- function(X) {
  n <- sqrt(Matrix::rowSums(X^2))
  Xn <- Diagonal(x = ifelse(n > 0, 1 / n, 0)) %*% X
  as.matrix(Matrix::tcrossprod(Xn))
}
rank_pct <- function(S) {
  v <- S[upper.tri(S)]
  r <- rank(v, ties.method = "average") / length(v)
  M <- matrix(0, nrow(S), ncol(S))
  M[upper.tri(M)] <- r
  M + t(M)
}
fus <- list()
degs <- matrix(0, nC, 0)
LAY <- list()
for (lay in names(lay_file)) {
  L <- tryCatch(read_layer(lay), error = function(e) {
    log_cat("layer %s: ERROR while reading (%s)\n", lay, conditionMessage(e))
    NULL
  })
  if (is.null(L)) {
    if (!file.exists(paste0(DATA, lay_file[[lay]]))) log_cat(
      "layer %s: file %s not found, skipped\n", lay,
      lay_file[[lay]]
    )
    next
  }
  X <- L$X
  X@x[] <- 1
  nv <- Matrix::rowSums(X)
  has <- nv > 0
  df <- Matrix::colSums(X)
  N <- sum(has)
  log_cat("layer %-12s: %d of %d diseases with annotations, %d variables\n", lay, sum(has), nC, ncol(X))
  LAY[[lay]] <- L
  sh <- as.matrix(Matrix::tcrossprod(X))
  jac <- sh / pmax(outer(nv, nv, "+") - sh, 1)
  cs <- sh / pmax(sqrt(outer(nv, nv)), 1e-9)
  W <- X %*% Diagonal(x = log((N + 1) / (df + 1)))
  wc <- rowcos(W)
  nm <- if (lay == "gene") "gene" else lay
  add_m(paste0(nm, ": shared count", if (lay == "gene") " (Goh-type)" else ""), sh, "baseline")
  add_m(paste0(nm, ": Jaccard"), jac, "baseline")
  add_m(paste0(nm, ": cosine"), cs, "baseline")
  add_m(paste0(nm, ": idf-cosine"), wc, "baseline")
  fus[[lay]] <- rank_pct(wc)
  degs <- cbind(degs, log1p(nv))
}
if (length(fus)) {
  add_m("naive fusion: mean rank of idf-cosines", Reduce(`+`, fus) / length(fus), "integration baseline")
  tot <- rowSums(degs)
  add_m("degree only: annotations per disease", outer(tot, tot, "+"), "degree baseline")
}

#### Menche et al. 2015 separation (optional) ####
if (ppi_f != "none" && file.exists(ppi_f) && !is.null(LAY[["gene"]])) {
  suppressPackageStartupMessages(library(igraph))
  pp <- fread(ppi_f, header = "auto")[, 1:2]
  colnames(pp) <- c("a", "b")
  pp[, `:=`(a = toupper(as.character(a)), b = toupper(as.character(b)))]
  pp <- unique(pp[a != b])
  g <- simplify(graph_from_data_frame(pp, directed = FALSE))
  cc <- components(g)
  g <- induced_subgraph(g, which(cc$membership == which.max(cc$csize)))
  log_cat("\nPPI: %d proteins and %d interactions in the largest component\n", vcount(g), ecount(g))
  gb <- LAY$gene$bt[base %in% V(g)$name]
  gb <- gb[dis %in% common]
  ng <- gb[, .N, by = dis]
  okd <- ng[N >= min_g, dis]
  log_cat(
    "Menche: %d of %d diseases have >= %d genes in the PPI (%.0f%% of annotated genes found in the PPI)\n",
    length(okd), nC, min_g, 100 * nrow(gb) / nrow(LAY$gene$bt[dis %in% common])
  )
  gb <- gb[dis %in% okd]
  Gn <- sort(unique(gb$base))
  D <- distances(g, v = Gn, to = Gn)
  D[!is.finite(D)] <- NA
  idx <- split(match(gb$base, Gn), gb$dis)
  M <- matrix(NA_real_, length(Gn), length(okd), dimnames = list(Gn, okd))
  for (B in okd) {
    cols <- idx[[B]]
    m <- D[, cols[1]]
    for (c in cols[-1]) m <- pmin(m, D[, c])
    M[, B] <- m
  }
  Xn <- sparseMatrix(i = match(gb$dis, okd), j = match(gb$base, Gn), x = 1, dims = c(length(okd), length(Gn)))
  Xn <- Diagonal(x = 1 / Matrix::rowSums(Xn)) %*% Xn
  S <- as.matrix(Xn %*% M)
  dAB <- (S + t(S)) / 2
  dAA <- sapply(okd, function(A) {
    cols <- idx[[A]]
    Dm <- D[cols, cols, drop = FALSE]
    diag(Dm) <- Inf
    mean(apply(Dm, 1, min), na.rm = TRUE)
  })
  sAB <- dAB - outer(dAA, dAA, "+") / 2
  sc <- matrix(NA_real_, nC, nC, dimnames = list(common, common))
  i2 <- match(okd, common)
  sc[i2, i2] <- -sAB
  sc[is.na(sc)] <- min(sc, na.rm = TRUE) - 1
  add_m(sprintf("Menche separation (-s_AB, >=%d genes)", min_g), sc, "published")
} else if (ppi_f != "none") log_cat("\nPPI file not found or gene file missing: Menche separation skipped\n")

#### Evaluate everything ####
res <- rbindlist(lapply(names(METH), function(nm) rbindlist(lapply(tags, function(tg) {
  nt <- NET[[tg]]
  Ss <- METH[[nm]][nt$ix, nt$ix]
  data.table(
    network = tg, method = nm, family = FAM[[nm]],
    t(metrics(Ss[cbind(nt$ij[, 1], nt$ij[, 2])], nt$y, nt$rnd))
  )
}))))
res[, (c("AUROC", "AUPRC_over_base", "P1pct", "Rprec")) := lapply(.SD, signif, 4),
  .SDcols = c("AUROC", "AUPRC_over_base", "P1pct", "Rprec")
]
fwrite(res, paste0(out_dir, "metrics_all_methods.txt"), sep = "\t")
log_cat("\n################ all methods on the same diseases and pairs ################\n")
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(res[network == tg][order(-AUROC), .(method, family, AUROC, AUPRC_over_base, P1pct, Rprec)])
}

#### Subsampling test: HDML (all layers) vs every method ####
ref <- "HDML: all"
if (!(ref %in% names(METH))) ref <- names(METH)[1]
best_b <- res[family == "baseline", .(m = mean(AUROC)), by = method][order(-m)]
best_b[, layer := sub(":.*$", "", method)]
keepb <- best_b[, .SD[1], by = layer]$method
sel <- unique(c(
  names(METH)[FAM == "HDML"], keepb,
  names(METH)[FAM %in% c("integration baseline", "degree baseline", "published")]
))
log_cat(
  "\nsubsampling (%d subsets of 80%% of the diseases) for: %s\nreference: %s\n", n_sub,
  paste(sel, collapse = " | "), ref
)
set.seed(99)
SUB <- list()
for (tg in tags) {
  nt <- NET[[tg]]
  Ss <- lapply(sel, function(nm) {
    Sm <- METH[[nm]][nt$ix, nt$ix]
    Sm[cbind(nt$ij[, 1], nt$ij[, 2])]
  })
  names(Ss) <- sel
  for (s in seq_len(n_sub)) {
    fl <- rep(FALSE, nt$nU)
    fl[sample(nt$nU, round(0.8 * nt$nU))] <- TRUE
    pm <- fl[nt$ij[, 1]] & fl[nt$ij[, 2]]
    SUB[[length(SUB) + 1]] <- rbindlist(lapply(sel, function(nm) {
      mt <- metrics(Ss[[nm]][pm], nt$y[pm], nt$rnd[pm])
      data.table(
        network = tg, sub = s, method = nm, AUROC = mt[["AUROC"]],
        AUPRC_over_base = mt[["AUPRC_over_base"]]
      )
    }))
  }
}
sub <- rbindlist(SUB)
wr <- rbindlist(lapply(c("AUROC", "AUPRC_over_base"), function(m) {
  w <- dcast(sub, network + sub ~ method, value.var = m)
  rbindlist(lapply(
    setdiff(sel, ref),
    function(nm) w[, .(
      metric = m, method = nm, mean_HDML_minus_method = mean(get(ref) - get(nm)),
      ci_low = quantile(get(ref) - get(nm), 0.025), ci_high = quantile(get(ref) - get(nm), 0.975),
      HDML_wins = mean(get(ref) > get(nm))
    ), by = network]
  ))
}))
num <- c("mean_HDML_minus_method", "ci_low", "ci_high", "HDML_wins")
wr[, (num) := lapply(.SD, signif, 3), .SDcols = num]
fwrite(wr, paste0(out_dir, "subsample_winrate.txt"), sep = "\t")
log_cat(
  "\n################ how often does %s beat each method? (HDML_wins = fraction of subsets; difference with 95%% interval) ################\n",
  ref
)
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(wr[network == tg][order(metric, mean_HDML_minus_method)])
}
log_cat(
  "\nNote: subsets overlap heavily, so win rates describe stability to the choice of diseases, not independent replication.\nOutputs in %s\n",
  out_dir
)
