## Random walk on the multiplex and on subsets of its layers, against rewired multiplexes.
##
## Every layer is rewired keeping the degree of every disease; all variants are evaluated on the same
## diseases.
##
## Usage: Rscript 02_layer_subsets_and_nulls.R <ml> <comorbidity_files> [n_perm=100] [variants] [delta=0.5] [restart=0.7]
## variants: ';'-separated list of all | drop:<layers> | only:<layers>
## Options: HDML_CLEAN=1, HDML_OUT_TAG
## Output: MultiplexAnalysis/LayerSubsetRWR_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(igraph)
})
options(width = 230, datatable.print.nrows = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
n_perm <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 100L
vspec <- strsplit(if (length(args) >= 4 &&
  nzchar(args[4])) args[4] else "all;drop:symptom,drugs;drop:symptom;drop:drugs", ";")[[1]]
delta <- if (length(args) >= 5 && nzchar(args[5])) as.numeric(args[5]) else 0.5
rest <- if (length(args) >= 6 && nzchar(args[6])) as.numeric(args[6]) else 0.7
focus <- if (length(args) >= 7 && nzchar(args[7])) args[7] else "U07"
ndd <- strsplit(if (length(args) >= 8 &&
  nzchar(args[8])) args[8] else "G30,G20,F03,G31,G35,G10,G12,G23,F01,F02,F00", ",")[[1]]
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0("MultiplexAnalysis/LayerSubsetRWR_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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

lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
L <- length(layers)
und <- function(e) {
  e <- e[a != b]
  unique(data.table(a = pmin(e$a, e$b), b = pmax(e$a, e$b)))
}
INTRA <- lapply(seq_len(L), function(i) {
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(e) <- c("a", "b")
  e <- e[!is.na(a) & !is.na(b)]
  und(data.table(a = toupper(e$a), b = toupper(e$b)))
})
names(INTRA) <- layers
## variants -> layer index sets
VAR <- list()
for (s in vspec) {
  s <- trimws(s)
  if (s == "all") VAR[["all"]] <- seq_len(L) else {
    m <- strsplit(s, ":")[[1]]
    ls <- strsplit(m[2], ",")[[1]]
    if (!all(ls %in% layers)) stop("unknown layer in ", s, "; layers: ", paste(layers, collapse = ","))
    idx <- if (m[1] == "drop") setdiff(seq_len(L), match(ls, layers)) else if (m[1] == "only") match(
      ls,
      layers
    ) else stop("bad variant ", s)
    VAR[[paste0(m[1], "-", gsub(",", "+", m[2]))]] <- idx
  }
}
dis_in <- function(idx) sort(unique(unlist(lapply(INTRA[idx], function(e) c(e$a, e$b)))))
common <- Reduce(intersect, lapply(VAR, dis_in))
allD <- dis_in(seq_len(L))
log_cat("layers: %s\n", paste(sprintf("%s(%d edges)", layers, sapply(INTRA, nrow)), collapse = ", "))
for (v in names(VAR)) log_cat(
  "variant %-28s layers: %s | %d diseases\n", v,
  paste(layers[VAR[[v]]], collapse = ","), length(dis_in(VAR[[v]]))
)
log_cat(
  "common universe: %d diseases; delta (identity) %.2f, restart %.2f, n_perm %d\n", length(common),
  delta, rest, n_perm
)

#### Evaluation networks on the common universe ####
# 1 = evaluate only clean pairs: not in the same ICD-10 block (same letter and tens) and no R code (as in 38 and 46)
CLEAN <- Sys.getenv("HDML_CLEAN", "0") == "1"
clean_keep <- function(x1, x2) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(x1, 1, 1)
  l2 <- substr(x2, 1, 1)
  !(l1 == l2 & tn(x1) == tn(x2)) & l1 != "R" & l2 != "R"
}
if (CLEAN) log_cat("HDML_CLEAN=1: evaluation restricted to clean pairs (no same ICD-10 block, no R code)\n")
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
  if (CLEAN) {
    kp <- clean_keep(U[ij[, 1]], U[ij[, 2]])
    ij <- ij[kp, , drop = FALSE]
    y <- y[kp]
    rn <- rn[kp]
  }
  NET[[tags[k]]] <- list(U = U, ij = ij, y = y, rnd = rn, nU = nU)
  log_cat(
    "network %s: %d diseases in the common universe, %d pairs, %d comorbid (%.2f%%)\n", tags[k], nU,
    nrow(ij), sum(y), 100 * mean(y)
  )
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

#### Multiplex RWR for a variant given its (possibly rewired) layers; returns cosine matrix over the common universe ####
sim_variant <- function(idx, LAY) {
  nd <- rbindlist(lapply(idx, function(l) data.table(d = unique(c(LAY[[l]]$a, LAY[[l]]$b)), l = l)))
  nd[, id := .I]
  nN <- nrow(nd)
  nid <- function(dd_, ll_) nd[data.table(l = ll_, d = dd_), on = c("l", "d")]$id
  A <- Reduce(`+`, lapply(idx, function(l) {
    e <- LAY[[l]]
    i <- nid(e$a, l)
    j <- nid(e$b, l)
    sparseMatrix(i = c(i, j), j = c(j, i), x = 1, dims = c(nN, nN))
  }))
  A@x[] <- 1
  idp <- nd[, .(ids = list(id), n = .N), by = d][n > 1]
  Aid <- if (nrow(idp)) {
    ij <- rbindlist(lapply(idp$ids, function(v) {
      g <- as.data.table(expand.grid(V1 = v, V2 = v))
      g[V1 != V2]
    }))
    sparseMatrix(i = ij$V1, j = ij$V2, x = 1, dims = c(nN, nN))
  } else sparseMatrix(i = integer(0), j = integer(0), dims = c(nN, nN))
  di <- Matrix::colSums(A)
  dd <- Matrix::colSums(Aid)
  w_i <- (1 - delta) * (di > 0)
  w_d <- delta * (dd > 0)
  tot <- w_i + w_d
  self <- tot == 0
  tot[self] <- 1
  P <- A %*% Diagonal(x = ifelse(di > 0, w_i / tot / pmax(di, 1), 0)) + Aid %*%
    Diagonal(x = ifelse(dd > 0, w_d / tot / pmax(dd, 1), 0)) + Diagonal(x = as.numeric(self))
  seeds <- sort(unique(nd$d))
  S0 <- sparseMatrix(i = nd$id, j = match(nd$d, seeds), x = 1, dims = c(nN, length(seeds)))
  S0 <- S0 %*% Diagonal(x = 1 / Matrix::colSums(S0))
  S0d <- as.matrix(S0)
  X <- S0d
  for (it in 1:200) {
    Xn <- (1 - rest) * as.matrix(P %*% X) + rest * S0d
    if (max(abs(Xn - X)) < 1e-7) {
      X <- Xn
      break
    }
    X <- Xn
  }
  keep <- !is.na(match(nd$d, common))
  G <- sparseMatrix(i = match(nd$d[keep], common), j = nd$id[keep], x = 1, dims = c(length(common), nN))
  D <- as.matrix(G %*% X)
  D[is.na(D)] <- 0 # rows: common targets; cols: seeds of this variant
  cs <- match(common, seeds)
  for (r in seq_along(common)) if (!is.na(cs[r])) D[r, cs[r]] <- 1
  Z <- D / pmax(sqrt(rowSums(D^2)), 1e-300)
  tcrossprod(Z)
}
eval_sim <- function(S) do.call(rbind, lapply(tags, function(tg) {
  nt <- NET[[tg]]
  ix <- match(nt$U, common)
  Ss <- S[ix, ix]
  data.table(network = tg, t(metrics(Ss[cbind(nt$ij[, 1], nt$ij[, 2])], nt$y, nt$rnd)))
}))

#### Observed ####
t0 <- Sys.time()
OBS <- list()
SIMS <- list()
for (v in names(VAR)) {
  SIMS[[v]] <- sim_variant(VAR[[v]], INTRA)
  OBS[[v]] <- eval_sim(SIMS[[v]])[, variant := v]
  log_cat("observed %s done (%.1f min)\n", v, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
obs <- rbindlist(OBS)
# used by 03_published_scores.R
saveRDS(list(common = common, SIMS = SIMS, variants = VAR, layers = layers), paste0(out_dir, "sims.rds"))
fi <- match(focus, common)
if (!is.na(fi)) {
  nd_ <- intersect(ndd, common)
  fp <- rbindlist(lapply(names(SIMS), function(v) {
    s <- SIMS[[v]][fi, ]
    s[fi] <- NA
    data.table(
      variant = v, target = nd_, cos = s[match(nd_, common)],
      pct = sapply(nd_, function(t) mean(s > s[match(t, common)], na.rm = TRUE))
    )
  }))
  fwrite(fp, paste0(out_dir, "focus_pairs.txt"), sep = "\t")
  log_cat("\nfocus %s: percentile of each NDD among the common universe (0.01 = top 1%%)\n", focus)
  log_print(dcast(fp, target ~ variant, value.var = "pct"))
} else log_cat("\nfocus %s not in the common universe\n", focus)
log_cat("\n################ observed ################\n")
log_print(obs[, .(network, variant,
  AUROC = round(AUROC, 4), AUPRC_over_base = round(AUPRC_over_base, 3),
  P1pct = round(P1pct, 4), Rprec = round(Rprec, 4)
)][order(network, variant)])

#### Null: rewired layers (resumable) ####
rewire_layer <- function(e) {
  g <- graph_from_edgelist(as.matrix(e[, .(a, b)]), directed = FALSE)
  g <- simplify(g)
  g <- rewire(g, keeping_degseq(niter = ceiling(10 * ecount(g))))
  m <- as_edgelist(g)
  und(data.table(a = m[, 1], b = m[, 2]))
}
nf <- paste0(out_dir, "nulls.rds")
NUL <- if (file.exists(nf)) readRDS(nf) else list()
log_cat(
  "\nnull: %d replicates with degree-preserving rewired layers (%d already done)\n", n_perm,
  length(NUL)
)
t0 <- Sys.time()
needed <- sort(unique(unlist(VAR)))
for (r in seq_len(n_perm)) {
  if (r <= length(NUL)) next
  set.seed(3000 + r)
  REW <- INTRA
  for (l in needed) REW[[l]] <- rewire_layer(INTRA[[l]])
  NUL[[r]] <- rbindlist(lapply(
    names(VAR),
    function(v) eval_sim(sim_variant(VAR[[v]], REW))[, variant := v]
  ))[, rep := r]
  saveRDS(NUL, nf)
  if (r %% 5 == 0 || r == 1) log_cat(
    "  replicate %d / %d (%.1f min)\n", r, n_perm,
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  )
}
nul <- rbindlist(NUL)
mets <- c("AUROC", "AUPRC_over_base", "P1pct", "Rprec")
tab <- rbindlist(lapply(tags, function(tg) rbindlist(lapply(
  names(VAR),
  function(v) rbindlist(lapply(mets, function(m) {
    o <- obs[network == tg & variant == v][[m]]
    nl <- nul[network == tg & variant == v][[m]]
    data.table(
      network = tg, variant = v, metric = m, observed = o, null_mean = mean(nl), null_sd = sd(nl),
      excess = o - mean(nl), z = (o - mean(nl)) / sd(nl), p_vs_null = (1 + sum(nl >= o)) / (1 + length(nl)),
      n_null = length(nl)
    )
  }))
))))
## retention of the excess relative to the full multiplex
tab[, excess_vs_all := excess / excess[variant == "all"], by = .(network, metric)]
num <- setdiff(names(tab), c("network", "variant", "metric", "n_null"))
tab[, (num) := lapply(.SD, signif, 4), .SDcols = num]
fwrite(tab, paste0(out_dir, "metrics.txt"), sep = "\t")
log_cat("\n################ variants vs rewired layers ################\n")
log_cat("excess = observed - null mean (null: every layer rewired preserving node degree); excess_vs_all = excess / excess of the variant 'all'. z = excess / null sd.\n")
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(tab[network == tg][order(metric, variant)])
}
log_cat("\nOutputs in %s\n", out_dir)
