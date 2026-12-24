## Random walk on the interconnected multilayer network (layers joined by identity edges, by the
## links between variables, or both).
##
## Usage: Rscript 08_links_random_walk.R <ml> <comorbidity_files> [links] [n_perm=100] [restart=0.7] [delta=0.5]
## Output: MultiplexAnalysis/Interconnected_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
options(width = 230, datatable.print.nrows = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
inter <- strsplit(if (length(args) >= 3 &&
  nzchar(args[3])) args[3] else "drug_gene,drug_mirna,drug_microbiome", ",")[[1]]
n_perm <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 100L
rest <- if (length(args) >= 5 && nzchar(args[5])) as.numeric(args[5]) else 0.7
delta <- if (length(args) >= 6 && nzchar(args[6])) as.numeric(args[6]) else 0.5
focus <- if (length(args) >= 7 && nzchar(args[7])) args[7] else "U07"
ndd <- strsplit(if (length(args) >= 8 &&
  nzchar(args[8])) args[8] else "G30,G20,F03,G31,G35,G10,G12,G23,F01,F02,F00", ",")[[1]]
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
IL_DIR <- Sys.getenv("HDML_INTERLAYERS", "HDMLN/Interlayers/")
name_map <- c(ctd = "CTD", chembl = "ChEMBL", chemblall = "ChEMBLall")
out_dir <- paste0("MultiplexAnalysis/Interconnected_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
tok <- c(
  drug = "drugs", drugs = "drugs", mirna = "miRNA", gene = "gene", metabolome = "metabolome",
  microbiome = "microbiome", symptom = "symptom"
)

#### Layers, interlayers, nodes ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
L <- length(layers)
INTRA <- lapply(seq_len(L), function(i) {
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(e) <- c("a", "b")
  e <- e[!is.na(b) & a != b]
  unique(data.table(a = toupper(e$a), b = toupper(e$b)))
})
names(INTRA) <- layers
IL <- list()
for (nm in inter) {
  f <- paste0(IL_DIR, nm, ".txt")
  if (!file.exists(f)) stop("interlayer file not found: ", f)
  tk <- strsplit(nm, "_")[[1]][1:2]
  lx <- tok[[tk[1]]]
  ly <- tok[[tk[2]]]
  if (!all(c(lx, ly) %in% layers)) {
    log_cat(
      "interlayer %s skipped: layer(s) %s not in the multiplex\n", nm,
      paste(setdiff(c(lx, ly), layers), collapse = ",")
    )
    next
  }
  e <- fread(f, header = TRUE, sep = "\t")
  w <- as.numeric(e[[3]])
  e <- data.table(a = toupper(e[[1]]), b = toupper(e[[2]]))[w > 0 & !is.na(w)]
  IL[[nm]] <- list(lx = match(lx, layers), ly = match(ly, layers), e = unique(e))
}
inter <- names(IL)
dis <- sort(unique(c(
  unlist(lapply(INTRA, function(e) c(e$a, e$b))),
  unlist(lapply(IL, function(z) c(z$e$a, z$e$b)))
)))
nD <- length(dis)
# diseases of the reference multiplex (evaluation universe)
mult_dis <- sort(unique(unlist(lapply(INTRA, function(e) c(e$a, e$b)))))
## node table: (disease, layer) from intralayer edges and interlayer endpoints
nd <- rbindlist(c(
  lapply(seq_len(L), function(l) data.table(d = unique(c(INTRA[[l]]$a, INTRA[[l]]$b)), l = l)),
  lapply(IL, function(z) rbind(
    data.table(d = unique(z$e$a), l = z$lx),
    data.table(d = unique(z$e$b), l = z$ly)
  ))
))
nd <- unique(nd)
nd[, id := .I]
nN <- nrow(nd)
setkey(nd, l, d)
nid <- function(dd_, ll_) nd[data.table(l = ll_, d = dd_), on = c("l", "d")]$id
log_cat(
  "interconnected network (%s): %d diseases (%d in the multiplex), %d nodes (disease, layer), %d layers\n",
  ml, nD, length(mult_dis), nN, L
)
log_cat(
  "interlayers used: %s\n",
  paste(sprintf(
    "%s=%d (%s-%s)", inter, sapply(IL, function(z) nrow(z$e)), layers[sapply(IL, `[[`, "lx")],
    layers[sapply(IL, `[[`, "ly")]
  ), collapse = "; ")
)
log_cat("restart %.2f, delta %.2f\n", rest, delta)

sp_sym <- function(i, j, n) {
  m <- sparseMatrix(i = c(i, j), j = c(j, i), x = 1, dims = c(n, n))
  m@x[] <- 1
  m
} # binary, symmetric
A_intra <- Reduce(`+`, lapply(seq_len(L), function(l) {
  e <- INTRA[[l]]
  sp_sym(nid(e$a, l), nid(e$b, l), nN)
}))
A_intra@x[] <- 1
nd2 <- nd[order(d)]
idp <- nd[, .(ids = list(id), n = .N), by = d][n > 1] # identity coupling: all copies of a disease
A_id <- if (nrow(idp)) {
  ij <- rbindlist(lapply(idp$ids, function(v) {
    g <- as.data.table(expand.grid(V1 = v, V2 = v))
    g[V1 != V2]
  }))
  sparseMatrix(i = ij$V1, j = ij$V2, x = 1, dims = c(nN, nN))
} else sparseMatrix(i = integer(0), j = integer(0), dims = c(nN, nN))
inter_adj <- function(shuffle) {
  ii <- integer(0)
  jj <- integer(0)
  for (z in IL) {
    b <- z$e$b
    if (shuffle) b <- sample(b)
    ii <- c(ii, nid(z$e$a, z$lx))
    jj <- c(jj, nid(b, z$ly))
  }
  ok <- ii != jj
  m <- sp_sym(ii[ok], jj[ok], nN)
  m
}
A_int_obs <- inter_adj(FALSE)

## transition matrix (column-stochastic) for given adjacency set and deltas
make_P <- function(Ai, d_id, d_int) {
  di <- Matrix::colSums(A_intra)
  dd <- Matrix::colSums(A_id)
  dn <- Matrix::colSums(Ai)
  w_i <- (1 - d_id - d_int) * (di > 0)
  w_d <- d_id * (dd > 0)
  w_n <- d_int * (dn > 0)
  tot <- w_i + w_d + w_n
  self <- tot == 0
  tot[self] <- 1
  ci <- ifelse(di > 0, w_i / tot / pmax(di, 1), 0)
  cd <- ifelse(dd > 0, w_d / tot / pmax(dd, 1), 0)
  cn <- ifelse(dn > 0, w_n / tot / pmax(dn, 1), 0)
  P <- A_intra %*% Diagonal(x = ci) + A_id %*% Diagonal(x = cd) + Ai %*% Diagonal(x = cn)
  P + Diagonal(x = as.numeric(self))
}
## seeds: every disease in all its nodes, equal weight
S0 <- sparseMatrix(i = nd$id, j = match(nd$d, dis), x = 1, dims = c(nN, nD))
S0 <- S0 %*% Diagonal(x = 1 / Matrix::colSums(S0))
# node -> disease (sum over layers)
G <- sparseMatrix(i = match(nd$d, dis), j = nd$id, x = 1, dims = c(nD, nN))
rwr <- function(P, tol = 1e-7, maxit = 200) {
  X <- as.matrix(S0)
  S0d <- as.matrix(S0)
  for (it in seq_len(maxit)) {
    Xn <- (1 - rest) * as.matrix(P %*% X) + rest * S0d
    if (max(abs(Xn - X)) < tol) {
      X <- Xn
      break
    }
    X <- Xn
  }
  D <- as.matrix(G %*% X)
  D
} # D[target disease, seed disease]
cos_full <- function(m) {
  m[is.na(m)] <- 0
  diag(m) <- 1
  X <- m / pmax(sqrt(rowSums(m^2)), 1e-300)
  tcrossprod(X)
}

#### Evaluation setup ####
tags <- sub("\\.[^.]*$", "", basename(files))
NET <- list()
set.seed(20251203)
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  a <- toupper(as.character(cm[[1]]))
  b <- toupper(as.character(cm[[2]]))
  U <- sort(intersect(mult_dis, unique(c(a, b))))
  nU <- length(U)
  ij <- which(upper.tri(matrix(0, nU, nU)), arr.ind = TRUE)
  ia <- match(a, U)
  ib <- match(b, U)
  ok <- !is.na(ia) & !is.na(ib) & ia != ib
  ek <- unique((pmin(ia, ib)[ok] - 1) * nU + pmax(ia, ib)[ok])
  y <- as.integer(((ij[, 1] - 1) * nU + ij[, 2]) %in% ek)
  NET[[tags[k]]] <- list(U = U, iU = match(U, dis), ij = ij, y = y, rnd = runif(nrow(ij)), nU = nU)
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
eval_all <- function(Sim) do.call(rbind, lapply(tags, function(tg) {
  nt <- NET[[tg]]
  Ss <- Sim[nt$iU, nt$iU]
  data.table(network = tg, t(metrics(Ss[cbind(nt$ij[, 1], nt$ij[, 2])], nt$y, nt$rnd)))
}))
auroc_row <- function(s, y) {
  np <- as.numeric(sum(y))
  nn <- as.numeric(length(y)) - np
  if (np == 0 || nn == 0) return(NA_real_)
  r <- rank(s)
  (sum(r[y == 1]) - np * (np + 1) / 2) / (np * nn)
}
per_disease <- function(Sim, tg) {
  nt <- NET[[tg]]
  Ss <- Sim[nt$iU, nt$iU]
  Y <- matrix(0L, nt$nU, nt$nU)
  Y[cbind(nt$ij[, 1], nt$ij[, 2])] <- nt$y
  Y <- Y + t(Y)
  rbindlist(lapply(intersect(ndd, nt$U), function(d) {
    i <- match(d, nt$U)
    data.table(network = tg, disease = d, AUROC = auroc_row(Ss[i, -i], Y[i, -i]), n_comorbid = sum(Y[i, ]))
  }))
}

#### Observed variants ####
variants <- list(M = c(delta, 0), I = c(0, delta), MI = c(delta / 2, delta / 2))
OBS <- list()
SIM <- list()
t0 <- Sys.time()
for (v in names(variants)) {
  P <- make_P(A_int_obs, variants[[v]][1], variants[[v]][2])
  D <- rwr(P)
  SIM[[v]] <- cos_full(D)
  OBS[[v]] <- eval_all(SIM[[v]])[, variant := v]
  log_cat("variant %s done (%.1f min)\n", v, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
obs <- rbindlist(OBS)
## sanity: M against the RWRtoolkit multiplex
ff <- paste0("MultiplexAnalysis/Multiplex_", name_map[[ml]], "_diffusion_profile_matrix.Rdata")
if (file.exists(ff)) {
  e <- new.env()
  load(ff, envir = e)
  rd <- rownames(e$matriz)
  cm <- intersect(rd, dis)
  S_ref <- cos_full(e$matriz[cm, cm])
  iu <- upper.tri(S_ref)
  S_m <- SIM$M[match(cm, dis), match(cm, dis)]
  log_cat(
    "\nsanity check, %d diseases: Spearman (pair cosines) variant M here vs RWRtoolkit multiplex = %.3f; variant MI vs RWRtoolkit = %.3f; I vs RWRtoolkit = %.3f\n",
    length(cm),
    cor(S_m[iu], S_ref[iu], method = "spearman"),
    cor(SIM$MI[match(cm, dis), match(cm, dis)][iu], S_ref[iu], method = "spearman"),
    cor(SIM$I[match(cm, dis), match(cm, dis)][iu], S_ref[iu], method = "spearman")
  )
}
pdis <- rbindlist(lapply(
  tags,
  function(tg) rbindlist(lapply(names(SIM), function(v) per_disease(SIM[[v]], tg)[, variant := v]))
))
fwrite(dcast(pdis, network + disease + n_comorbid ~ variant, value.var = "AUROC"),
  paste0(out_dir, "per_disease_auroc.txt"),
  sep = "\t"
)
## focus disease: percentile of each NDD among all diseases, per variant
fi <- match(focus, dis)
if (!is.na(fi)) {
  fp <- rbindlist(lapply(names(SIM), function(v) {
    s <- SIM[[v]][fi, ]
    s[fi] <- NA
    data.table(
      variant = v, target = intersect(ndd, dis), cos = s[match(intersect(ndd, dis), dis)],
      pct = sapply(intersect(ndd, dis), function(t) mean(s > s[match(t, dis)], na.rm = TRUE))
    )
  }))
  fwrite(fp, paste0(out_dir, "focus_pairs.txt"), sep = "\t")
  log_cat("\nfocus %s: percentile of each NDD among all diseases (0.01 = top 1%%)\n", focus)
  log_print(dcast(fp, target ~ variant, value.var = "pct"))
}
log_cat("\n################ observed ################\n")
log_print(obs[, .(network, variant,
  AUROC = round(AUROC, 4), AUPRC_over_base = round(AUPRC_over_base, 3),
  P1pct = round(P1pct, 4), Rprec = round(Rprec, 4)
)][order(network, variant)])

#### Null: shuffled interlayers (resumable) ####
nf <- paste0(out_dir, "nulls.rds")
NUL <- if (file.exists(nf)) readRDS(nf) else list()
log_cat("\nnull: %d shuffled-interlayer replicates (%d already done)\n", n_perm, length(NUL))
t0 <- Sys.time()
for (r in seq_len(n_perm)) {
  if (r <= length(NUL)) next
  set.seed(1000 + r)
  Ai <- inter_adj(TRUE)
  res <- list()
  for (v in c("I", "MI")) {
    D <- rwr(make_P(Ai, variants[[v]][1], variants[[v]][2]))
    res[[v]] <- eval_all(cos_full(D))[, variant := v]
  }
  NUL[[r]] <- rbindlist(res)[, rep := r]
  saveRDS(NUL, nf)
  if (r %% 5 == 0) log_cat(
    "  replicate %d / %d (%.1f min)\n", r, n_perm,
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  )
}
nul <- rbindlist(NUL)
mets <- c("AUROC", "AUPRC_over_base", "P1pct", "Rprec")
tab <- rbindlist(lapply(tags, function(tg) rbindlist(lapply(
  c("I", "MI"),
  function(v) rbindlist(lapply(mets, function(m) {
    o <- obs[network == tg & variant == v][[m]]
    nl <- nul[network == tg & variant == v][[m]]
    oM <- obs[network == tg & variant == "M"][[m]]
    data.table(
      network = tg, variant = v, metric = m, observed = o, M = oM, null_mean = mean(nl), null_sd = sd(nl),
      p_vs_null = (1 + sum(nl >= o)) / (1 + length(nl)),
      gain_over_M = o - oM, null_gain_mean = mean(nl - oM), p_gain = (1 + sum((nl - oM) >= (o - oM))) /
        (1 + length(nl)), n_null = length(nl)
    )
  }))
))))
num <- setdiff(names(tab), c("network", "variant", "metric", "n_null"))
tab[, (num) := lapply(.SD, signif, 4), .SDcols = num]
fwrite(tab, paste0(out_dir, "metrics.txt"), sep = "\t")
log_cat("\n################ variants vs shuffled interlayers ################\n")
log_cat("I = layers connected only through the interlayer edges; MI = identity coupling + interlayer edges; M = identity coupling only (classical multiplex).\n")
log_cat("p_vs_null: observed vs shuffled interlayers (degree preserved); gain_over_M = variant minus M; p_gain: is that gain larger than with shuffled interlayers?\n")
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(tab[network == tg])
}
log_cat("\nOutputs in %s\n", out_dir)
