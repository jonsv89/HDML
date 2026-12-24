## Supervised models on the per-layer scores (gradient boosting, or logistic regression).
##
## Tested on diseases not used for training and across cohorts.
##
## Usage: Rscript 04_supervised_models.R <ml> <comorbidity_files> [sims_dir] [n_rep=20] [test_frac=0.3] [threads=8]
## Options: HDML_CLEAN, HDML_CROSS_CHAPTER, HDML_OMICS, HDML_OUT_TAG
## Output: MultiplexAnalysis/Supervised_<ml>[_<tag>]/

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
n_rep <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 20L
tfrac <- if (length(args) >= 5 && nzchar(args[5])) as.numeric(args[5]) else 0.3
nth <- if (length(args) >= 6 && nzchar(args[6])) as.integer(args[6]) else 8L
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
cross <- Sys.getenv("HDML_CROSS_CHAPTER", "0") == "1"
out_dir <- paste0("MultiplexAnalysis/Supervised_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
have_xgb <- requireNamespace("xgboost", quietly = TRUE)
log_cat("model: %s\n", if (have_xgb) paste(
  "xgboost",
  as.character(packageVersion("xgboost"))
) else "logistic regression (xgboost not installed)")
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

sm <- readRDS(paste0(sims_dir, "sims.rds"))
common <- sm$common
nC <- length(common)
log_cat(
  "%d diseases (universe of %s); HDML variants: %s%s\n", nC, sims_dir,
  paste(names(sm$SIMS), collapse = ", "), if (cross) "; cross-chapter pairs only" else ""
)
pr <- which(upper.tri(matrix(0, nC, nC)), arr.ind = TRUE)
pi_ <- pr[, 1]
pj_ <- pr[, 2]
nP <- length(pi_)
getv <- function(S) S[cbind(pi_, pj_)]

#### Features ####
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
  X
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
F <- list()
fus <- list()
degs <- matrix(0, nC, 0)
for (lay in names(lay_file)) {
  X <- tryCatch(read_layer(lay), error = function(e) {
    log_cat("layer %s: ERROR (%s)\n", lay, conditionMessage(e))
    NULL
  })
  if (is.null(X)) next
  X@x[] <- 1
  nv <- Matrix::rowSums(X)
  df <- Matrix::colSums(X)
  N <- sum(nv > 0)
  sh <- as.matrix(Matrix::tcrossprod(X))
  wc <- rowcos(X %*% Diagonal(x = log((N + 1) / (df + 1))))
  F[[paste0("layer_", lay, "_idfcos")]] <- getv(wc)
  F[[paste0("layer_", lay, "_logshared")]] <- log1p(getv(sh))
  fus[[lay]] <- rank_pct(wc)
  degs <- cbind(degs, log1p(nv))
  log_cat("layer %-13s %d diseases annotated\n", lay, sum(nv > 0))
}
for (v in names(sm$SIMS)) F[[paste0("hdml_", gsub("[^A-Za-z0-9]+", "_", v))]] <- getv(sm$SIMS[[v]])
tot <- rowSums(degs)
F[["degree_sum"]] <- tot[pi_] + tot[pj_]
F[["degree_absdiff"]] <- abs(tot[pi_] - tot[pj_])
FUS <- getv(Reduce(`+`, fus) / length(fus))
Fm <- as.matrix(as.data.table(F))
fam <- ifelse(grepl("^layer_", colnames(Fm)), "layers",
  ifelse(grepl("^hdml_", colnames(Fm)), "hdml", "degree")
)
cols_of <- list(
  degree = which(fam == "degree"), layers_deg = which(fam %in% c("layers", "degree")),
  hdml_deg = which(fam %in% c("hdml", "degree")), all = seq_len(ncol(Fm))
)
fixed <- list()
hn <- grep("^hdml_all$", colnames(Fm), value = TRUE)
if (length(hn)) fixed[["HDML cosine (all layers)"]] <- Fm[, hn]
fixed[["naive fusion (mean rank of layers)"]] <- FUS
for (nm in c("layer_symptom_logshared", "layer_drugs_logshared", "layer_gene_idfcos")) if (nm %in%
  colnames(Fm)) fixed[[sub("layer_", "", nm)]] <- Fm[, nm]
names(fixed) <- sub(
  "^symptom_logshared$", "symptom overlap",
  sub("^drugs_logshared$", "drug overlap", sub("^gene_idfcos$", "gene idf-cosine", names(fixed)))
)
log_cat(
  "%d pairs, %d features (layers %d, hdml %d, degree %d)\n", nP, ncol(Fm), sum(fam == "layers"),
  sum(fam == "hdml"), sum(fam == "degree")
)

#### Networks over the pair index ####
tags <- sub("\\.[^.]*$", "", basename(files))
NET <- list()
set.seed(20251205)
rnd <- runif(nP)
chp <- chap(common)
crossm <- chp[pi_] != chp[pj_]
# 1 = clean pairs only (no same ICD-10 block, no R code), for training and testing
CLEAN <- Sys.getenv("HDML_CLEAN", "0") == "1"
clean_keep <- function(x1, x2) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(x1, 1, 1)
  l2 <- substr(x2, 1, 1)
  !(l1 == l2 & tn(x1) == tn(x2)) & l1 != "R" & l2 != "R"
}
cleanm <- clean_keep(common[pi_], common[pj_])
if (CLEAN) log_cat("HDML_CLEAN=1: clean pairs only (%d of %d pairs kept)\n", sum(cleanm, na.rm = TRUE), nP)
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  a <- toupper(as.character(cm[[1]]))
  b <- toupper(as.character(cm[[2]]))
  U <- intersect(common, unique(c(a, b)))
  inU <- common %in% U
  ia <- match(a, common)
  ib <- match(b, common)
  ok <- !is.na(ia) & !is.na(ib) & ia != ib
  ek <- unique((pmin(ia, ib)[ok] - 1) * nC + pmax(ia, ib)[ok])
  y <- as.integer(((pi_ - 1) * nC + pj_) %in% ek)
  mask <- inU[pi_] & inU[pj_]
  if (cross) mask <- mask & crossm
  if (CLEAN) mask <- mask & cleanm
  NET[[tags[k]]] <- list(y = y, mask = mask, inU = inU)
  log_cat(
    "network %s: %d diseases, %d pairs evaluated, %d comorbid (%.2f%%)\n", tags[k], length(U),
    sum(mask), sum(y[mask]), 100 * mean(y[mask])
  )
}
metrics <- function(s, y, r) {
  o <- order(-s, r, method = "radix")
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

#### Models ####
fit_predict <- function(tr, te, cols, y) {
  Xtr <- Fm[tr, cols, drop = FALSE]
  Xte <- Fm[te, cols, drop = FALSE]
  if (have_xgb) {
    r <- tryCatch(
      {
        m <- xgboost::xgb.train(
          params = list(
            objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8,
            colsample_bytree = 0.8, min_child_weight = 10, nthread = nth
          ),
          data = xgboost::xgb.DMatrix(Xtr, label = y[tr]), nrounds = 300, verbose = 0
        )
        list(p = predict(m, xgboost::xgb.DMatrix(Xte)), m = m)
      },
      error = function(e) {
        if (!exists("xgb_err_logged", inherits = TRUE)) {
          log_cat("WARNING: xgboost failed (%s); using logistic regression instead\n", conditionMessage(e))
          xgb_err_logged <<- TRUE
        }
        NULL
      }
    )
    if (!is.null(r)) return(r)
  }
  mu <- colMeans(Xtr)
  sdv <- apply(Xtr, 2, sd)
  sdv[sdv == 0] <- 1
  Z <- function(X) sweep(sweep(X, 2, mu), 2, sdv, "/")
  d <- as.data.frame(Z(Xtr))
  d$y <- y[tr]
  m <- suppressWarnings(glm(y ~ ., data = d, family = binomial()))
  list(p = {
    p <- as.numeric(predict(m, newdata = as.data.frame(Z(Xte)), type = "response"))
    p[!is.finite(p)] <- 0.5
    p
  }, m = NULL)
}
MODELS <- c(
  "supervised: degree only" = "degree", "supervised: layer overlaps + degree" = "layers_deg",
  "supervised: HDML similarities + degree" = "hdml_deg", "supervised: layers + HDML + degree" = "all"
)
eval_set <- function(tr, te, y) {
  out <- list()
  for (nm in names(MODELS)) {
    p <- fit_predict(tr, te, cols_of[[MODELS[[nm]]]], y)$p
    out[[nm]] <- metrics(p, y[te], rnd[te])
  }
  for (nm in names(fixed)) out[[nm]] <- metrics(fixed[[nm]][te], y[te], rnd[te])
  rbindlist(lapply(names(out), function(nm) data.table(method = nm, t(out[[nm]]))))
}

#### (1) disease-disjoint splits within each network ####
W <- list()
t0 <- Sys.time()
for (tg in tags) {
  nt <- NET[[tg]]
  Ud <- which(nt$inU)
  for (r in seq_len(n_rep)) {
    set.seed(5000 + r)
    Te <- sample(Ud, round(tfrac * length(Ud)))
    isT <- rep(FALSE, nC)
    isT[Te] <- TRUE
    isTr <- nt$inU & !isT
    tr <- which(nt$mask & isTr[pi_] & isTr[pj_])
    te <- which(nt$mask & isT[pi_] & isT[pj_])
    if (length(tr) < 200 || length(te) < 100 || sum(nt$y[te]) < 5 || sum(nt$y[te]) > length(te) - 5) {
      if (r == 1) log_cat(
        "network %s: too few pairs for a split (train %d, test %d, test positives %d), skipped\n",
        tg, length(tr), length(te), sum(nt$y[te])
      )
      next
    }
    W[[length(W) + 1]] <- eval_set(tr, te, nt$y)[
      ,
      `:=`(network = tg, rep = r, n_train = length(tr), n_test = length(te))
    ]
  }
  log_cat(
    "within-network splits done for %s (%.1f min)\n", tg,
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  )
}
if (!length(W)) stop("no network allows a disease-disjoint split")
w <- rbindlist(W)
mets <- c("AUROC", "AUPRC_over_base", "P1pct", "Rprec")
ws <- w[, c(
  lapply(.SD, function(v) signif(mean(v), 4)),
  list(AUROC_sd = signif(sd(AUROC), 3), n_test_pairs = round(mean(n_test)))
),
by = .(network, method),
.SDcols = mets
]
fwrite(ws, paste0(out_dir, "within_network.txt"), sep = "\t")
log_cat(
  "\n################ (1) disease-disjoint splits: train on %.0f%% of the diseases, test on pairs among the others, %d repeats (mean) ################\n",
  100 * (1 - tfrac), n_rep
)
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(ws[network == tg][order(-AUROC)])
}
cmp <- list(
  c("supervised: layers + HDML + degree", "supervised: layer overlaps + degree"),
  c("supervised: layers + HDML + degree", "supervised: HDML similarities + degree"),
  c("supervised: layers + HDML + degree", "naive fusion (mean rank of layers)"),
  c("supervised: layers + HDML + degree", "HDML cosine (all layers)"),
  c("supervised: layer overlaps + degree", "naive fusion (mean rank of layers)"),
  c("supervised: HDML similarities + degree", "HDML cosine (all layers)"),
  c("supervised: layers + HDML + degree", "drug overlap"),
  c("supervised: layers + HDML + degree", "symptom overlap")
)
pd <- rbindlist(lapply(cmp, function(cp) rbindlist(lapply(mets, function(m) {
  x <- dcast(w[method %in% cp], network + rep ~ method, value.var = m)
  if (!all(cp %in% names(x))) return(NULL)
  x[, .(
    metric = m, A = cp[1], B = cp[2], mean_diff = mean(get(cp[1]) - get(cp[2])),
    ci_low = quantile(get(cp[1]) - get(cp[2]), 0.025), ci_high = quantile(get(cp[1]) - get(cp[2]), 0.975),
    frac_A_better = mean(get(cp[1]) > get(cp[2]))
  ), by = network]
}))))
num <- c("mean_diff", "ci_low", "ci_high", "frac_A_better")
pd[, (num) := lapply(.SD, signif, 3), .SDcols = num]
fwrite(pd, paste0(out_dir, "within_network_paired.txt"), sep = "\t")
log_cat("\n################ paired differences over the repeats (A - B; frac_A_better = fraction of repeats in which A is better) ################\n")
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(pd[network == tg & metric %in% c("AUROC", "AUPRC_over_base")][order(metric, A, B)])
}

#### (2) across cohorts ####
X <- list()
for (a in tags) for (b in tags) {
  if (a == b) next
  tr <- which(NET[[a]]$mask)
  te <- which(NET[[b]]$mask)
  if (length(tr) < 200 || length(te) < 100 || sum(NET[[b]]$y[te]) < 5 || sum(NET[[a]]$y[tr]) < 5) {
    log_cat("train %s -> test %s skipped (too few pairs)\n", a, b)
    next
  }
  ytr <- NET[[a]]$y
  yte <- NET[[b]]$y
  yy <- ytr
  out <- list()
  for (nm in names(MODELS)) {
    p <- fit_predict(tr, te, cols_of[[MODELS[[nm]]]], ytr)$p
    out[[nm]] <- metrics(p, yte[te], rnd[te])
  }
  for (nm in names(fixed)) out[[nm]] <- metrics(fixed[[nm]][te], yte[te], rnd[te])
  X[[length(X) + 1]] <- rbindlist(lapply(
    names(out),
    function(nm) data.table(train = a, test = b, method = nm, t(out[[nm]]))
  ))
}
xs <- rbindlist(X)
xs[, (mets) := lapply(.SD, signif, 4), .SDcols = mets]
fwrite(xs, paste0(out_dir, "cross_network.txt"), sep = "\t")
log_cat("\n################ (2) trained on one cohort, tested on another (all pairs of the test network; diseases overlap, labels do not) ################\n")
for (a in tags) for (b in tags) if (a != b) {
  log_cat("#### train %s -> test %s\n", a, b)
  log_print(xs[train == a & test == b][order(-AUROC), .(method, AUROC, AUPRC_over_base, P1pct, Rprec)])
}

#### Importance (SHAP) of the full model on the first network ####
if (have_xgb) {
  tg <- tags[1]
  nt <- NET[[tg]]
  tr <- which(nt$mask)
  fp <- fit_predict(tr, sample(tr, min(20000, length(tr))), cols_of$all, nt$y)
  if (!is.null(fp$m)) {
    smp <- sample(tr, min(20000, length(tr)))
    sh <- predict(fp$m, xgboost::xgb.DMatrix(Fm[smp, cols_of$all, drop = FALSE]), predcontrib = TRUE)
    imp <- data.table(
      feature = colnames(Fm)[cols_of$all],
      mean_abs_shap = colMeans(abs(sh[, seq_along(cols_of$all), drop = FALSE]))
    )[order(-mean_abs_shap)]
    imp[, family := fam[match(feature, colnames(Fm))]]
    imp[, mean_abs_shap := signif(mean_abs_shap, 3)]
    fwrite(imp, paste0(out_dir, "importance.txt"), sep = "\t")
    log_cat(
      "\n################ mean |SHAP| per feature, model with all features trained on %s (contribution to the prediction of a pair, not mediators between diseases) ################\n",
      tg
    )
    log_print(imp)
  }
}
log_cat("\nOutputs in %s\n", out_dir)
