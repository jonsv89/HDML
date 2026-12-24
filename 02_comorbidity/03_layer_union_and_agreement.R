## What does integrating the layers add?
##
## A. Comorbid pairs recovered by the union of layers, adding one layer at a time, against rewired layers.
## B. Pairs by number of layers that join them (0, 1, 2, 3+).
## C. The same coverage by number of PubMed articles that mention both diseases.
## D. Genetic support by number of layers (if the pair table of the genetic analysis is given).
##
## Usage: Rscript 03_layer_union_and_agreement.R chembl_noleak <dk>,<cat>,<austria> [pairs.txt]
## Options: HDML_NULL (1000), HDML_BOOT (1000), HDML_CORES, HDML_Q (0.001), HDML_OMICS, HDML_PMIDS, HDML_OUT
## Output: MultiplexAnalysis/Integration70/

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
  library(parallel)
  library(Matrix)
})
options(width = 220, datatable.print.class = FALSE, datatable.print.nrows = 2000, warn = 1)
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in%
  c(2, 3)) stop("Usage: Rscript 03_layer_union_and_agreement.R <ml> <dk>,<cat>,<austria> [<pairs.txt>]")
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
if (length(files) != 3) stop("give three comorbidity files: Denmark, Catalonia, Austria")
NNULL <- as.integer(Sys.getenv("HDML_NULL", "1000"))
NBOOT <- as.integer(Sys.getenv("HDML_BOOT", "1000"))
CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, detectCores() - 1)))
Q <- as.numeric(Sys.getenv("HDML_Q", "0.001"))
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
PMIDS <- Sys.getenv("HDML_PMIDS", "Data/Symptoms_MK_31032025/ICD10_PMIDs.txt")
out <- Sys.getenv("HDML_OUT", "MultiplexAnalysis/Integration70")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
report <- file.path(out, "report.txt")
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
t0 <- Sys.time()
RNGkind("L'Ecuyer-CMRG")
set.seed(1)
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
isclean <- function(a, b) !(substr(a, 1, 1) == substr(b, 1, 1) & !is.na(tn(a)) & tn(a) == tn(b)) &
  substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"

#### Comorbidity networks (as in the other comorbidity scripts) ####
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
  list(k = unique(pk(a[keep], b[keep])), universe = unique(c(a, b)))
}
EPI <- lapply(files, read_como)

#### Layers ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
LE <- list()
for (i in seq_len(nrow(lt))) {
  l <- lt[[2]][i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  setnames(e, c("a", "b"))
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
  e <- unique(e[, .(a = pmin(a, b), b = pmax(a, b))])
  LE[[l]] <- e[isclean(a, b)]
}
# order of addition; miRNA last (dense)
ORD <- c("symptom", "drugs", "gene", "microbiome", "metabolome", "transcriptome", "methylome", "miRNA")
ORD <- c(intersect(ORD, names(LE)), setdiff(names(LE), ORD))
LE <- LE[ORD]
L <- length(LE)
log_cat(
  "layers, in order of addition: %s\n",
  paste(sprintf("%s (%d)", ORD, sapply(LE, nrow)), collapse = ", ")
)
NODES <- sort(unique(c(unlist(lapply(LE, function(e) c(e$a, e$b))), unlist(lapply(EPI, `[[`, "universe")))))
NN <- length(NODES)
pid <- function(i, j) (pmin(i, j) - 1) * NN + pmax(i, j)
EI <- lapply(LE, function(e) pid(match(e$a, NODES), match(e$b, NODES)))

#### Literature ####
LIT <- file.exists(PMIDS)
if (LIT) {
  d <- fread(PMIDS, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE, quote = "")
  if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
  setnames(d, 1:2, c("icd", "pmid"))
  d <- d[!is.na(pmid) & nzchar(pmid)]
  if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = icd]
  d[, `:=`(icd = toupper(icd), pmid = gsub("[^0-9]", "", pmid))]
  d <- unique(d[nzchar(pmid) & icd %in% NODES])
  ic <- sort(unique(d$icd))
  pm <- unique(d$pmid)
  X <- sparseMatrix(i = match(d$icd, ic), j = match(d$pmid, pm), x = 1, dims = c(length(ic), length(pm)))
  CO <- tcrossprod(X)
  NAR <- setNames(diag(CO), ic)
  add_lit <- function(W) {
    ia <- match(W$a, ic)
    ib <- match(W$b, ic)
    ok <- !is.na(ia) & !is.na(ib)
    W[, `:=`(art_ab = NA_real_, art_a = NA_real_, art_b = NA_real_)]
    W[ok, `:=`(art_ab = CO[cbind(ia[ok], ib[ok])], art_a = NAR[ia[ok]], art_b = NAR[ib[ok]])]
    W
  }
} else log_cat("no %s: literature analyses skipped\n", PMIDS)

#### Membership of the pairs of W in each layer (observed or rewired) ####
member <- function(pos, n, keys) vapply(keys, function(k) {
  r <- pos[k]
  v <- logical(n)
  v[r[r > 0]] <- TRUE
  v
}, logical(n))
any_of <- function(M, j) if (length(j) == 1) M[, j] else rowSums(M[, j, drop = FALSE]) > 0
UNI <- c(
  setNames(lapply(seq_len(L), seq_len), c(ORD[1], paste("+", ORD[-1]))),
  list("all layers but symptoms" = which(ORD != "symptom"), "all layers but miRNA" = which(ORD != "miRNA"))
)

stats_one <- function(M, U) {
  S <- U$S
  K <- ncol(S)
  cov <- unlist(lapply(UNI, function(j) {
    u <- any_of(M, j)
    c(colSums(S & u), total = sum(u))
  }))
  gain <- unlist(lapply(2:L, function(k) colSums(S & (M[, k] & !U$prev[, k]))))
  nl <- rowSums(M)
  nl[nl > 3] <- 3
  bins <- unlist(lapply(0:3, function(v) {
    u <- nl == v
    c(colSums(S & u), total = sum(u))
  }))
  st <- if (is.null(U$STR)) numeric(0) else unlist(lapply(list(
    M[, match("symptom", ORD)],
    any_of(M, seq_len(L))
  ), function(u) as.vector(crossprod(U$STR * 1, S & u))))
  c(cov, gain, bins, st)
}

rewired_stats <- function(U, nrep) {
  G <- lapply(LE, function(e) {
    g <- graph_from_data_frame(e, directed = FALSE)
    rewire(g, with = keeping_degseq(loops = FALSE, niter = 10 * ecount(g)))
  })
  lab <- lapply(G, function(g) match(V(g)$name, NODES))
  res <- vector("list", nrep)
  for (r in seq_len(nrep)) {
    keys <- vector("list", L)
    for (k in seq_len(L)) {
      G[[k]] <- rewire(G[[k]], with = keeping_degseq(loops = FALSE, niter = 2 * ecount(G[[k]])))
      el <- as_edgelist(G[[k]], names = FALSE)
      keys[[k]] <- pid(lab[[k]][el[, 1]], lab[[k]][el[, 2]])
    }
    res[[r]] <- stats_one(member(U$pos, U$n, keys), U)
  }
  do.call(rbind, res)
}

universe_run <- function(label, U0, sets_fun, drop = character(0)) {
  U0 <- sort(U0[!substr(U0, 1, 1) %in% drop])
  cb <- t(combn(U0, 2))
  cb <- cb[isclean(cb[, 1], cb[, 2]), ]
  W <- data.table(a = cb[, 1], b = cb[, 2])
  W[, key := paste(a, b)]
  W[, `:=`(D = key %in% EPI[[1]]$k, C = key %in% EPI[[2]]$k, A = key %in% EPI[[3]]$k)]
  S <- sets_fun(W)
  n <- nrow(W)
  log_cat(
    "\n\n################################ %s: %d diagnoses, %d clean pairs ################################\n",
    label, length(U0), n
  )
  log_cat("pairs per set: %s\n", paste(sprintf("%s %d", colnames(S), colSums(S)), collapse = "; "))
  wk <- pid(match(W$a, NODES), match(W$b, NODES))
  pos <- integer(NN * NN)
  pos[wk] <- seq_len(n)
  M <- member(pos, n, EI)
  prev <- matrix(FALSE, n, L)
  acc <- M[, 1]
  for (k in 2:L) {
    prev[, k] <- acc
    acc <- acc | M[, k]
  }
  STR <- NULL
  if (LIT) {
    W <- add_lit(W)
    STR <- cbind(
      "no joint article" = W$art_ab %in% 0, "1-9 joint articles" = !is.na(W$art_ab) & W$art_ab >= 1 &
        W$art_ab < 10,
      "10 or more" = !is.na(W$art_ab) & W$art_ab >= 10
    )
  }
  U <- list(S = S, pos = pos, n = n, prev = prev, STR = STR)
  obs <- stats_one(M, U)
  chunk <- as.vector(table(cut(seq_len(NNULL), CORES, labels = FALSE)))
  NUL <- do.call(rbind, mclapply(chunk, function(m) rewired_stats(U, m),
    mc.cores = CORES,
    mc.set.seed = TRUE
  ))
  mu <- colMeans(NUL)
  p <- (1 + colSums(NUL >= rep(obs, each = nrow(NUL)))) / (1 + nrow(NUL))
  sdv <- apply(NUL, 2, sd)
  ## unpack in the order of stats_one
  sn <- colnames(S)
  K <- length(sn)
  i <- 0
  take <- function(m) {
    v <- i + seq_len(m)
    i <<- i + m
    v
  }
  log_cat("\n## A. union of layers: pairs recovered (share of the set), fold over rewired union [z, p]; 'precision' = share of the union's clean edges that are in the set\n")
  A <- rbindlist(lapply(names(UNI), function(u) {
    v <- take(K + 1)
    tot <- obs[v[K + 1]]
    data.table(
      union = u, set = sn, recovered = obs[v[1:K]], share = obs[v[1:K]] / colSums(S), expected = mu[v[1:K]],
      fold = obs[v[1:K]] / mu[v[1:K]],
      z = (obs[v[1:K]] - mu[v[1:K]]) / sdv[v[1:K]], p = p[v[1:K]], precision = obs[v[1:K]] / tot,
      union_edges = tot
    )
  }))
  G <- rbindlist(lapply(2:L, function(k) {
    v <- take(K)
    data.table(
      added = ORD[k], set = sn, new_pairs = obs[v], expected = mu[v], fold = obs[v] / mu[v],
      p = p[v]
    )
  }))
  B <- rbindlist(lapply(0:3, function(x) {
    v <- take(K + 1)
    data.table(
      layers = c("0", "1", "2", "3+")[x + 1], set = sn, pairs = obs[v[1:K]], expected = mu[v[1:K]],
      fold = obs[v[1:K]] / mu[v[1:K]], p_more = p[v[1:K]], share_of_pairs_with_n_layers = obs[v[1:K]] /
        obs[v[K + 1]], n_pairs_with_n_layers = obs[v[K + 1]]
    )
  }))
  fm <- function(d) {
    x <- copy(d)
    for (j in names(x)) if (is.double(x[[j]])) set(x, j = j, value = signif(x[[j]], 3))
    x
  }
  for (s in sn) {
    log_cat("\n-- %s\n", s)
    log_print(fm(A[set == s, !"set"]))
  }
  log_cat("\n## gain: new pairs added by each layer on top of the previous ones, against that layer rewired\n")
  for (s in sn) {
    log_cat("\n-- %s\n", s)
    log_print(fm(G[set == s, !"set"]))
  }
  log_cat("\n## B. pairs by number of supporting layers\n")
  for (s in sn) {
    log_cat("\n-- %s\n", s)
    log_print(fm(B[set == s, !"set"]))
  }
  fwrite(A, file.path(out, paste0("A_union_", label, ".txt")), sep = "\t")
  fwrite(G, file.path(out, paste0("A_gain_", label, ".txt")), sep = "\t")
  fwrite(B, file.path(out, paste0("B_nlayers_", label, ".txt")), sep = "\t")
  if (!is.null(STR)) {
    C <- rbindlist(lapply(
      c("symptoms alone", "all layers"),
      function(u) rbindlist(lapply(seq_len(K), function(s) {
        v <- take(ncol(STR))
        data.table(
          union = u, set = sn[s], stratum = colnames(STR), pairs_in_set = colSums(STR & S[, s]),
          recovered = obs[v], expected = mu[v], fold = obs[v] / mu[v], p = p[v]
        )
      }))
    ))
    C[, share := recovered / pairs_in_set]
    setorder(C, set, stratum, -union)
    log_cat("\n## C. coverage by joint PubMed articles of the two diseases\n")
    log_print(fm(C))
    fwrite(C, file.path(out, paste0("C_literature_", label, ".txt")), sep = "\t")
  }
  log_cat("done %s (%.1f min)\n", label, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

universe_run("DK_CAT", intersect(EPI[[1]]$universe, EPI[[2]]$universe), function(W)
  cbind(
    "Replicated DK and CAT" = W$D & W$C, "Danish only" = W$D & !W$C, "Catalan only" = W$C & !W$D,
    "Not comorbid" = !W$D & !W$C
  ))
universe_run("three_populations", Reduce(intersect, lapply(EPI, `[[`, "universe")), function(W) {
  n <- W$D + W$C + W$A
  cbind("Comorbid in 3" = n == 3, "Comorbid in 2" = n == 2, "Comorbid in 1" = n == 1, "Not comorbid" = n == 0)
},
drop = c("O", "P", "S", "T", "V", "W", "X", "Y", "Z")
)

#### D. genetic support and replication by number of supporting layers ####
if (length(args) == 3) {
  P <- fread(args[3])
  P <- P[isclean(a, b)]
  n <- nrow(P)
  wk <- pid(match(P$a, NODES), match(P$b, NODES))
  stopifnot(!anyNA(wk))
  pos <- integer(NN * NN)
  pos[wk] <- seq_len(n)
  M <- member(pos, n, EI)
  P[, nl := rowSums(M)][, nl3 := factor(pmin(nl, 3), 0:3, c("0", "1", "2", "3+"))]
  P[, npop := D + C + A]
  deg <- table(unlist(lapply(LE, function(e) c(e$a, e$b))))
  g0 <- function(x) {
    v <- as.numeric(deg[x])
    v[is.na(v)] <- 0
    v
  }
  P[, `:=`(ldeg_a = log1p(g0(a)), ldeg_b = log1p(g0(b)))]
  lit <- ""
  if (LIT) {
    P <- add_lit(P)
    lit <- " + log1p(art_ab) + I(log1p(art_a) + log1p(art_b))"
  }
  codes <- sort(unique(c(P$a, P$b)))
  ia <- match(P$a, codes)
  ib <- match(P$b, codes)
  log_cat(
    "\n\n################################ D. diagnoses with a genetic estimate: %d pairs, %d diagnoses ################################\n",
    n, length(codes)
  )
  ## OR per additional supporting layer: model CI and bootstrap of diseases
  orr <- function(d, form, i, j) {
    d <- copy(d)
    d[, `:=`(i_ = i, j_ = j)]
    ok <- complete.cases(d[, intersect(all.vars(form), names(d)), with = FALSE])
    d <- d[ok]
    f <- function(w) {
      k <- w > 0
      X <- model.matrix(form, d[k])
      fit <- suppressWarnings(glm.fit(X, as.numeric(d$y[k]), weights = w[k], family = quasibinomial()))
      fit$coefficients[["nl"]]
    }
    est <- suppressWarnings(glm(form, binomial, d))
    cf <- coef(summary(est))["nl", ]
    bt <- unlist(mclapply(seq_len(NBOOT), function(r) {
      m <- tabulate(sample.int(length(codes), replace = TRUE), length(codes))
      tryCatch(f(m[d$i_] * m[d$j_]), error = function(e) NA_real_)
    }, mc.cores = CORES))
    q <- quantile(bt, c(0.025, 0.975), na.rm = TRUE)
    sprintf(
      "%.2f [model %.2f-%.2f] [bootstrap %.2f-%.2f] n=%d", exp(cf[1]), exp(cf[1] - 1.96 * cf[2]),
      exp(cf[1] + 1.96 * cf[2]), exp(q[1]), exp(q[2]), nrow(d)
    )
  }
  log_cat("\n## replication (comorbid in 2 or 3 populations) among comorbid pairs, OR per additional supporting layer\n")
  R <- copy(P)
  R[, y := npop >= 2]
  cm <- P$npop >= 1
  log_cat(
    "  adjusted for layer degrees:              %s\n",
    orr(R[cm], y ~ nl + ldeg_a + ldeg_b, ia[cm], ib[cm])
  )
  if (LIT) log_cat(
    "  adjusted for layer degrees + literature: %s\n",
    orr(R[cm], as.formula(paste("y ~ nl + ldeg_a + ldeg_b", lit)), ia[cm], ib[cm])
  )
  for (s in intersect(c("finngen", "ukb"), sub("^rg_", "", grep("^rg_", names(P), value = TRUE)))) {
    rg <- P[[paste0("rg_", s)]]
    se <- P[[paste0("se_", s)]]
    tst <- is.finite(rg) & is.finite(se) & se > 0
    qv <- rep(NA_real_, n)
    qv[tst] <- p.adjust(2 * pnorm(-abs(rg[tst] / se[tst])), "BH")
    G <- copy(P)
    G[, `:=`(y = tst & rg > 0 & !is.na(qv) & qv <= Q, lse = log(se))]
    gd <- table(c(G$a[G$y], G$b[G$y]))
    h <- function(x) {
      v <- as.numeric(gd[x])
      v[is.na(v)] <- 0
      log1p(v)
    }
    G[, `:=`(gd_a = h(a), gd_b = h(b))]
    log_cat(
      "\n## genetic edge (%s, rg > 0, q <= %g) by number of supporting layers: share of tested pairs\n",
      s, Q
    )
    x <- G[tst]
    x[, group := fifelse(npop >= 2, "comorbid in 2+", fifelse(npop == 1, "comorbid in 1", "not comorbid"))]
    log_print(rbind(
      x[, .(group = "all pairs", pairs = .N, genetic = sum(y), share = round(mean(y), 3)),
        by = nl3
      ],
      x[, .(pairs = .N, genetic = sum(y), share = round(mean(y), 3)), by = .(group, nl3)],
      use.names = TRUE
    )[order(group, nl3)])
    for (gr in c("all pairs", "comorbid in 2+")) {
      k <- tst & (gr == "all pairs" | G$npop >= 2)
      if (sum(G$y[k]) < 10) next
      base <- "y ~ nl + ldeg_a + ldeg_b + gd_a + gd_b + lse"
      log_cat("  OR per additional supporting layer, %s: %s\n", gr, orr(G[k], as.formula(base), ia[k], ib[k]))
      if (LIT) log_cat(
        "  ... + literature:                   %s\n",
        orr(G[k], as.formula(paste(base, lit)), ia[k], ib[k])
      )
    }
  }
}
log_cat("\nOutputs in %s (%.1f min)\n", out, as.numeric(difftime(Sys.time(), t0, units = "mins")))
