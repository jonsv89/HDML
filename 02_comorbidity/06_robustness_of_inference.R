## Robustness of the gradient of support with the number of populations.
##
## Folds by exact combination of cohorts (degree-preserving rewiring and permutation of disease
## labels), analyses without Catalan-only pairs or without Denmark, odds ratios with model-based,
## dyad-robust and bootstrap intervals, and ICD-10 chapter fixed effects.
##
## Usage: Rscript 06_robustness_of_inference.R <pairs.txt of the genetic analysis> [<ml> <dk>,<cat>,<austria>]
## Options: HDML_Q, HDML_NULL, HDML_BOOT, HDML_CORES, HDML_PAIR_LAYERS, HDML_OUT
## Output: report.txt, fold.txt, models.txt

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
  library(parallel)
})
options(width = 250, datatable.print.class = FALSE, datatable.print.nrows = 2000, warn = 1)
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in%
  c(1, 3)) stop("Usage: Rscript 06_robustness_of_inference.R <pairs.txt> [<ml> <dk>,<cat>,<austria>]")
QS <- as.numeric(strsplit(Sys.getenv("HDML_Q", "0.001,0.05"), ",")[[1]])
NNULL <- as.integer(Sys.getenv("HDML_NULL", "1000"))
NBOOT <- as.integer(Sys.getenv("HDML_BOOT", "1000"))
CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, detectCores() - 1)))
PAIR_LAYERS <- Sys.getenv("HDML_PAIR_LAYERS", "0") == "1"
out <- Sys.getenv("HDML_OUT", "MultiplexAnalysis/Robustness68")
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
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
isclean <- function(a, b) !(substr(a, 1, 1) == substr(b, 1, 1) & !is.na(tn(a)) & tn(a) == tn(b)) &
  substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"
chapter <- function(x) {
  l <- substr(x, 1, 1)
  n <- suppressWarnings(as.integer(substr(x, 2, 3)))
  fifelse(l %in% c("A", "B"), "01", fifelse(l == "C" | (l == "D" & n <= 48), "02", fifelse(
    l == "D", "03",
    fifelse(l == "H" & n <= 59, "07", fifelse(l == "H", "08", fifelse(l %in% c("S", "T"), "19", l)))
  )))
}
t0 <- Sys.time()
set.seed(1)
RNGkind("L'Ecuyer-CMRG")
set.seed(1)

#### Cohort sets (exact combinations and derived ones) ####
make_sets <- function(D, C, A) {
  n <- D + C + A
  list(
    "Not comorbid" = n == 0,
    "Denmark only" = D & !C & !A, "Austria only" = A & !D & !C, "Catalonia only" = C & !D & !A,
    "Denmark + Catalonia" = D & C & !A, "Denmark + Austria" = D & A & !C, "Catalonia + Austria" = C & A & !D,
    "All three" = n == 3,
    "1 cohort" = n == 1, "2 cohorts" = n == 2, "3 cohorts" = n == 3,
    "1 cohort, not Catalonia-only" = n == 1 & !C,
    "AT-CAT: comorbid in both" = C & A, "AT-CAT: Catalonia, not Austria" = C & !A,
    "AT-CAT: Austria, not Catalonia" = A & !C, "AT-CAT: neither" = !C & !A
  )
}

#### Fold over the two nulls ####
fold_one <- function(L) {
  P <- L$P
  nodes <- sort(unique(c(L$edges$a, L$edges$b, L$nodes)))
  N <- length(nodes)
  if (nrow(L$edges) < 10) return(NULL)
  id <- function(i, j) (pmin(i, j) - 1) * N + pmax(i, j)
  sets <- make_sets(P$D, P$C, P$A)
  K <- length(sets)
  ia <- match(P$a, nodes)
  ib <- match(P$b, nodes)
  ok <- !is.na(ia) & !is.na(ib)
  M <- matrix(FALSE, sum(ok), K)
  for (k in seq_len(K)) M[, k] <- sets[[k]][ok] & P$tested[ok]
  pid <- id(ia[ok], ib[ok])
  pos <- integer(N * N)
  pos[pid] <- seq_along(pid)
  count <- function(i, j) {
    r <- pos[id(i, j)]
    r <- r[r > 0]
    if (!length(r)) return(integer(K))
    colSums(M[r, , drop = FALSE])
  }
  ei <- match(L$edges$a, nodes)
  ej <- match(L$edges$b, nodes)
  obs <- count(ei, ej)
  tst <- colSums(M)
  ## (a) degree-preserving rewiring
  gr <- make_graph(as.vector(rbind(ei, ej)), n = N, directed = FALSE)
  ne <- ecount(gr)
  gr <- rewire(gr, with = keeping_degseq(loops = FALSE, niter = 10 * ne))
  R <- matrix(0, NNULL, K)
  for (r in seq_len(NNULL)) {
    gr <- rewire(gr, with = keeping_degseq(loops = FALSE, niter = 2 * ne))
    el <- as_edgelist(gr, names = FALSE)
    R[r, ] <- count(el[, 1], el[, 2])
  }
  ## (b) labels permuted among diseases of similar degree
  dg <- tabulate(c(ei, ej), N)
  bin <- ceiling(rank(dg, ties.method = "random") / N * max(2, round(N / 30)))
  grp <- split(seq_len(N), bin)
  Q <- matrix(0, NNULL, K)
  for (r in seq_len(NNULL)) {
    perm <- seq_len(N)
    for (g in grp) if (length(g) > 1) perm[g] <- g[sample.int(length(g))]
    Q[r, ] <- count(perm[ei], perm[ej])
  }
  pv <- function(Z) (1 + colSums(Z >= rep(obs, each = NNULL))) / (1 + NNULL)
  data.table(
    layer = L$name, set = names(sets), pairs = tst, edges = obs, share = obs / tst,
    fold_rewire = obs / colMeans(R), p_rewire = pv(R), fold_label = obs / colMeans(Q), p_label = pv(Q)
  )
}

#### Logistic / linear models with dyad-robust and bootstrap intervals ####
contrasts_list <- list(
  list(id = "per cohort, all comorbid pairs", sub = function(d) d[n > 0], term = "n"),
  list(id = "per cohort, without Catalonia-only", sub = function(d) d[n > 0 & !(C & n == 1)], term = "n"),
  list(id = "per hospital network (Catalonia not used)", sub = function(d) d[D | A], term = "I(D + A)"),
  list(id = "Austria+Catalonia vs Catalonia not Austria", sub = function(d) d[C == TRUE], term = "A"),
  list(id = "Austria+Catalonia vs Austria not Catalonia", sub = function(d) d[A == TRUE], term = "C"),
  list(id = "Denmark+Catalonia vs Catalonia not Denmark", sub = function(d) d[C == TRUE], term = "D"),
  list(id = "Denmark+Catalonia vs Denmark not Catalonia", sub = function(d) d[D == TRUE], term = "C"),
  list(id = "cohort terms (all clean pairs)", sub = function(d) d, term = c("D", "C", "A"))
)

fit_one <- function(d, form, term, a, b, linear = FALSE, boot = TRUE) {
  X <- model.matrix(as.formula(paste("~", form)), data = d)
  y <- d$yy
  w0 <- if (linear) d$wt else rep(1, nrow(d))
  X <- X[, apply(X, 2, function(v) any(v != v[1])) | colnames(X) == "(Intercept)", drop = FALSE]
  f <- function(X, y, w) if (linear) lm.wfit(
    X, y,
    w
  ) else suppressWarnings(glm.fit(X, y, weights = w, family = binomial()))
  m <- f(X, y, w0)
  beta <- m$coefficients
  keep <- !is.na(beta)
  X <- X[, keep, drop = FALSE]
  beta <- beta[keep]
  if (linear) {
    res <- y - drop(X %*% beta)
    U <- X * (w0 * res)
    H <- crossprod(X * sqrt(w0))
  } else {
    pr <- plogis(drop(X %*% beta))
    U <- X * (y - pr)
    H <- crossprod(X * sqrt(pr * (1 - pr)))
  }
  Hi <- tryCatch(solve(H), error = function(e) tryCatch(qr.solve(H, tol = 1e-12), error = function(e) NULL))
  if (is.null(Hi)) return(NULL)
  S <- rowsum(rbind(U, U), c(a, b))
  G <- nrow(S)
  V <- Hi %*% (crossprod(S) - crossprod(U)) %*% Hi * G / (G - 1)
  cols <- unlist(lapply(term, function(t) grep(paste0("^", gsub("([()+])", "\\\\\\1", t), "(TRUE)?$"),
    colnames(X),
    value = TRUE
  )))
  if (!length(cols)) return(NULL)
  se_m <- if (linear) rep(NA_real_, length(beta)) else sqrt(pmax(diag(Hi), 0))
  names(se_m) <- names(beta)
  se_d <- sqrt(ifelse(diag(V) > 0, diag(V), NA))
  names(se_d) <- names(beta)
  BT <- NULL
  if (boot && NBOOT > 0) {
    nodes <- sort(unique(c(a, b)))
    ia <- match(a, nodes)
    ib <- match(b, nodes)
    N <- length(nodes)
    BT <- do.call(rbind, mclapply(seq_len(NBOOT), function(r) {
      wn <- tabulate(sample.int(N, N, TRUE), N)
      w <- wn[ia] * wn[ib] * w0
      k <- w > 0
      z <- tryCatch(f(X[k, , drop = FALSE], y[k], w[k])$coefficients, error = function(e) NULL)
      if (is.null(z)) rep(NA_real_, length(cols)) else z[cols]
    }, mc.cores = CORES))
  }
  ev <- y > 0
  rbindlist(lapply(seq_along(cols), function(j) {
    cl <- cols[j]
    tr <- function(v) if (linear) v else exp(v)
    bq <- if (is.null(BT)) c(NA_real_, NA_real_) else quantile(BT[, j], c(0.025, 0.975), na.rm = TRUE)
    bp <- if (is.null(BT)) NA_real_ else {
      z <- BT[, j][is.finite(BT[, j])]
      min(1, 2 * (1 + min(sum(z <= 0), sum(z >= 0))) / (1 + length(z)))
    }
    data.table(
      term = sub("TRUE$", "", cl), estimate = tr(beta[[cl]]), lo_model = tr(beta[[cl]] - 1.96 * se_m[[cl]]),
      hi_model = tr(beta[[cl]] + 1.96 * se_m[[cl]]),
      lo_dyad = tr(beta[[cl]] - 1.96 * se_d[[cl]]), hi_dyad = tr(beta[[cl]] + 1.96 * se_d[[cl]]), p_dyad = 2 *
        pnorm(-abs(beta[[cl]] / se_d[[cl]])),
      lo_boot = tr(bq[[1]]), hi_boot = tr(bq[[2]]), p_boot = bp, n = nrow(X),
      events = if (linear) NA_integer_ else sum(ev), diseases = G
    )
  }))
}

models_one <- function(L, boot) {
  P <- copy(L$P[tested == TRUE])
  if (sum(P$y) < 20) return(NULL)
  P[, `:=`(n = D + C + A, yy = as.numeric(y), chp = pk(chapter(a), chapter(b)))]
  P[, ncp := .N, by = chp]
  P[ncp < 50, chp := "other"]
  base <- paste("log1p(da) + log1p(db)", if ("lse" %in% names(P)) "+ lse" else "")
  adjs <- c(
    "degrees", if (L$lit) c("+ literature", "never co-mentioned", "+ literature + chapters"),
    if (!L$lit) "+ chapters"
  )
  res <- list()
  for (adj in adjs) {
    Pa <- if (grepl(
      "literature",
      adj
    )) P[lit_ok == TRUE] else if (adj == "never co-mentioned") P[lit_ok == TRUE & art_ab == 0] else P
    cov <- paste(
      base, if (grepl(
        "literature",
        adj
      )) "+ log1p(art_ab) + log1p(art_a) + log1p(art_b)" else if (adj == "never co-mentioned") "+ log1p(art_a) + log1p(art_b)" else "",
      if (grepl("chapters", adj)) "+ factor(chp)" else ""
    )
    for (ct in contrasts_list) {
      d <- ct$sub(Pa)
      if (nrow(d) < 50 || sum(d$yy) < 10) next
      r <- tryCatch(fit_one(d, paste(paste(ct$term, collapse = " + "), "+", cov), ct$term, d$a, d$b,
        boot = boot && !grepl("chapters", adj)
      ), error = function(e) {
        log_cat("  [%s | %s | %s] %s\n", L$name, adj, ct$id, conditionMessage(e))
        NULL
      })
      if (!is.null(r)) res[[length(res) + 1]] <- cbind(data.table(
        layer = L$name, contrast = ct$id,
        adjustment = adj, outcome = "edge (OR)"
      ), r)
    }
    if ("rg" %in% names(P) && adj %in%
      c("degrees", "+ literature", "+ literature + chapters")) for (ct in contrasts_list[1:3]) {
      d <- ct$sub(Pa[is.finite(rg)])
      d <- copy(d)
      d[, `:=`(yy = pmin(pmax(rg, -1.5), 1.5), wt = 1 / se^2)]
      r <- tryCatch(fit_one(d, paste(ct$term, "+", sub("\\+ lse", "", cov)), ct$term, d$a, d$b,
        linear = TRUE,
        boot = boot && !grepl("chapters", adj)
      ), error = function(e) NULL)
      if (!is.null(r)) res[[length(res) + 1]] <- cbind(data.table(
        layer = L$name, contrast = ct$id,
        adjustment = adj, outcome = "rg difference"
      ), r)
    }
  }
  rbindlist(res)
}

#### Genetic layers from the pair table of the genetic layer ####
P0 <- fread(args[1])
LAYERS <- list()
srcs <- intersect(c("finngen", "ukb"), sub("^rg_", "", grep("^rg_", names(P0), value = TRUE)))
log_cat(
  "pair table: %s; %d pairs, %d diagnoses; genetic sources: %s\n", args[1], nrow(P0),
  uniqueN(c(P0$a, P0$b)), paste(srcs, collapse = ", ")
)
HL <- "art_ab" %in% names(P0)
for (q in QS) {
  E <- list()
  for (s in srcs) {
    rg <- P0[[paste0("rg_", s)]]
    se <- P0[[paste0("se_", s)]]
    tst <- is.finite(rg) & is.finite(se) & se > 0
    p <- rep(NA_real_, length(rg))
    p[tst] <- 2 * pnorm(-abs(rg[tst] / se[tst]))
    qv <- rep(NA_real_, length(rg))
    qv[tst] <- p.adjust(p[tst], "BH")
    E[[s]] <- list(y = tst & rg > 0 & qv <= q & !is.na(qv), t = tst, rg = rg, se = se)
  }
  if (length(E) == 2) E[["replicated"]] <- list(
    y = E[[1]]$y & E[[2]]$y, t = E[[1]]$t & E[[2]]$t,
    rg = (E[[1]]$rg + E[[2]]$rg) / 2, se = sqrt(E[[1]]$se^2 + E[[2]]$se^2) / 2
  )
  if (length(E) >= 2) E[["finngen on UKB pairs"]] <- list(
    y = E$finngen$y, t = E$finngen$t & E$ukb$t,
    rg = E$finngen$rg, se = E$finngen$se, full = "finngen"
  )
  for (s in names(E)) {
    e <- E[[s]]
    ed <- data.table(a = P0$a[e$y], b = P0$b[e$y])
    deg <- table(c(ed$a, ed$b))
    g0 <- function(x) {
      v <- as.numeric(deg[x])
      v[is.na(v)] <- 0
      v
    }
    D <- P0[, .(a, b, D, C, A)]
    D[, `:=`(tested = e$t, y = e$y, da = g0(a), db = g0(b), lse = log(e$se), rg = e$rg, se = e$se)]
    if (HL) D[, `:=`(art_ab = P0$art_ab, art_a = P0$art_a, art_b = P0$art_b, lit_ok = P0$lit_ok)]
    nm <- sprintf("genetic %s q<=%g", s, q)
    LAYERS[[nm]] <- list(
      name = nm, P = D, edges = ed, nodes = unique(c(P0$a[e$t], P0$b[e$t])), lit = HL,
      boot = TRUE
    )
    log_cat("  %s: %d edges among %d tested pairs\n", nm, sum(e$y), sum(e$t))
  }
}

#### HDML layers carried by the pair table (diagnoses with a genetic estimate) ####
if (PAIR_LAYERS) for (l in sub("^le_", "", grep("^le_", names(P0), value = TRUE))) {
  D <- P0[, .(a, b, D, C, A)]
  D[, `:=`(
    tested = P0[[paste0("lt_", l)]], y = P0[[paste0("le_", l)]], da = P0[[paste0("lda_", l)]],
    db = P0[[paste0("ldb_", l)]]
  )]
  if (HL) D[, `:=`(art_ab = P0$art_ab, art_a = P0$art_a, art_b = P0$art_b, lit_ok = P0$lit_ok)]
  nm <- paste0("HDML ", l, " (genetic diagnoses)")
  LAYERS[[nm]] <- list(
    name = nm, P = D, edges = D[y == TRUE, .(a, b)],
    nodes = unique(c(P0$a[D$tested], P0$b[D$tested])), lit = HL, boot = l %in%
      c("symptom", "drugs", "gene")
  )
}

#### HDML layers on all diagnoses of the three networks ####
if (length(args) == 3) {
  ml <- args[2]
  files <- strsplit(args[3], ",")[[1]]
  if (length(files) != 3) stop("give three comorbidity files: Denmark, Catalonia, Austria")
  DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
  if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
  PMIDS <- Sys.getenv("HDML_PMIDS", "Data/Symptoms_MK_31032025/ICD10_PMIDs.txt")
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
  U <- Reduce(intersect, lapply(EPI, `[[`, "universe"))
  U <- sort(U[!substr(U, 1, 1) %in% c("O", "P", "S", "T", "V", "W", "X", "Y", "Z")])
  cb <- t(combn(U, 2))
  cb <- cb[isclean(cb[, 1], cb[, 2]), ]
  W <- data.table(a = cb[, 1], b = cb[, 2])
  W[, key := paste(a, b)]
  W[, `:=`(D = key %in% EPI[[1]]$k, C = key %in% EPI[[2]]$k, A = key %in% EPI[[3]]$k)]
  log_cat(
    "three networks: %d diagnoses, %d clean pairs, %d comorbid\n", length(U), nrow(W),
    sum(W$D | W$C | W$A)
  )
  HL2 <- file.exists(PMIDS)
  if (HL2) {
    suppressPackageStartupMessages(library(Matrix))
    d <- fread(PMIDS, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE, quote = "")
    if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
    setnames(d, 1:2, c("icd", "pmid"))
    d <- d[!is.na(pmid) & nzchar(pmid)]
    if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = icd]
    d[, `:=`(icd = toupper(icd), pmid = gsub("[^0-9]", "", pmid))]
    d <- unique(d[nzchar(pmid) & icd %in% U])
    ic <- sort(unique(d$icd))
    pm <- unique(d$pmid)
    X <- sparseMatrix(i = match(d$icd, ic), j = match(d$pmid, pm), x = 1, dims = c(length(ic), length(pm)))
    CO <- tcrossprod(X)
    NAR <- setNames(diag(CO), ic)
    ia <- match(W$a, ic)
    ib <- match(W$b, ic)
    ok <- !is.na(ia) & !is.na(ib)
    W[, `:=`(art_ab = 0, art_a = 0, art_b = 0, lit_ok = ok)]
    W[ok, art_ab := CO[cbind(ia[ok], ib[ok])]]
    W[!is.na(ia), art_a := NAR[ia[!is.na(ia)]]]
    W[!is.na(ib), art_b := NAR[ib[!is.na(ib)]]]
  } else log_cat("no %s: literature covariates skipped\n", PMIDS)
  lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
  ann <- c(
    gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
    microbiome = "ICD10_microbiome.txt", methylome = "ICD10_methylome.txt",
    transcriptome = "ICD10_transcriptome.txt", symptom = "ICD10_mksymptom.txt",
    drugs = if (grepl("chemblall", ml)) "ICD10_drugchembl2.txt" else if (grepl(
      "chembl",
      ml
    )) "ICD10_drugchembl.txt" else "ICD10_drug.txt"
  )
  for (i in seq_len(nrow(lt))) {
    l <- lt[[2]][i]
    e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
    setnames(e, c("a", "b"))
    e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
    e <- unique(e[, .(a = pmin(a, b), b = pmax(a, b))])
    e <- e[isclean(a, b)]
    nd <- unique(c(e$a, e$b))
    f <- if (l %in% names(ann)) paste0(DATA, ann[[l]]) else ""
    if (nzchar(f) && file.exists(f)) {
      t <- fread(f)
      nmz <- tolower(names(t))
      kp <- if ("occurrence" %in% nmz) as.numeric(t[[which(nmz == "occurrence")]]) > 0 else rep(TRUE, nrow(t))
      nd <- unique(c(nd, toupper(as.character(t[[1]])[kp])))
    }
    deg <- table(c(e$a, e$b))
    g0 <- function(x) {
      v <- as.numeric(deg[x])
      v[is.na(v)] <- 0
      v
    }
    D <- W[, .(a, b, D, C, A)]
    D[, `:=`(tested = a %in% nd & b %in% nd, y = W$key %in% paste(e$a, e$b), da = g0(a), db = g0(b))]
    if (HL2) D[, `:=`(art_ab = W$art_ab, art_a = W$art_a, art_b = W$art_b, lit_ok = W$lit_ok)]
    nm <- paste0("HDML ", l)
    LAYERS[[nm]] <- list(name = nm, P = D, edges = e, nodes = nd, lit = HL2, boot = l %in%
      c("symptom", "drugs", "gene", "miRNA"))
  }
}

#### Run ####
log_cat(
  "\nfold: %d rewired copies and %d label permutations per layer; %d bootstrap samples of diseases; %d cores\n",
  NNULL, NNULL, NBOOT, CORES
)
FO <- rbindlist(mclapply(LAYERS, fold_one, mc.cores = CORES, mc.preschedule = FALSE))
FO[, `:=`(q_rewire = p.adjust(p_rewire, "BH"), q_label = p.adjust(p_label, "BH"))]
fwrite(FO, file.path(out, "fold.txt"), sep = "\t")
log_cat(
  "\n################ 1. share of pairs that are edges, fold over rewiring | fold over label permutation (* BH q <= 0.05) (%.1f min)\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
FO[, v := sprintf(
  "%d/%d=%.3f  %.2f%s | %.2f%s", edges, pairs, share, fold_rewire,
  ifelse(q_rewire <= 0.05, "*", ""), fold_label, ifelse(q_label <= 0.05, "*", "")
)]
set_levels <- names(make_sets(TRUE, TRUE, TRUE))
for (ly in unique(FO$layer)) {
  log_cat("\n-- %s\n", ly)
  x <- FO[layer == ly & pairs > 0, .(set, v)]
  log_print(x[order(match(set, set_levels))])
}

MO <- list()
for (nm in names(LAYERS)) {
  L <- LAYERS[[nm]]
  r <- models_one(L, L$boot)
  if (!is.null(r)) MO[[nm]] <- r
  log_cat("models done: %s (%.1f min)\n", nm, as.numeric(difftime(Sys.time(), t0, units = "mins")))
  if (length(MO)) fwrite(rbindlist(MO), file.path(out, "models.txt"), sep = "\t")
}
MO <- rbindlist(MO)
MO[, q_dyad := p.adjust(p_dyad, "BH"), by = .(contrast, adjustment, outcome, term)]
fwrite(MO, file.path(out, "models.txt"), sep = "\t")
ci <- function(l, h) ifelse(is.finite(l) & is.finite(h), sprintf("%.2f-%.2f", l, h), "-")
log_cat("\n################ 2. estimate [model CI] [dyad-robust CI] [bootstrap CI]; * dyad-robust BH q <= 0.05 and bootstrap CI excluding no effect (or no bootstrap)\n")
MO[, null := fifelse(outcome == "rg difference", 0, 1)]
MO[, sig := q_dyad <= 0.05 & (!is.finite(lo_boot) | lo_boot > null | hi_boot < null)]
MO[, v := sprintf(
  "%.2f%s [%s] [%s] [%s] n=%d", estimate, ifelse(!is.na(sig) & sig, "*", ""),
  ci(lo_model, hi_model), ci(lo_dyad, hi_dyad), ci(lo_boot, hi_boot), n
)]
for (ly in unique(MO$layer)) {
  log_cat("\n-- %s\n", ly)
  x <- MO[layer == ly]
  for (ad in unique(x$adjustment)) {
    log_cat("  [%s]\n", ad)
    y <- x[adjustment == ad]
    for (i in seq_len(nrow(y))) log_cat(
      "    %-44s %-8s %-13s %s\n", y$contrast[i], y$term[i], y$outcome[i],
      y$v[i]
    )
  }
}
log_cat("\nOutputs in %s (%.1f min)\n", out, as.numeric(difftime(Sys.time(), t0, units = "mins")))
