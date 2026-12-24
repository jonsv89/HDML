## Paths of two and three steps from COVID-19 (U07) to neurodegenerative diseases.
##
## Compared with rewired layers, with other destination sets and with other source diseases, and
## calibrated with the Jensen trajectories.
##
## Usage: Rscript 03_covid_paths.R <ml> <directed_tables> <trajectories.tsv> [cores]
## Options: HDML_NULL, HDML_SRC, HDML_TGT, HDML_RELAY_EXCLUDE, HDML_NRAND, HDML_CLEAN, HDML_OUT_TAG
## Output: MultiplexAnalysis/NetworkPaths_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
  library(Matrix)
  library(parallel)
})
options(width = 230, datatable.print.nrows = 300, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
dir_files <- if (length(args) >= 2 && nzchar(args[2]) && args[2] != "none") strsplit(
  args[2],
  ","
)[[1]] else character(0)
JF <- if (length(args) >= 3 && nzchar(args[3]) && args[3] != "none") args[3] else ""
CORES <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else max(1L, detectCores() - 1L)
NNULL <- as.integer(Sys.getenv("HDML_NULL", "1000"))
CLEAN <- Sys.getenv("HDML_CLEAN", "1") == "1"
THIN <- as.numeric(Sys.getenv("HDML_THIN", "2"))
SRC <- toupper(Sys.getenv("HDML_SRC", "U07"))
TGT <- toupper(strsplit(Sys.getenv("HDML_TGT", "G30,G20,G10,G12,G31,F03"), ",")[[1]])
EXC <- toupper(strsplit(Sys.getenv("HDML_RELAY_EXCLUDE", "F00,F01,F02,F03,G30,G31"), ",")[[1]])
EXC <- EXC[nzchar(EXC)]
NRAND <- as.integer(Sys.getenv("HDML_NRAND", "200"))
REFX <- toupper(strsplit(Sys.getenv("HDML_REF_EXCL", "F,G,R"), ",")[[1]])
RESTART <- as.numeric(Sys.getenv("HDML_RESTART", "0.3"))
MIN_CASES <- as.integer(Sys.getenv("HDML_MIN_CASES", "100"))
NDECOY <- as.integer(Sys.getenv("HDML_NDECOY", "100"))
NAMES_F <- Sys.getenv("HDML_NAMES", "DiseaseName_ICD10_dictionary.txt")
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0("MultiplexAnalysis/NetworkPaths_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
sig <- function(d) d[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)]
t0 <- Sys.time()
pe_ge <- function(o, v) (1 + sum(v >= o)) / (1 + length(v))

#### Layers (cleaned before rewiring) ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
names(layers) <- layers
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
blk <- function(x) paste0(substr(x, 1, 1), tn(x))
ETAB <- list()
n_removed <- integer(0)
for (i in seq_along(layers)) {
  l <- layers[i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(e) <- c("a", "b")
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
  e <- unique(data.table(a = pmin(e$a, e$b), b = pmax(e$a, e$b)))
  n0 <- nrow(e)
  if (CLEAN) e <- e[!(blk(a) == blk(b)) & substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"]
  n_removed[l] <- n0 - nrow(e)
  ETAB[[l]] <- e
}
log_cat(
  "layers (after cleaning): %s\n",
  paste(sprintf("%s %d edges (-%d)", layers, sapply(ETAB, nrow), n_removed), collapse = ", ")
)

#### Arrows (registries) and Jensen trajectories ####
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
read_dir <- function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "a", "disease1"))
  cb <- cn(d, c("disease_b", "b", "disease2"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce2 <- cn(d, c("cases_event", "caseswith"))
    s <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce2)) TRUE else d[[ce2]] >= MIN_CASES)
  } else if (!is.na(cn(d, "adjustedrr2.5"))) s <- as.numeric(d[[cn(
    d,
    "adjustedrr2.5"
  )]]) > 1.01 else s <- rep(TRUE, nrow(d))
  s[is.na(s)] <- FALSE
  data.table(a = toupper(as.character(d[[ca]])), b = toupper(as.character(d[[cb]])), sig = s)
}
ARR <- list()
if (length(dir_files)) {
  DIRT <- lapply(dir_files, read_dir)
  names(DIRT) <- c("Denmark", "Catalonia")[seq_along(DIRT)]
  ARR <- lapply(DIRT, function(t) unique(paste(t$a[t$sig], t$b[t$sig], sep = ">")))
  if (length(ARR) == 2) ARR[["Replicated"]] <- intersect(ARR[[1]], ARR[[2]])
  ARR[["any"]] <- unique(unlist(ARR[intersect(names(ARR), c("Denmark", "Catalonia"))]))
  log_cat(
    "arrows (significant a -> b): %s\n",
    paste(sprintf("%s %d", names(ARR), lengths(ARR)), collapse = " | ")
  )
}
JT <- NULL
if (nzchar(JF)) {
  JT <- fread(JF, sep = "\t", colClasses = "character")
  JT <- JT[nzchar(d1) & nzchar(d2) & nzchar(d3) & nzchar(d4)]
  JT[, cluster := fifelse(cluster %in% c("", "None", NA, "cluster"), "other", cluster)]
  for (cc in c("d1", "d2", "d3", "d4")) JT[[cc]] <- toupper(JT[[cc]])
  for (cc in c("n_12", "n_123", "n_1234")) JT[[cc]] <- as.numeric(JT[[cc]])
}

#### Disease universe and observed adjacency ####
D <- sort(unique(c(
  unlist(lapply(ETAB, function(e) c(e$a, e$b))), SRC, TGT,
  if (!is.null(JT)) unlist(JT[, .(d1, d2, d3, d4)])
)))
nD <- length(D)
blkD <- blk(D)
isR <- substr(D, 1, 1) == "R"
letD <- substr(D, 1, 1)
ik <- function(a, b) {
  i <- match(a, D)
  j <- match(b, D)
  (pmin(i, j) - 1) * nD + pmax(i, j)
}
adj <- function(keys) {
  keys <- unique(keys)
  i <- (keys - 1) %/% nD + 1
  j <- (keys - 1) %% nD + 1
  if (CLEAN) {
    k <- !(blkD[i] == blkD[j]) & !isR[i] & !isR[j]
    i <- i[k]
    j <- j[k]
  }
  A <- sparseMatrix(i = c(i, j), j = c(j, i), x = 1, dims = c(nD, nD))
  A
}
Aobs <- lapply(layers, function(l) adj(ik(ETAB[[l]]$a, ETAB[[l]]$b)))
unionM <- function(Al) {
  U <- Reduce(`+`, Al)
  U@x <- rep(1, length(U@x))
  U
}
Uall <- unionM(Aobs)
NML <- setdiff(layers, "miRNA")
Unm <- unionM(Aobs[NML])
iS <- match(SRC, D)
degU <- Matrix::colSums(Uall)
inNet <- which(degU > 0)
if (!(iS %in% inNet)) stop(SRC, " has no edge in any layer (after cleaning)")
log_cat(
  "diseases with at least one edge: %d of %d; %s degree by layer: %s\n", length(inNet), nD, SRC,
  paste(sprintf("%s %d", layers, sapply(Aobs, function(A) sum(A[, iS] != 0))), collapse = ", ")
)
MEM <- TGT[match(TGT, D) %in% inNet]
if (length(setdiff(TGT, MEM))) log_cat(
  "targets not in any layer (skipped): %s\n",
  paste(setdiff(TGT, MEM), collapse = ",")
)
if (!length(MEM)) stop("no target disease is in the layers")
iM <- match(MEM, D)
iEXC <- na.omit(match(EXC, D))
dname_map <- NULL
if (file.exists(NAMES_F)) {
  dn <- fread(NAMES_F)
  i1 <- match(c("icd10", "icd"), tolower(names(dn)))
  i2 <- match(c("disease", "name"), tolower(names(dn)))
  i1 <- i1[!is.na(i1)][1]
  i2 <- i2[!is.na(i2)][1]
  if (!is.na(i1) && !is.na(i2)) {
    dn <- unique(dn[, .(icd = toupper(dn[[i1]]), nm = dn[[i2]])], by = "icd")
    dname_map <- setNames(dn$nm, dn$icd)
  }
}
if (!is.null(JT)) {
  jn <- unique(rbind(
    JT[, .(d = d1, nm = name1)], JT[, .(d = d2, nm = name2)], JT[, .(d = d3, nm = name3)],
    JT[, .(d = d4, nm = name4)]
  ))
  jmap <- setNames(jn$nm, jn$d)
} else jmap <- character(0)
dname <- function(x) {
  o <- if (!is.null(dname_map)) dname_map[x] else rep(NA_character_, length(x))
  if (length(jmap)) o[is.na(o)] <- jmap[x][is.na(o)]
  unname(o)
}

#### Target groups: NDD (all), each member, ICD-10 chapters, random degree-matched sets ####
set.seed(46)
grp <- list(NDD = iM)
for (k in seq_along(MEM)) grp[[paste0("T_", MEM[k])]] <- iM[k]
chs <- sort(setdiff(unique(letD[inNet]), c("R", substr(SRC, 1, 1))))
for (ch in chs) {
  v <- setdiff(inNet[letD[inNet] == ch], iS)
  if (length(v) >= 5) grp[[paste0("chapter_", ch)]] <- v
}
cand <- setdiff(inNet[!(letD[inNet] %in% REFX)], c(iS, iM, iEXC))
n_sets <- 0
if (NRAND > 0 && length(cand) > 3 * length(iM)) for (k in seq_len(NRAND)) {
  s <- integer(0)
  for (m in iM) {
    dd <- abs(log1p(degU[cand]) - log1p(degU[m]))
    pool <- setdiff(cand[order(dd)[1:min(40, length(cand))]], s)
    s <- c(s, sample(pool, 1))
  }
  grp[[sprintf("rand_%03d", k)]] <- s
  n_sets <- n_sets + 1
}
J <- length(grp)
Jt <- 1 + length(MEM)
gnames <- names(grp)
Tm <- sparseMatrix(i = unlist(grp), j = rep(seq_len(J), lengths(grp)), x = 1, dims = c(nD, J))
colnames(Tm) <- gnames
Am <- matrix(1, nD, J, dimnames = list(NULL, gnames))
Am[iS, ] <- 0
for (j in seq_len(J)) {
  ex <- if (j <= Jt) c(iM, iEXC) else grp[[j]]
  Am[ex, j] <- 0
}
Tm_t <- Tm[, seq_len(Jt), drop = FALSE]
Am_t <- Am[, seq_len(Jt), drop = FALSE]
log_cat(
  "targets (NDD): %s | excluded as intermediates: %s | groups: NDD + %d members + %d chapters + %d random sets (degree-matched, letters %s excluded)\n",
  paste(MEM, collapse = ","), paste(EXC, collapse = ","), length(MEM), sum(grepl("^chapter_", gnames)),
  n_sets, paste(REFX, collapse = "")
)
ARRM <- lapply(ARR, function(v) {
  a <- match(sub(">.*", "", v), D)
  b <- match(sub(".*>", "", v), D)
  k <- !is.na(a) & !is.na(b)
  sparseMatrix(i = a[k], j = b[k], x = 1, dims = c(nD, nD))
})
arrow <- function(set, x, y) paste(x, y, sep = ">") %in% ARR[[set]]

#### Statistics: identical function for observed and rewired layers ####
rwr <- function(U, s, r = RESTART, it = 40) {
  dg <- Matrix::colSums(U)
  inv <- ifelse(dg > 0, 1 / dg, 0)
  e <- numeric(nD)
  e[s] <- 1
  p <- e
  for (k in seq_len(it)) p <- r * e + (1 - r) * as.numeric(U %*% (inv * p))
  p
}
pstats <- function(U, s, Tm, Am) {
  u <- as.numeric(U[, s])
  H <- as.matrix(U %*% Tm)
  W1 <- u * Am
  Z <- as.matrix(U %*% W1)
  list(n2 = colSums(W1 * H), n3 = colSums(Z * Am * H), H = H, Z = Z, W1 = W1, u = u)
}
Lnames <- names(layers)
nl <- length(Lnames)
typed_stats <- function(Al, s) {
  Hl <- lapply(Al, function(A) as.matrix(A %*% Tm_t))
  W1 <- lapply(Al, function(A) as.numeric(A[, s]) * Am_t)
  n2 <- matrix(0, nl * nl, Jt)
  k <- 0
  for (a in seq_len(nl)) for (b in seq_len(nl)) {
    k <- k + 1
    n2[k, ] <- colSums(W1[[a]] * Hl[[b]])
  }
  Zin <- do.call(cbind, W1)
  rj <- rep(seq_len(Jt), nl)
  n3 <- matrix(0, nl^3, Jt)
  for (b in seq_len(nl)) {
    Zb <- as.matrix(Al[[b]] %*% Zin) * Am_t[, rj]
    for (c in seq_len(nl)) {
      v <- colSums(Zb * Hl[[c]][, rj])
      for (a in seq_len(nl)) n3[(a - 1) * nl * nl + (b - 1) * nl + c, ] <- v[((a - 1) * Jt + 1):(a * Jt)]
    }
  }
  c(as.numeric(t(n2)), as.numeric(t(n3)))
}
typed_names <- function() {
  g <- colnames(Tm_t)
  n2 <- as.vector(t(outer(as.vector(t(outer(Lnames, Lnames, paste, sep = ">"))), g, paste, sep = "|")))
  k3 <- as.vector(t(outer(as.vector(t(outer(as.vector(t(outer(Lnames, Lnames, paste, sep = ">"))), Lnames,
    paste,
    sep = ">"
  ))), g, paste, sep = "|")))
  paste0("typed|", c(n2, k3))
}
## the vectors above are laid out as (type row-major, group): t() of the (type x group) matrix flattened column-wise = group fastest
rep_stats <- function(Al) {
  nets <- list(all = unionM(Al), nomirna = unionM(Al[setdiff(names(Al), "miRNA")]))
  out <- list()
  for (nn in names(nets)) {
    Un <- nets[[nn]]
    ps <- pstats(Un, iS, Tm, Am)
    rw <- as.numeric(crossprod(Tm, rwr(Un, iS)))
    out[[paste0("main|", nn)]] <- setNames(
      c(ps$n2, ps$n3, rw),
      paste0("main|", nn, "|", rep(c("n2", "n3", "rwr"), each = J), "|", rep(gnames, 3))
    )
    a1 <- Am[, 1]
    h1 <- ps$H[, 1]
    viaX <- ps$W1[, 1] * h1 + ps$W1[, 1] * as.numeric(Un %*% (a1 * h1))
    viaY <- ps$Z[, 1] * a1 * h1
    out[[paste0("through|", nn)]] <- setNames(viaX + viaY, paste0("through|", nn, "|", D))
    if (length(ARRM)) {
      v <- numeric(0)
      nm <- character(0)
      for (s in names(ARRM)) {
        AU <- ARRM[[s]] * Un
        AUt <- Matrix::t(AU)
        Hf <- as.matrix(AU %*% Tm)
        Hr <- as.matrix(AUt %*% Tm)
        Zf <- as.matrix(AUt %*% ps$W1)
        Zr <- as.matrix(AU %*% ps$W1)
        ## forward: X -> T and X -> Y -> T (the order of the registry arrows follows the order of the path S ... T); reverse: T -> X and T -> Y -> X (the direction of the arrows is flipped)
        v <- c(v, colSums(ps$W1 * Hf), colSums(Zf * Am * Hf), colSums(ps$W1 * Hr), colSums(Zr * Am * Hr))
        nm <- c(nm, paste0(
          "arrow|", nn, "|", s, "|", rep(c("n2f", "n3f", "n2r", "n3r"), each = J), "|",
          rep(gnames, 4)
        ))
      }
      out[[paste0("arrow|", nn)]] <- setNames(v, nm)
    }
  }
  out[["typed"]] <- setNames(typed_stats(Al, iS), typed_names())
  unlist(out, use.names = FALSE) -> v
  names(v) <- unlist(lapply(out, names), use.names = FALSE)
  v
}
OBS <- rep_stats(Aobs)
log_cat("statistics: %d values per replicate\n", length(OBS))

#### Null: each layer rewired keeping degrees, chain per worker ####
etabs_l <- ETAB
one_worker <- function(w, reps) {
  set.seed(46000 + w)
  gl <- lapply(layers, function(l) {
    g <- graph_from_data_frame(etabs_l[[l]], directed = FALSE)
    ne <- ecount(g)
    g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = 10 * ne))
    list(g = g, ne = ne, vD = match(V(g)$name, D))
  })
  res <- matrix(NA_real_, length(reps), length(OBS))
  for (r in seq_along(reps)) {
    Al <- list()
    for (l in layers) {
      x <- gl[[l]]
      x$g <- rewire(x$g, with = keeping_degseq(loops = FALSE, niter = max(1, round(THIN * x$ne))))
      gl[[l]] <- x
      el <- as_edgelist(x$g, names = FALSE)
      a <- x$vD[el[, 1]]
      b <- x$vD[el[, 2]]
      Al[[l]] <- adj((pmin(a, b) - 1) * nD + pmax(a, b))
    }
    v <- rep_stats(Al)
    res[r, ] <- v
  }
  res
}
log_cat("rewiring 8 layers x %d replicates (%d workers) ...\n", NNULL, CORES)
parts <- split(seq_len(NNULL), rep_len(seq_len(min(CORES, NNULL)), NNULL))
NR <- mclapply(seq_along(parts), function(w) one_worker(w, parts[[w]]),
  mc.cores = CORES,
  mc.preschedule = FALSE
)
bad <- sapply(NR, function(x) inherits(x, "try-error") || is.null(x))
if (any(bad)) stop("null failed: ", NR[bad][[1]])
NULLM <- do.call(rbind, NR)
log_cat("null done (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
NN <- nrow(NULLM)
nm_ <- colMeans(NULLM)
sd_ <- apply(NULLM, 2, sd)
ST <- data.table(
  name = names(OBS), obs = OBS, null_mean = nm_, null_sd = sd_,
  p_ge = (1 + colSums(NULLM >= rep(OBS, each = NN))) / (1 + NN),
  p_le = (1 + colSums(NULLM <= rep(OBS, each = NN))) / (1 + NN)
)
ST[, `:=`(fold = obs / null_mean, z = (obs - null_mean) / pmax(sd_, 1e-9))]
spl <- tstrsplit(ST$name, "|", fixed = TRUE)
ST[, kind := spl[[1]]]

#### 1. specificity: NDD vs random sets and chapters (same null), then vs other sources ####
M <- ST[kind == "main"]
sp <- tstrsplit(M$name, "|", fixed = TRUE)
M[, `:=`(net = sp[[2]], stat = sp[[3]], group = sp[[4]])]
M[, gtype := fifelse(
  group == "NDD", "NDD",
  fifelse(grepl("^T_", group), "member", fifelse(grepl("^chapter_", group), "chapter", "random"))
)]
fwrite(M[, .(net, stat, group, gtype, obs, null_mean, null_sd, fold, z, p_ge, p_le)],
  paste0(out_dir, "group_stats.txt"),
  sep = "\t"
)
log_cat(
  "\n################ 1. %s to the target set: connectivity vs degree-preserving rewired layers, and vs other destinations ################\n",
  SRC
)
log_cat(
  "n2 / n3 = number of simple paths of length 2 / 3 (intermediates outside the targets); rwr = random-walk-with-restart mass on the targets (restart %.2f; it includes direct edges and walks through other targets, so read it as closeness, not as relays); net 'nomirna' = union of the layers without miRNA, 'all' = with miRNA.\n",
  RESTART
)
log_cat("note: targets that are linked to each other (AD-dementia-PD...) lose paths as intermediates in the observed layers, whereas in the rewired layers their neighbours are spread out; this lowers n2/n3 folds (conservative).\n")
spec <- M[group == "NDD", .(net, stat, observed = obs, null_mean, fold, z, p_ge)]
log_print(sig(spec[order(net, stat)]))
rk <- M[,
  {
    r <- .SD[gtype == "random"]
    n <- .SD[group == "NDD"]
    ch <- .SD[gtype == "chapter"]
    .(
      NDD_fold = n$fold, NDD_z = n$z, pct_random_fold = if (nrow(r)) mean(r$fold < n$fold) + 0.5 *
        mean(r$fold == n$fold) else NA_real_, pct_random_z = if (nrow(r)) mean(r$z < n$z) + 0.5 *
        mean(r$z == n$z) else NA_real_,
      n_random = nrow(r), rank_in_chapters_z = if (nrow(ch)) 1 + sum(ch$z > n$z) else NA_integer_,
      n_chapters = nrow(ch)
    )
  },
  by = .(net, stat)
]
log_cat("\nthe same statistic for random target sets (same size and degrees) and ICD-10 chapters: percentile of the neurodegenerative set among the random sets (fold and z over its own rewired null) and its rank among chapters:\n")
log_print(sig(rk[order(net, stat)]))
topch <- M[gtype == "chapter" & net == "nomirna" & stat == "n3"][order(-z)][
  1:min(8, .N),
  .(chapter = group, obs, null_mean, fold, z)
]
if (nrow(topch)) {
  log_cat("\nchapters most connected to the source by length-3 paths (nomirna), z vs rewired:\n")
  log_print(sig(topch))
}
mem <- M[
  gtype == "member" & net == "nomirna" & stat %in% c("n2", "n3"),
  .(group, stat, obs, null_mean, fold, p_ge)
]
log_cat("\nby target (nomirna):\n")
log_print(sig(dcast(mem, group ~ stat, value.var = c("obs", "fold", "p_ge"))))

## other sources (observed network only): same targets, every other disease as the source
ref_ok <- setdiff(inNet[!(letD[inNet] %in% REFX)], c(iM, iEXC))
a0 <- rep(1, nD)
a0[c(iM, iEXC)] <- 0
hT <- function(U) as.numeric(U %*% as.numeric(Tm[, 1]))
RS <- list()
for (nn in c("all", "nomirna")) {
  Un <- if (nn == "all") Uall else Unm
  h <- hT(Un)
  v1 <- as.numeric(Un %*% (a0 * h))
  v2 <- as.numeric(Un %*% (a0 * v1))
  da <- as.numeric(Un %*% a0)
  dg <- Matrix::colSums(Un)
  inv <- ifelse(dg > 0, 1 / dg, 0)
  W <- as.matrix(Un %*% Diagonal(x = inv))
  P <- RESTART * solve(diag(nD) - (1 - RESTART) * W)
  rwm <- colSums(P[iM, , drop = FALSE])
  RS[[nn]] <- data.table(d = D, net = nn, deg = dg, n2 = v1, n3 = v2 - da * a0 * h, rwr = rwm)
}
RS <- rbindlist(RS)
RS[, name := dname(d)]
sc <- RS[d == SRC, .(net, n2, n3, rwr)]
log_cat(
  "\nconsistency check (vector formula for the source vs main statistics): %s\n",
  paste(sapply(
    c("all", "nomirna"),
    function(nn) sprintf(
      "%s n2 %.0f/%.0f n3 %.0f/%.0f", nn, sc[net == nn, n2],
      M[net == nn & stat == "n2" & group == "NDD", obs], sc[net == nn, n3],
      M[net == nn & stat == "n3" & group == "NDD", obs]
    )
  ), collapse = "; ")
)
RP <- list()
for (nn in c("all", "nomirna")) for (st in c("n2", "n3", "rwr")) {
  r <- RS[net == nn & d %in% D[ref_ok] & d != SRC & deg > 0]
  x <- RS[net == nn & d == SRC][[st]]
  ds <- RS[net == nn & d == SRC, deg]
  v <- r[[st]]
  if (ds <= 0 || nrow(r) < 10) next
  df <- data.frame(y = log1p(v), l1 = log(r$deg), l2 = log(r$deg)^2)
  f2 <- lm(y ~ l1 + l2, df)
  pr <- predict(f2, data.frame(l1 = log(ds), l2 = log(ds)^2))
  zz <- (log1p(x) - pr) / sd(resid(f2))
  pct <- mean(v < x) + 0.5 * mean(v == x)
  qs <- unique(quantile(r$deg, 0:5 / 5))
  bins <- cut(r$deg, qs, include.lowest = TRUE, labels = FALSE)
  bs <- cut(ds, qs, include.lowest = TRUE, labels = FALSE)
  pb <- if (!is.na(bs) && sum(bins == bs) > 5) mean(v[bins == bs] < x) + 0.5 *
    mean(v[bins == bs] == x) else NA_real_
  RP[[length(RP) + 1]] <- data.table(
    net = nn, stat = st, source_value = x, source_degree = ds,
    n_reference = length(v), percentile_all = pct, percentile_same_degree_quintile = pb,
    z_after_degree_regression = as.numeric(zz)
  )
}
RP <- rbindlist(RP)
fwrite(RS, paste0(out_dir, "reference_sources.txt"), sep = "\t")
log_cat(
  "\nother sources: percentile of %s among %d other diseases (letters %s excluded) as the source of paths to the same targets; same degree quintile; z of log(1+stat) after regressing on the log union degree:\n",
  SRC, RP$n_reference[1], paste(REFX, collapse = "")
)
log_print(sig(RP))
tp <- RS[net == "nomirna" & d %in% D[ref_ok]][order(-n3)][1:min(10, .N), .(d, name, deg, n2, n3, rwr)]
log_cat("\nreference diseases with most length-3 paths to the targets (nomirna), for context:\n")
log_print(sig(tp))

#### 2. typed path classes ####
TY <- ST[kind == "typed" & grepl("\\|NDD$", name)]
TY[, type := sub("^typed\\|", "", sub("\\|NDD$", "", name))]
TY[, len := lengths(regmatches(type, gregexpr(">", type))) + 1L]
TY <- TY[obs > 0 | null_mean > 0]
TY[, q := p.adjust(p_ge, "BH"), by = len]
TY[, nm_only := !grepl("miRNA", type)]
fwrite(TY[, .(type, len, obs, null_mean, null_sd, fold, z, p_ge, q, nm_only)],
  paste0(out_dir, "typed_paths.txt"),
  sep = "\t"
)
log_cat(
  "\n################ 2. typed paths (sequence of layers) from %s to the targets, observed vs rewired layers ################\n",
  SRC
)
log_cat(
  "typed paths tested: length 2 %d, length 3 %d; significant (BH within length, q <= 0.05, observed >= 3): length 2 %d, length 3 %d\n",
  TY[len == 2, .N], TY[len == 3, .N], TY[len == 2 & q <= 0.05 & obs >= 3, .N],
  TY[len == 3 & q <= 0.05 & obs >= 3, .N]
)
log_print(sig(head(TY[q <= 0.05 & obs >= 3][order(q, -fold)][
  ,
  .(type, len, obs, null_mean, fold, z, p_ge, q)
], 30)))
tl <- TY[obs >= 3 & len == 2][order(-obs)][1:min(10, .N), .(type, obs, null_mean, fold, p_ge)]
if (nrow(tl)) {
  log_cat("\nlength-2 types with most paths (to see the layers carrying the flow):\n")
  log_print(sig(tl))
}

#### 3. node-level flow ####
TH <- ST[kind == "through"]
sp <- tstrsplit(TH$name, "|", fixed = TRUE)
TH[, `:=`(net = sp[[2]], d = sp[[3]])]
TH <- TH[net %in% c("all", "nomirna") & (obs > 0 | null_mean > 0)]
anyarr <- function(set, x) {
  if (!(set %in% names(ARR))) return(rep(NA, length(x)))
  sapply(x, function(v) any(arrow(set, rep(v, length(MEM)), MEM)))
}
TH[, `:=`(
  name = dname(d), xT_Replicated = anyarr("Replicated", d), xT_any = anyarr("any", d),
  q = p.adjust(p_ge, "BH")
), by = net]
fwrite(TH[, .(net, d, name,
  through = obs, null_mean, null_sd, fold, z, p_ge, q, xT_Replicated,
  xT_any
)][order(net, -z)], paste0(out_dir, "node_flow.txt"), sep = "\t")
log_cat("\n################ 3. diseases that concentrate the paths (paths of length 2-3 through the disease) vs rewired layers ################\n")
for (nn in c("nomirna", "all")) {
  log_cat(
    "net %s: top diseases by z (observed >= 3 paths); xT = the disease precedes a target in the registries (arrow X -> target):\n",
    nn
  )
  log_print(sig(head(TH[net == nn & obs >= 3][order(-z)][
    ,
    .(d, name, through = obs, null_mean, fold, z, p_ge, q, xT_Replicated, xT_any)
  ], 20)))
}

#### 4. arrow alignment: forward (arrows follow the path S -> ... -> T) vs reverse (arrows flipped), NDD vs random sets and chapters ####
AR <- ST[kind == "arrow"]
if (nrow(AR)) {
  sp <- tstrsplit(AR$name, "|", fixed = TRUE)
  AR[, `:=`(net = sp[[2]], set = sp[[3]], stat = sp[[4]], group = sp[[5]])]
  AR[, `:=`(len = ifelse(grepl("^n2", stat), 2L, 3L), dir = ifelse(grepl("f$", stat), "fwd", "rev"))]
  colix <- setNames(seq_along(OBS), names(OBS))
  rows <- list()
  for (nn in c("all", "nomirna")) for (s in names(ARR)) for (ln in c(2L, 3L)) for (g in gnames) {
    nf <- sprintf("arrow|%s|%s|n%df|%s", nn, s, ln, g)
    nr <- sprintf("arrow|%s|%s|n%dr|%s", nn, s, ln, g)
    f <- NULLM[, colix[[nf]]]
    r <- NULLM[, colix[[nr]]]
    of <- OBS[[nf]]
    or <- OBS[[nr]]
    di <- f / (f + r)
    di <- di[is.finite(di)]
    od <- of / (of + or)
    tot <- M[net == nn & stat == paste0("n", ln) & group == g, obs]
    rows[[length(rows) + 1]] <- data.table(
      net = nn, set = s, len = ln, group = g, fwd_obs = of, fwd_null = mean(f), fwd_fold = of / mean(f),
      p_fwd = pe_ge(of, f), rev_obs = or, rev_null = mean(r), rev_fold = or / mean(r),
      direction_index = od, direction_index_null = mean(di), direction_diff = od - mean(di),
      p_direction = if (is.finite(od) && length(di)) pe_ge(od, di) else NA_real_, total_paths = tot
    )
  }
  AR <- rbindlist(rows)
  AR[, gtype := fifelse(
    group == "NDD", "NDD",
    fifelse(grepl("^T_", group), "member", fifelse(grepl("^chapter_", group), "chapter", "random"))
  )]
  fwrite(AR, paste0(out_dir, "arrow_alignment.txt"), sep = "\t")
  log_cat("\n################ 4. do the molecular paths follow the registry arrows? ################\n")
  log_cat(
    "fwd = molecular paths whose hops are arrows in the direction of the path (X -> T, or X -> Y -> T; the first hop %s - X has no arrow because %s is in no registry); rev = the same with every arrow flipped (T -> X, T -> Y -> X);\n",
    SRC, SRC
  )
  log_cat("direction_index = fwd / (fwd + rev) (0.5 if the molecular edges did not know the direction and the registries were symmetric); null = the same with rewired layers (arrows fixed). Many pairs are arrows in both directions in the Danish table.\n")
  log_print(sig(AR[group == "NDD" & set %in%
    c("Denmark", "Catalonia", "Replicated", "any")][order(net, len, set)][
    ,
    .(
      net, len, set, fwd_obs, fwd_null, fwd_fold, p_fwd, rev_obs, rev_null, direction_index,
      direction_index_null, direction_diff, p_direction
    )
  ]))
  spc <- AR[gtype %in% c("NDD", "random", "chapter") & set %in% c("Replicated", "any", "Denmark")][,
    {
      r <- .SD[gtype == "random"]
      n <- .SD[group == "NDD"]
      ch <- .SD[gtype == "chapter"]
      .(
        NDD_fwd_fold = n$fwd_fold, pct_random_fwd_fold = mean(r$fwd_fold < n$fwd_fold, na.rm = TRUE),
        NDD_dir_diff = n$direction_diff,
        pct_random_dir_diff = mean(r$direction_diff < n$direction_diff, na.rm = TRUE), n_random = nrow(r),
        rank_dir_diff_chapters = 1 + sum(ch$direction_diff > n$direction_diff, na.rm = TRUE),
        n_chapters = nrow(ch)
      )
    },
    by = .(net, len, set)
  ]
  log_cat("\nspecificity: the same two statistics for the random target sets and the chapters (percentile of the neurodegenerative set; rank of its direction_diff among chapters):\n")
  log_print(sig(spc[order(net, len, set)]))
}

#### 5. candidate paths (observed network) ####
log_cat("\n################ 5. candidate paths ################\n")
Ue <- summary(Uall)
E <- data.table(i = Ue$i, j = Ue$j)
allowed <- Am[, 1] > 0
layer_of <- function(a, b) {
  m <- vapply(layers, function(l) as.numeric(Aobs[[l]][cbind(a, b)] != 0), numeric(length(a)))
  if (!is.matrix(m)) m <- matrix(m, ncol = nl)
  colnames(m) <- layers
  m
}
lab <- function(m) apply(m, 1, function(r) paste(colnames(m)[r > 0], collapse = ","))
X1 <- E[i == iS & allowed[j], .(X = j)]
P2 <- merge(X1, E[j %in% iM, .(X = i, T = j)], by = "X")
if (nrow(P2)) {
  m1 <- layer_of(rep(iS, nrow(P2)), P2$X)
  m2 <- layer_of(P2$X, P2$T)
  P2[, `:=`(
    source = SRC, x = D[X], target = D[T], layers_S_X = lab(m1), layers_X_T = lab(m2),
    nsup = rowSums(m1) * rowSums(m2), nm_ok = rowSums(m1[, NML, drop = FALSE]) > 0 &
      rowSums(m2[, NML, drop = FALSE]) > 0
  )]
  for (s in names(ARR)) set(P2, j = paste0("xT_", s), value = arrow(s, P2$x, P2$target))
  P2[, `:=`(x_name = dname(x), target_name = dname(target))]
  fwrite(P2[, !c("X", "T")][order(-nm_ok, -nsup)], paste0(out_dir, "paths_len2.txt"), sep = "\t")
  log_cat(
    "length-2 paths: %d (%d with a non-miRNA layer in both hops); with the arrow X -> target in both registries: %d\n",
    nrow(P2), sum(P2$nm_ok), if ("xT_Replicated" %in% names(P2)) sum(P2$xT_Replicated) else NA
  )
  if ("xT_Replicated" %in% names(P2)) {
    tp2 <- P2[xT_Replicated == TRUE][order(-nm_ok, -nsup)][
      ,
      .(x, x_name, target, layers_S_X, layers_X_T, nsup)
    ]
    if (nrow(tp2)) log_print(head(tp2, 25))
  }
}
XY <- merge(X1, E[allowed[j] & j != iS, .(X = i, Y = j)], by = "X", allow.cartesian = TRUE)
XY <- XY[X != Y]
YT <- E[j %in% iM, .(Y = i, T = j)]
P3 <- merge(XY, YT, by = "Y", allow.cartesian = TRUE)[Y != iS & allowed[Y] & X != T]
if (nrow(P3) > 3e5) {
  k <- Unm[cbind(P3$X, P3$Y)] != 0 & Unm[cbind(P3$Y, P3$T)] != 0 & Unm[cbind(rep(iS, nrow(P3)), P3$X)] != 0
  P3 <- P3[k]
  log_cat("(length-3 enumeration restricted to hops supported by a non-miRNA layer: too many paths)\n")
}
if (nrow(P3)) {
  m1 <- layer_of(rep(iS, nrow(P3)), P3$X)
  m2 <- layer_of(P3$X, P3$Y)
  m3 <- layer_of(P3$Y, P3$T)
  P3[, `:=`(
    source = SRC, x = D[X], y = D[Y], target = D[T], layers_S_X = lab(m1), layers_X_Y = lab(m2),
    layers_Y_T = lab(m3), nsup = rowSums(m1) * rowSums(m2) * rowSums(m3),
    nm_ok = rowSums(m1[, NML, drop = FALSE]) > 0 & rowSums(m2[, NML, drop = FALSE]) > 0 &
      rowSums(m3[, NML, drop = FALSE]) > 0
  )]
  for (s in names(ARR)) set(P3, j = paste0("aligned_", s), value = arrow(s, P3$x, P3$y) &
    arrow(s, P3$y, P3$target))
  zq <- TH[net == "nomirna", .(d, z)]
  P3[, `:=`(
    z_x = zq$z[match(x, zq$d)], z_y = zq$z[match(y, zq$d)], x_name = dname(x), y_name = dname(y),
    target_name = dname(target)
  )]
  fwrite(P3[, !c("X", "Y", "T")][order(-nm_ok, -nsup)], paste0(out_dir, "paths_len3.txt"), sep = "\t")
  log_cat(
    "length-3 paths: %d (%d with a non-miRNA layer in every hop); with X -> Y -> target arrows in both registries: %d\n",
    nrow(P3), sum(P3$nm_ok), if ("aligned_Replicated" %in% names(P3)) sum(P3$aligned_Replicated) else NA
  )
  if ("aligned_Replicated" %in% names(P3)) {
    tp3 <- P3[aligned_Replicated == TRUE][order(-nm_ok, -nsup)][
      ,
      .(x, x_name, y, y_name, target, layers_S_X, layers_X_Y, layers_Y_T, nsup, z_x, z_y)
    ]
    if (nrow(tp3)) log_print(sig(head(tp3, 25)))
  }
}

#### 6. calibration with the Jensen trajectories ####
if (!is.null(JT)) {
  log_cat("\n################ 6. calibration: do the layers score the true intermediates of the Jensen trajectories above degree-matched decoys? ################\n")
  log_cat("source d1 and target d4 fixed; the true d2 and d3 (relay score = layers linking d1-X times layers linking X-d4) against decoys of the same union-degree decile, not in the trajectory and not in the block of d1 or d4; stratified AUC (ties = 0.5), bootstrap over trajectories. Jensen and Danish tables share a registry, the layers do not.\n")
  set.seed(461)
  mats <- list(nomirna = Reduce(`+`, Aobs[NML]), all = Reduce(`+`, Aobs))
  degs <- list(nomirna = Matrix::colSums(Unm), all = degU)
  JT <- copy(JT)
  JT[, `:=`(i1 = match(d1, D), i2 = match(d2, D), i3 = match(d3, D), i4 = match(d4, D))]
  ok_t <- JT[!is.na(i1) & !is.na(i2) & !is.na(i3) & !is.na(i4)]
  cl_ok <- function(a, b) !(blk(a) == blk(b)) & substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"
  ok_t <- ok_t[cl_ok(d1, d2) & cl_ok(d2, d3) & cl_ok(d3, d4) & cl_ok(d1, d4)]
  CAL <- list()
  for (nn in names(mats)) {
    m <- mats[[nn]]
    dg <- degs[[nn]]
    elig <- which(dg > 0 & !isR)
    dec <- rep(NA_integer_, nD)
    dec[elig] <- cut(rank(dg[elig], ties.method = "first"), 10, labels = FALSE)
    rows <- list()
    k <- 0
    for (t in seq_len(nrow(ok_t))) {
      r <- ok_t[t]
      ii <- c(r$i1, r$i2, r$i3, r$i4)
      if (any(dg[ii] == 0)) next
      s2 <- as.numeric(m[, r$i1]) * as.numeric(m[, r$i4])
      pools <- lapply(c(r$i2, r$i3), function(ip) {
        p <- which(dec == dec[ip] & !(seq_len(nD) %in% ii))
        if (CLEAN) p <- p[!(blkD[p] == blkD[r$i1]) & !(blkD[p] == blkD[r$i4])]
        p
      })
      for (pp in 1:2) {
        ip <- c(r$i2, r$i3)[pp]
        pool <- pools[[pp]]
        if (length(pool) < 5) next
        k <- k + 1
        tv <- s2[ip]
        dv <- s2[pool]
        rows[[k]] <- data.table(
          traj = r$traj_id, cluster = r$cluster, pos = pp, level = "relay",
          auc = mean(tv > dv) + 0.5 * mean(tv == dv), hit_true = as.numeric(tv > 0),
          hit_decoy = mean(dv > 0)
        )
      }
      if (length(pools[[1]]) >= 5 && length(pools[[2]]) >= 5) {
        x <- sample(pools[[1]], NDECOY, TRUE)
        y <- sample(pools[[2]], NDECOY, TRUE)
        sel <- x != y
        x <- x[sel]
        y <- y[sel]
        sd3 <- as.numeric(m[cbind(rep(r$i1, length(x)), x)]) * as.numeric(m[cbind(x, y)]) *
          as.numeric(m[cbind(y, rep(r$i4, length(x)))])
        st3 <- m[r$i1, r$i2] * m[r$i2, r$i3] * m[r$i3, r$i4]
        k <- k + 1
        rows[[k]] <- data.table(
          traj = r$traj_id, cluster = r$cluster, pos = 0L, level = "path3",
          auc = mean(st3 > sd3) + 0.5 * mean(st3 == sd3), hit_true = as.numeric(st3 > 0),
          hit_decoy = mean(sd3 > 0)
        )
      }
    }
    cr <- rbindlist(rows)
    cr[, net := nn]
    CAL[[nn]] <- cr
  }
  CAL <- rbindlist(CAL)
  fwrite(CAL, paste0(out_dir, "calibration_per_trajectory.txt"), sep = "\t")
  boot <- function(v, tr) {
    u <- unique(tr)
    idx <- split(seq_along(v), tr)
    b <- replicate(500, mean(unlist(lapply(idx[sample(length(idx), length(idx), TRUE)], function(i) v[i]))))
    quantile(b, c(0.025, 0.975))
  }
  CS <- CAL[,
    {
      ci <- boot(auc, traj)
      .(
        n_trajectories = uniqueN(traj), n_items = .N, auc_stratified = mean(auc), ci_low = ci[1],
        ci_high = ci[2], hit_true = mean(hit_true), hit_decoy = mean(hit_decoy), fold_hit = mean(hit_true) /
          mean(hit_decoy)
      )
    },
    by = .(net, level)
  ]
  CS2 <- CAL[level == "relay" | level == "path3",
    .(n = .N, auc_stratified = mean(auc), fold_hit = mean(hit_true) / mean(hit_decoy)),
    by = .(net, level, cluster)
  ][n >= 20]
  fwrite(
    rbind(CS[, group := "all"],
      CS2[, .(net, level, group = cluster, n_items = n, auc_stratified, fold_hit)],
      fill = TRUE
    ),
    paste0(out_dir, "calibration.txt"),
    sep = "\t"
  )
  log_print(sig(CS))
  log_cat("by trajectory cluster (n items >= 20):\n")
  log_print(sig(CS2[order(net, level, -auc_stratified)]))
}

#### Figures (PDF only) ####
suppressPackageStartupMessages(library(ggplot2))
tryCatch(
  {
    P <- M[stat %in% c("n2", "n3", "rwr")]
    P[, panel := paste(net, stat)]
    P[, gtype := factor(gtype, c("random", "chapter", "member", "NDD"))]
    P[, rk := frank(z, ties.method = "first"), by = panel]
    p <- ggplot(P[order(gtype)], aes(rk, z, colour = gtype, size = gtype)) +
      geom_point(alpha = 0.8) +
      facet_wrap(~panel, scales = "free", ncol = 3) +
      scale_colour_manual(values = c(
        random = "grey70", chapter = "#2166ac", member = "#f4a582",
        NDD = "#b2182b"
      )) +
      scale_size_manual(values = c(random = 0.8, chapter = 1.8, member = 1.8, NDD = 3.5)) +
      geom_text(
        data = P[gtype == "chapter" & z >= sort(z, decreasing = TRUE)[min(3, .N)]],
        aes(label = sub("chapter_", "", group)), nudge_y = 0, size = 2.6, colour = "#2166ac", vjust = -0.6,
        show.legend = FALSE
      ) +
      labs(
        title = sprintf("%s to the target set vs other destinations", SRC),
        subtitle = "z of the observed statistic over the degree-preserving rewired layers; each group has its own null",
        x = "rank within panel", y = "z"
      ) +
      theme_minimal(base_size = 9)
    ggsave(paste0(out_dir, "specificity.pdf"), p, width = 11, height = 6, device = "pdf")
  },
  error = function(e) log_cat("  [plot skipped: %s]\n", conditionMessage(e))
)
tryCatch(
  {
    Q <- head(TY[obs >= 3][order(p_ge, -fold)], 30)
    Q[, type := factor(type, rev(type))]
    p <- ggplot(Q, aes(type, log2(fold), fill = factor(len))) +
      geom_col() +
      coord_flip() +
      geom_text(aes(label = sprintf("%d vs %.1f", obs, null_mean)), hjust = -0.1, size = 2.5) +
      scale_fill_manual(values = c("2" = "#2166ac", "3" = "#b2182b"), name = "length") +
      labs(
        title = sprintf("Typed paths %s to the targets", SRC),
        subtitle = "observed vs mean of the rewired layers (label); BH q in typed_paths.txt", x = NULL,
        y = "log2 fold"
      ) +
      theme_minimal(base_size = 9)
    ggsave(paste0(out_dir, "typed_paths.pdf"), p, width = 8, height = 7, device = "pdf")
  },
  error = function(e) log_cat("  [plot skipped: %s]\n", conditionMessage(e))
)
tryCatch(
  {
    Q <- head(TH[net == "nomirna" & obs >= 3][order(-z)], 25)
    Q[, lbl := factor(
      paste(d, substr(ifelse(is.na(name), "", name), 1, 35)),
      rev(paste(d, substr(ifelse(is.na(name), "", name), 1, 35)))
    )]
    p <- ggplot(Q, aes(lbl, z, fill = xT_any)) +
      geom_col() +
      coord_flip() +
      scale_fill_manual(
        values = c("TRUE" = "#b2182b", "FALSE" = "grey60"), na.value = "grey85",
        name = "precedes a target\n(registry arrow)"
      ) +
      labs(
        title = sprintf("Diseases that concentrate %s - target paths (without miRNA)", SRC), x = NULL,
        y = "z vs rewired layers"
      ) +
      theme_minimal(base_size = 9)
    ggsave(paste0(out_dir, "node_flow.pdf"), p, width = 8, height = 7, device = "pdf")
  },
  error = function(e) log_cat("  [plot skipped: %s]\n", conditionMessage(e))
)
log_cat("\nOutputs in %s (%.1f min)\n", out_dir, as.numeric(difftime(Sys.time(), t0, units = "mins")))
