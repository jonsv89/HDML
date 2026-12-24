## Shared variables of replicated comorbidities under a curveball null.
##
## The disease-variable table is randomised keeping the number of variables of every disease and the
## number of diseases of every variable (Strona et al., 2014). For each pair we test whether it
## shares more variables than expected, compare pair sets and list the variables behind each
## replicated pair.
##
## Usage: Rscript 08_shared_variables_curveball.R <dk_file> <cat_file> [ppi] [n_null=500] [layers] [pathways]
## Options: HDML_OMICS, HDML_NAMES, HDML_Q, HDML_OUT_TAG
## Output: MultiplexAnalysis/RobustComorbidity[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
options(width = 230, datatable.print.nrows = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
dk_f <- args[1]
cat_f <- args[2]
ppi_f <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "none"
n_null <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 500L
layers <- strsplit(if (length(args) >= 5 && nzchar(args[5])) args[5] else "gene,miRNA,metabolome", ",")[[1]]
pw_f <- if (length(args) >= 6 && nzchar(args[6])) args[6] else "none"
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
NAMES_F <- Sys.getenv("HDML_NAMES", "DiseaseName_ICD10_dictionary.txt")
QCUT <- as.numeric(Sys.getenv("HDML_Q", "0.05"))
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0("MultiplexAnalysis/RobustComorbidity", if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
set.seed(20261206)
t0 <- Sys.time()

#### Comorbidity networks (edge lists as in EHR/; raw RR tables are filtered as in the timing and direction script) ####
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
  } else if (!is.na(cn(d, "adjustedrr2.5"))) keep <- d[[cn(d, "adjustedrr2.5")]] > 1.01
  keep[is.na(keep)] <- FALSE
  list(a = a[keep], b = b[keep], universe = unique(c(a, b)))
}
DK <- read_como(dk_f)
CA <- read_como(cat_f)

#### Disease-variable tables ####
lay_file <- c(
  gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
  microbiome = "ICD10_microbiome.txt",
  methylome = "ICD10_methylome.txt", transcriptome = "ICD10_transcriptome.txt", drugs = "ICD10_drug.txt",
  drugs_ctd = "ICD10_drug.txt",
  drugs_chembl = "ICD10_drugchembl.txt", drugs_chemblall = "ICD10_drugchembl2.txt",
  symptom = "ICD10_mksymptom.txt"
)
SYM_TOP <- as.integer(Sys.getenv("HDML_SYMPTOM_TOP", "25"))
ANN <- list()
for (l in layers) {
  f <- paste0(DATA, if (l %in% names(lay_file)) lay_file[[l]] else paste0("ICD10_", l, ".txt"))
  if (!file.exists(f)) {
    log_cat("layer %s: %s not found, skipped\n", l, f)
    next
  }
  t <- fread(f)
  nmz <- tolower(names(t))
  d <- data.table(dis = toupper(as.character(t[[1]])), v = toupper(trimws(as.character(t[[2]]))))
  ## same binary rule for every layer: a disease-variable association is present or absent; layer-specific details only where the table needs them
  if ("occurrence" %in% nmz) d <- d[as.numeric(t[[which(nmz == "occurrence")]]) > 0]
  if ("tfidf" %in% nmz) {
    w <- as.numeric(t[[which(nmz == "tfidf")]])
    if ("occurrence" %in% nmz) w <- w[as.numeric(t[[which(nmz == "occurrence")]]) > 0]
    d[, w := w]
    d <- d[!is.na(w) & w > 0][order(dis, -w)][, head(.SD, SYM_TOP), by = dis][, w := NULL]
    log_cat("layer %s: kept the %d highest tf-idf variables per disease\n", l, SYM_TOP)
  }
  if (grepl("microbiome", l)) {
    dc <- which(nmz %in% c("direction", "fsd"))[1]
    if (!is.na(dc)) {
      dd <- t[[dc]]
      if (nmz[dc] != "direction") dd <- ifelse(as.numeric(dd) < 0, "DOWN", "UP")
      if ("occurrence" %in% nmz) dd <- dd[as.numeric(t[[which(nmz == "occurrence")]]) > 0]
      d[, v := paste0(v, "|", toupper(dd))]
      log_cat("layer %s: variable = microbe|direction\n", l)
    }
  }
  if (grepl(
    "transcriptome",
    l
  )) log_cat(
    "layer %s: WARNING read as a disease-variable list (first two columns); check that it is a gene list and not fold-change vectors\n",
    l
  )
  ANN[[l]] <- unique(d[!is.na(v) & v != ""])
  log_cat(
    "layer %-14s %4d diseases, %6d variables, %7d associations\n", l, uniqueN(ANN[[l]]$dis),
    uniqueN(ANN[[l]]$v), nrow(ANN[[l]])
  )
}
layers <- names(ANN)

U <- sort(intersect(DK$universe, CA$universe))
U <- U[U %in% unique(unlist(lapply(ANN, `[[`, "dis")))]
nU <- length(U)
log_cat(
  "%d diseases in both comorbidity networks and annotated in at least one layer (%s)\n", nU,
  paste(layers, collapse = ", ")
)
ukey <- function(a, b) {
  i <- match(a, U)
  j <- match(b, U)
  ok <- !is.na(i) & !is.na(j) & i != j
  ifelse(ok, (pmin(i, j) - 1) * nU + pmax(i, j), NA_real_)
}
pr <- which(upper.tri(matrix(0L, nU, nU)), arr.ind = TRUE)
PI <- pr[, 1]
PJ <- pr[, 2]
PK <- (PI - 1) * nU + PJ
y_dk <- PK %in% ukey(DK$a, DK$b)
y_ca <- PK %in% ukey(CA$a, CA$b)
grp <- ifelse(y_dk & y_ca, "replicated",
  ifelse(y_dk, "Denmark only", ifelse(y_ca, "Catalonia only", "neither"))
)
log_cat("%d pairs: %s\n", length(PK), paste(sprintf("%s=%d", names(table(grp)), table(grp)), collapse = ", "))
GADJ <- lapply(c("replicated", "Catalonia only", "Denmark only"), function(gg) {
  w <- which(grp == gg)
  sparseMatrix(i = c(PI[w], PJ[w]), j = c(PJ[w], PI[w]), x = 1, dims = c(nU, nU))
})
names(GADJ) <- c("replicated", "Catalonia only", "Denmark only")

#### PPI ####
pp <- NULL
if (ppi_f != "none" && file.exists(ppi_f) && "gene" %in% layers) {
  pp <- fread(ppi_f, header = "auto")[, 1:2]
  colnames(pp) <- c("a", "b")
  pp[, `:=`(a = toupper(as.character(a)), b = toupper(as.character(b)))]
  pp <- unique(pp[a != b])
  log_cat("PPI: %d edges, %d genes\n", nrow(pp), length(unique(c(pp$a, pp$b))))
} else if (ppi_f != "none") log_cat("PPI file %s not found or no gene layer: ppi_links skipped\n", ppi_f)

#### Curveball null per layer ####
curveball_stats <- function(l) {
  A <- ANN[[l]][dis %in% U]
  vars <- sort(unique(A$v))
  nV <- length(vars)
  S <- split(match(A$v, vars), factor(match(A$dis, U), levels = seq_len(nU)))
  S <- lapply(S, function(x) unique(as.integer(x)))
  has <- lengths(S) > 0
  size <- lengths(S)
  toX <- function(S) sparseMatrix(
    i = rep(seq_len(nU), lengths(S)), j = unlist(S, use.names = FALSE), x = 1,
    dims = c(nU, nV)
  )
  use_ppi <- l == "gene" && !is.null(pp)
  if (use_ppi) {
    ia <- match(pp$a, vars)
    ib <- match(pp$b, vars)
    ok <- !is.na(ia) & !is.na(ib)
    Mg <- sparseMatrix(i = c(ia[ok], ib[ok]), j = c(ib[ok], ia[ok]), x = 1, dims = c(nV, nV))
    Mg@x[] <- 1
    log_cat(
      "  %s: PPI restricted to annotated genes: %d edges among %d genes\n", l, sum(ok),
      length(unique(c(ia[ok], ib[ok])))
    )
  }
  stat_fun <- function(S) {
    X <- toX(S)
    out <- list(shared = as.matrix(tcrossprod(X)))
    if (use_ppi) out$ppi <- as.matrix(X %*% Mg %*% t(X))
    out
  }
  var_fun <- function(S) {
    X <- toX(S)
    sapply(GADJ, function(R) colSums(X * (R %*% X)) / 2)
  } # per variable: pairs of each group sharing it
  obs <- stat_fun(S)
  nm <- names(obs)
  vobs <- var_fun(S)
  vs <- vs2 <- vge <- vobs * 0
  acc <- lapply(nm, function(k) list(s = matrix(0, nU, nU), s2 = matrix(0, nU, nU), ge = matrix(0L, nU, nU)))
  names(acc) <- nm
  idx <- which(has)
  nI <- length(idx)
  trade <- function(S) {
    p <- sample(idx, 2)
    a <- S[[p[1]]]
    b <- S[[p[2]]]
    sh <- intersect(a, b)
    ao <- setdiff(a, sh)
    bo <- setdiff(b, sh)
    if (length(ao) && length(bo)) {
      pool <- c(ao, bo)
      k <- if (length(pool) == 1) pool else sample(pool, length(ao))
      S[[p[1]]] <- c(sh, k)
      S[[p[2]]] <- c(sh, setdiff(pool, k))
    }
    S
  }
  Sn <- S
  for (r in seq_len(20 * nI)) Sn <- trade(Sn) # burn-in
  for (s in seq_len(n_null)) {
    for (r in seq_len(2 * nI)) Sn <- trade(Sn) # thinning
    vn <- var_fun(Sn)
    vs <- vs + vn
    vs2 <- vs2 + vn^2
    vge <- vge + (vn >= vobs)
    st <- stat_fun(Sn)
    for (k in nm) {
      acc[[k]]$s <- acc[[k]]$s + st[[k]]
      acc[[k]]$s2 <- acc[[k]]$s2 + st[[k]]^2
      acc[[k]]$ge <- acc[[k]]$ge + (st[[k]] >= obs[[k]])
    }
    if (s %% 100 == 0) log_cat(
      "  %s: %d/%d null samples (%.1f min)\n", l, s, n_null,
      as.numeric(difftime(Sys.time(), t0, units = "mins"))
    )
  }
  ## check: curveball keeps variable popularity
  stopifnot(
    all(sort(tabulate(unlist(Sn), nV)) == sort(tabulate(unlist(S), nV))),
    all(lengths(Sn) == lengths(S))
  )
  res <- list()
  for (k in nm) {
    m <- acc[[k]]$s / n_null
    sd <- sqrt(pmax(acc[[k]]$s2 / n_null - m^2, 0))
    o <- obs[[k]][cbind(PI, PJ)]
    e <- m[cbind(PI, PJ)]
    v <- (sd[cbind(PI, PJ)])^2
    z <- (o - e) / sqrt(v)
    z[!is.finite(z)] <- NA
    p_emp <- (1 + acc[[k]]$ge[cbind(PI, PJ)]) / (1 + n_null)
    ## parametric tail from the null moments (negative binomial if over-dispersed, Poisson otherwise): the empirical p cannot go below
    ## 1/(1+n_null), which is too coarse for BH over 10^5 pairs
    mu <- pmax(e, 0.5 / n_null)
    od <- v > mu * 1.001
    p <- ifelse(od, pnbinom(o - 1, size = mu^2 / pmax(v - mu, 1e-12), mu = mu, lower.tail = FALSE),
      ppois(o - 1, mu, lower.tail = FALSE)
    )
    p[o <= 0] <- 1
    elig <- has[PI] & has[PJ]
    p[!elig] <- NA
    p_emp[!elig] <- NA
    q <- rep(NA_real_, length(p))
    q[elig] <- p.adjust(p[elig], "BH")
    lab <- if (k == "shared") paste0("shared_", l) else "ppi_links"
    res[[lab]] <- data.table(obs = o, exp = e, z = z, p_emp = p_emp, p = p, q = q)
  }
  vm <- vs / n_null
  vv <- pmax(vs2 / n_null - vm^2, 0)
  VT <- list()
  for (gg in colnames(vobs)) {
    o <- vobs[, gg]
    mu <- pmax(vm[, gg], 0.5 / n_null)
    od <- vv[, gg] > mu * 1.001
    pv <- ifelse(od, pnbinom(o - 1, size = mu^2 / pmax(vv[, gg] - mu, 1e-12), mu = mu, lower.tail = FALSE),
      ppois(o - 1, mu, lower.tail = FALSE)
    )
    pv[o <= 0] <- 1
    VT[[gg]] <- data.table(
      layer = l, variable = vars, n_diseases = tabulate(unlist(S), nV), group = gg, obs = o, exp = vm[, gg],
      ratio = o / vm[, gg], z = (o - vm[, gg]) / sqrt(vv[, gg]), p_emp = (1 + vge[, gg]) / (1 + n_null),
      p = pv
    )
  }
  VT <- rbindlist(VT)
  VT[, q := p.adjust(p, "BH"), by = group]
  list(res = res, size = size, vars = vars, S = S, vt = VT)
}

EVD <- data.table(a = U[PI], b = U[PJ], group = grp)
SIZE <- list()
SETS <- list()
VTAB <- list()
for (l in layers) {
  log_cat("curveball null for %s (%d samples)...\n", l, n_null)
  cb <- curveball_stats(l)
  SIZE[[l]] <- cb$size
  SETS[[l]] <- list(S = cb$S, vars = cb$vars)
  VTAB[[l]] <- cb$vt
  for (k in names(cb$res)) {
    r <- cb$res[[k]]
    setnames(r, paste0(k, "_", names(r)))
    EVD <- cbind(EVD, r)
  }
}
SUPP <- grep("_q$", names(EVD), value = TRUE)
EV_NAMES <- sub("_q$", "", SUPP)
for (k in EV_NAMES) EVD[, (paste0(k, "_supported")) := !is.na(get(paste0(k, "_q"))) &
  get(paste0(k, "_q")) <= QCUT & get(paste0(k, "_obs")) > 0]
EVD[, any_supported := Reduce(`|`, .SD), .SDcols = paste0(EV_NAMES, "_supported")]
EVD[, n_supported := Reduce(`+`, lapply(.SD, as.integer)), .SDcols = paste0(EV_NAMES, "_supported")]
fwrite(EVD, paste0(out_dir, "pair_evidence.txt"), sep = "\t")

#### 1b. variables over-represented among the shared variables of each group of pairs ####
VTAB <- rbindlist(VTAB)
fwrite(VTAB, paste0(out_dir, "variable_enrichment.txt"), sep = "\t")
log_cat(
  "\n################ 1b. variables shared by more REPLICATED comorbid pairs than expected under the curveball null (top 20 per layer, q <= %.2f) ################\n",
  QCUT
)
log_cat("(obs = replicated pairs sharing the variable; exp = curveball mean; same columns for Catalonia-only pairs as contrast)\n")
for (l in layers) {
  r <- VTAB[layer == l & group == "replicated" & q <= QCUT][order(p)][1:min(20, .N)]
  if (!nrow(r) || all(is.na(r$variable))) {
    log_cat("#### %s: none\n", l)
    next
  }
  cc <- VTAB[
    layer == l & group == "Catalonia only",
    .(variable, obs_cat_only = obs, exp_cat_only = exp, q_cat_only = q)
  ]
  log_cat(
    "#### %s: %d variables with q <= %.2f\n", l,
    VTAB[layer == l & group == "replicated" & q <= QCUT, .N], QCUT
  )
  log_print(sig(merge(r[, .(variable, n_diseases, obs, exp, ratio, q)], cc, by = "variable", sort = FALSE)))
}

#### 2. group comparison ####
log_cat(
  "\n################ 2. share of pairs with supported molecular evidence (q <= %.2f vs curveball) by group; OR adjusted for annotation size ################\n",
  QCUT
)
GC <- list()
for (k in c(EV_NAMES, "any")) {
  l <- if (k == "any") layers[1] else if (k == "ppi_links") "gene" else sub("^shared_", "", k)
  if (k == "any") {
    elig <- Reduce(`|`, lapply(layers, function(z) SIZE[[z]][PI] > 0 & SIZE[[z]][PJ] > 0))
    sup <- EVD$any_supported
    sA <- Reduce(`+`, lapply(layers, function(z) SIZE[[z]][PI]))
    sB <- Reduce(`+`, lapply(layers, function(z) SIZE[[z]][PJ]))
  } else {
    elig <- SIZE[[l]][PI] > 0 & SIZE[[l]][PJ] > 0
    sup <- EVD[[paste0(k, "_supported")]]
    sA <- SIZE[[l]][PI]
    sB <- SIZE[[l]][PJ]
  }
  d <- data.table(
    sup = as.integer(sup),
    g = factor(grp, levels = c("neither", "Catalonia only", "Denmark only", "replicated")), la = log1p(sA),
    lb = log1p(sB)
  )[elig]
  # share computed outside the grouped call (GForce mean gave garbage on MN5)
  sh <- d[, .(n = .N, n_supported = sum(sup)), by = g][, share := n_supported / n]
  f1 <- tryCatch(glm(sup ~ g + la + lb, data = d, family = binomial()), error = function(e) NULL)
  d2 <- copy(d)
  d2[, g := relevel(g, "Catalonia only")]
  f2 <- tryCatch(glm(sup ~ g + la + lb, data = d2, family = binomial()), error = function(e) NULL)
  orx <- function(f, term) {
    if (is.null(f)) return(c(NA, NA, NA, NA))
    s <- summary(f)$coefficients
    if (!term %in% rownames(s)) return(c(NA, NA, NA, NA))
    c(exp(s[term, 1]), exp(s[term, 1] - 1.96 * s[term, 2]), exp(s[term, 1] + 1.96 * s[term, 2]), s[term, 4])
  }
  for (gg in c("Catalonia only", "Denmark only", "replicated")) {
    o <- orx(f1, paste0("g", gg))
    GC[[length(GC) + 1]] <- data.table(
      evidence = k, comparison = paste(gg, "vs neither"), OR_adj = o[1],
      lo = o[2], hi = o[3], p = o[4]
    )
  }
  o <- orx(f2, "greplicated")
  GC[[length(GC) + 1]] <- data.table(
    evidence = k, comparison = "replicated vs Catalonia only", OR_adj = o[1],
    lo = o[2], hi = o[3], p = o[4]
  )
  log_cat("\n#### %s (eligible pairs: %d)\n", k, sum(elig))
  log_print(sig(sh[order(g)]))
}
GC <- rbindlist(GC)
fwrite(GC, paste0(out_dir, "group_comparison.txt"), sep = "\t")
log_cat("\n")
log_print(sig(GC))

#### 3. explanations of the replicated pairs ####
nmap <- NULL
if (file.exists(NAMES_F)) {
  dn <- fread(NAMES_F)
  ci <- cn(dn, c("icd10", "icd"))
  cd <- cn(dn, c("disease", "name"))
  if (!is.na(ci) && !is.na(cd)) {
    dn <- dn[, .(icd = toupper(get(ci)), nm = get(cd))][, .SD[1], by = icd]
    nmap <- setNames(dn$nm, dn$icd)
  }
}
PW <- NULL
if (pw_f != "none" && file.exists(pw_f) && "gene" %in% layers) {
  if (grepl("\\.gmt$", pw_f, ignore.case = TRUE)) {
    ln <- strsplit(readLines(pw_f), "\t")
    PW <- rbindlist(lapply(ln, function(x) if (length(x) > 2) data.table(g = toupper(x[-(1:2)]), pw = x[1])))
  } else {
    t <- fread(pw_f, header = "auto")
    PW <- data.table(g = toupper(as.character(t[[1]])), pw = as.character(t[[2]]))
  }
  gv <- SETS$gene$vars
  PW <- unique(PW[g %in% gv])
  pws <- PW[, .N, by = pw][N >= 5 & N <= 500]$pw
  PW <- PW[pw %in% pws]
  log_cat("pathways: %d with 5-500 annotated genes\n", length(pws))
  Xg <- sparseMatrix(
    i = rep(seq_len(nU), lengths(SETS$gene$S)), j = unlist(SETS$gene$S), x = 1,
    dims = c(nU, length(gv))
  )
  Pm <- sparseMatrix(i = match(PW$g, gv), j = match(PW$pw, pws), x = 1, dims = c(length(gv), length(pws)))
  K <- as.matrix(Xg %*% Pm)
  Npw <- colSums(Pm)
  Ng <- length(unique(PW$g))
  Sd <- as.numeric(Xg %*% (rowSums(Pm) > 0))
  PWP <- matrix(
    phyper(K - 1, rep(Npw, each = nU), Ng - rep(Npw, each = nU), Sd, lower.tail = FALSE), nU,
    length(pws)
  )
}
gpop <- lapply(layers, function(l) tabulate(unlist(SETS[[l]]$S), length(SETS[[l]]$vars)))
names(gpop) <- layers
fmt_vars <- function(l, ids, n = 15) {
  if (!length(ids)) return("")
  o <- ids[order(gpop[[l]][ids])][seq_len(min(n, length(ids)))]
  paste0(
    paste(sprintf("%s(%d)", SETS[[l]]$vars[o], gpop[[l]][o]), collapse = ", "),
    if (length(ids) > n) sprintf(" ...+%d", length(ids) - n) else ""
  )
}
ppi_pairs <- function(i, j, n = 10) {
  if (is.null(pp) || !"gene" %in% layers) return("")
  gv <- SETS$gene$vars
  A <- setdiff(SETS$gene$S[[i]], SETS$gene$S[[j]])
  B <- setdiff(SETS$gene$S[[j]], SETS$gene$S[[i]])
  if (!length(A) || !length(B)) return("")
  e <- pp[(a %in% gv[A] & b %in% gv[B]) | (a %in% gv[B] & b %in% gv[A])]
  if (!nrow(e)) return("")
  e[, pop := gpop$gene[match(a, gv)] + gpop$gene[match(b, gv)]]
  e <- e[order(pop)]
  paste0(
    paste(sprintf("%s-%s", e$a, e$b)[seq_len(min(n, nrow(e)))], collapse = ", "),
    if (nrow(e) > n) sprintf(" ...+%d", nrow(e) - n) else ""
  )
}
X <- EVD[group == "replicated" & any_supported == TRUE]
log_cat(
  "\n################ 3. replicated comorbidities with supported molecular evidence: %d of %d replicated pairs ################\n",
  nrow(X), sum(grp == "replicated")
)
if (nrow(X)) {
  i_ <- match(X$a, U)
  j_ <- match(X$b, U)
  X[, name_a := if (is.null(nmap)) "" else nmap[a]][, name_b := if (is.null(nmap)) "" else nmap[b]]
  for (l in layers) {
    col <- paste0("vars_shared_", l)
    X[, (col) := mapply(function(i, j) fmt_vars(l, intersect(SETS[[l]]$S[[i]], SETS[[l]]$S[[j]])), i_, j_)]
  }
  if (!is.null(pp)) X[, ppi_gene_pairs_rarest := mapply(ppi_pairs, i_, j_)]
  if (!is.null(PW)) X[, convergent_pathways := mapply(function(i, j) {
    s <- -log10(PWP[i, ]) - log10(PWP[j, ])
    ok <- which(PWP[i, ] < 0.01 & PWP[j, ] < 0.01)
    if (!length(ok)) "" else paste(pws[ok[order(-s[ok])]][seq_len(min(5, length(ok)))], collapse = " | ")
  }, i_, j_)]
  keep <- c(
    "a", "name_a", "b", "name_b", "n_supported", grep("_(obs|exp|q)$", names(X), value = TRUE),
    grep("^vars_shared_|^ppi_gene|^convergent", names(X), value = TRUE)
  )
  X[, min_q := do.call(pmin, c(lapply(.SD, function(v) fifelse(is.na(v), 1, v)), na.rm = TRUE)),
    .SDcols = paste0(EV_NAMES, "_q")
  ]
  X <- X[order(-n_supported, min_q)][, ..keep]
  fwrite(X, paste0(out_dir, "explained_replicated.txt"), sep = "\t")
  log_cat("top 25 (full table in explained_replicated.txt):\n")
  log_print(X[1:min(25, .N), .(a, name_a, b, name_b, n_supported)])
}

#### 4. complementarity of the layers (pairs not in the same ICD-10 block and without R codes) ####
let_ <- function(x) substr(x, 1, 1)
tens_ <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
EVD[, clean := !(let_(a) == let_(b) & tens_(a) == tens_(b)) & let_(a) != "R" & let_(b) != "R"]
CLIN <- layers[grepl("symptom|drug", layers, ignore.case = TRUE)]
MOLL <- setdiff(layers, CLIN)
supc <- function(l) EVD[[paste0("shared_", l, "_supported")]]
tst <- function(l) SIZE[[l]][PI] > 0 & SIZE[[l]][PJ] > 0
log_cat("\n################ 4. complementarity: what each layer explains among clean pairs (no same block, no R codes) ################\n")
log_cat(
  "molecular layers: %s | clinical layers: %s\n", paste(MOLL, collapse = ","),
  paste(CLIN, collapse = ",")
)
gene_sup <- if ("gene" %in% layers) supc("gene") else rep(FALSE, nrow(EVD))
gene_tst <- if ("gene" %in% layers) tst("gene") else rep(FALSE, nrow(EVD))
any_mol <- if (length(MOLL)) Reduce(`|`, lapply(MOLL, supc)) else rep(FALSE, nrow(EVD))
any_all <- Reduce(`|`, lapply(layers, supc))
CT <- list()
for (l in layers) {
  sl <- supc(l)
  tl <- tst(l)
  others <- setdiff(layers, l)
  oth <- if (length(others)) Reduce(`|`, lapply(others, supc)) else rep(FALSE, nrow(EVD))
  d <- data.table(
    sup = as.integer(sl),
    g = factor(grp, c("neither", "Catalonia only", "Denmark only", "replicated")),
    la = log1p(SIZE[[l]][PI]), lb = log1p(SIZE[[l]][PJ])
  )[EVD$clean & tl]
  d[, g := relevel(g, "Catalonia only")]
  f <- tryCatch(suppressWarnings(glm(sup ~ g + la + lb, data = d, family = binomial())),
    error = function(e) NULL
  )
  o <- if (is.null(f) || !"greplicated" %in% rownames(summary(f)$coefficients)) c(NA, NA, NA) else {
    cf <- summary(f)$coefficients["greplicated", ]
    exp(cf[1] + c(0, -1.96, 1.96) * cf[2])
  }
  R <- EVD$clean & grp == "replicated"
  C <- EVD$clean & grp == "Catalonia only"
  CT[[l]] <- data.table(
    layer = l, kind = if (l %in% CLIN) "clinical" else "molecular", rep_testable = sum(R & tl),
    rep_supported = sum(R & sl), rep_share = sum(R & sl) / max(1, sum(R & tl)),
    cat_only_share = sum(C & sl) / max(1, sum(C & tl)), OR_rep_vs_cat_only = o[1], lo = o[2], hi = o[3],
    rep_supported_not_gene = sum(R & sl & !gene_sup), rep_supported_only_this_layer = sum(R & sl & !oth),
    rep_testable_with_gene = sum(R & tl & gene_tst),
    rep_new_vs_gene_when_both_testable = sum(R & tl & gene_tst & sl & !gene_sup)
  )
}
CT <- rbindlist(CT)
fwrite(CT, paste0(out_dir, "complementarity_layers.txt"), sep = "\t")
log_print(sig(CT))
R <- EVD$clean & grp == "replicated"
C <- EVD$clean & grp == "Catalonia only"
log_cat(
  "\nclean replicated pairs: %d; explained by genes: %d (%.1f%%); by any molecular layer: %d (%.1f%%); by any layer incl. clinical: %d (%.1f%%)\n",
  sum(R), sum(R & gene_sup), 100 * mean(gene_sup[R]), sum(R & any_mol), 100 * mean(any_mol[R]),
  sum(R & any_all), 100 * mean(any_all[R])
)
log_cat(
  "clean Catalonia-only pairs: %d; by genes %.2f%%; by any molecular %.2f%%; by any layer %.2f%%\n",
  sum(C), 100 * mean(gene_sup[C]), 100 * mean(any_mol[C]), 100 * mean(any_all[C])
)
combo <- apply(
  sapply(layers, supc)[R & any_all, , drop = FALSE], 1,
  function(r) paste(layers[r], collapse = "+")
)
log_cat("\ncombinations of supporting layers among clean replicated pairs (UpSet counts):\n")
log_print(head(sort(table(combo), decreasing = TRUE), 25))
NG <- EVD[R & !gene_sup & any_mol]
if (nrow(NG)) {
  log_cat("\nclean replicated pairs explained by a non-gene MOLECULAR layer but not by genes: %d\n", nrow(NG))
  i_ <- match(NG$a, U)
  j_ <- match(NG$b, U)
  NG[, `:=`(name_a = if (is.null(nmap)) "" else nmap[a], name_b = if (is.null(nmap)) "" else nmap[b])]
  NG[, layers_supporting := apply(
    sapply(MOLL, function(l) NG[[paste0("shared_", l, "_supported")]]), 1,
    function(r) paste(MOLL[r], collapse = "+")
  )]
  for (l in setdiff(MOLL, "gene")) NG[
    ,
    (paste0("vars_", l)) := mapply(function(i, j) fmt_vars(
      l, intersect(SETS[[l]]$S[[i]], SETS[[l]]$S[[j]]),
      8
    ), i_, j_)
  ]
  fwrite(NG, paste0(out_dir, "explained_not_by_genes.txt"), sep = "\t")
  log_print(NG[1:min(30, .N), c(
    "a", "name_a", "b", "name_b", "layers_supporting",
    grep("^vars_", names(NG), value = TRUE)
  ), with = FALSE])
}

log_cat("\nReading guide. 2: OR_adj > 1 for 'replicated vs Catalonia only' means that robust comorbidities have more molecular support than the\n")
log_cat("Catalan-specific ones beyond annotation size and hub variables (Denmark was used to choose the layer metric, not this test's evidence).\n")
log_cat("3: variables are listed rarest first; the number in brackets is how many diseases carry that variable (low = specific).\n")
log_cat("Done in %.1f min. Outputs in %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), out_dir)
