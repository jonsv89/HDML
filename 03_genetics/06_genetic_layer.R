## Genetic layer (positive genetic correlation) against comorbidity replicated across populations.
##
## A. Fold of genetic edges over rewired copies, by number of cohorts.
## B. Logistic models by pair set, number of cohorts and Austrian effect size.
## C. Which HDML layers predict the genetic layer?
## D. Concordance between FinnGen and the UK Biobank.
## E. COVID-19 against its reported post-infection conditions.
##
## Usage: Rscript 06_genetic_layer.R <ml> <dk>,<cat>,<austria> finngen=<rg.tsv>[,ukb=<rg.tsv>]
## Options: HDML_RG_Q (0.001 in the paper, 0.05 as sensitivity), HDML_PASC, HDML_PMIDS, HDML_AT_ALL,
##          HDML_NULL, HDML_CORES, HDML_CLEAN, HDML_OUT_TAG
## Output: MultiplexAnalysis/GeneticCorrelation_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
  library(parallel)
  library(Matrix)
})
options(width = 220, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 06_genetic_layer.R <ml> <dk>,<cat>,<austria> finngen=<rg.tsv>[,ukb=<file>]")
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
if (length(files) != 3) stop("give three comorbidity files: Denmark, Catalonia, Austria")
SRC <- strsplit(strsplit(args[3], ",")[[1]], "=")
SRC <- setNames(sapply(SRC, `[`, 2), sapply(SRC, `[`, 1))
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
ATALL <- Sys.getenv("HDML_AT_ALL", file.path(dirname(files[3]), "Austria_pairs_Both.txt.gz"))
PMIDS <- Sys.getenv("HDML_PMIDS", "Data/Symptoms_MK_31032025/ICD10_PMIDs.txt")
NNULL <- as.integer(Sys.getenv("HDML_NULL", "1000"))
THIN <- as.numeric(Sys.getenv("HDML_NULL_THIN", "2"))
CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, detectCores() - 1)))
CLEAN <- Sys.getenv("HDML_CLEAN", "1") == "1"
MIN_CASES <- as.integer(Sys.getenv("HDML_MIN_CASES", "100"))
TAG <- Sys.getenv("HDML_OUT_TAG", "")
QRG <- as.numeric(Sys.getenv("HDML_RG_Q", "0.05"))
COVEP <- Sys.getenv("HDML_COVID_EP", "U22_COVID19_CONFIRMED")
PASC <- Sys.getenv("HDML_PASC", "")
DROPCH <- strsplit(Sys.getenv("HDML_DROP_CHAPTERS", "O,P,S,T,V,W,X,Y,Z"), ",")[[1]]
out_dir <- paste0("MultiplexAnalysis/GeneticCorrelation_", ml, if (nzchar(TAG)) paste0("_", TAG), "/")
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
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
t0 <- Sys.time()
set.seed(1)

#### Comorbidity networks (as in the three-populations script) ####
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
      (if (is.na(ce)) TRUE else d[[ce]] >= MIN_CASES)
  }
  keep[is.na(keep)] <- FALSE
  list(k = unique(pk(a[keep], b[keep])), universe = unique(c(a, b)))
}
EPI <- lapply(files, read_como)
names(EPI) <- c("Denmark", "Catalonia", "Austria")
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
isclean <- function(a, b) !(substr(a, 1, 1) == substr(b, 1, 1) & !is.na(tn(a)) & tn(a) == tn(b)) &
  substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"

#### Genetic correlation sources ####
read_rg <- function(f, nm) {
  d <- fread(f)
  setnames(d, tolower(names(d)))
  if (all(c("code1", "code2") %in% names(d))) {
    d[, `:=`(a = toupper(code1), b = toupper(code2))]
    if (nm == "finngen" || "p1" %in% names(d)) {
      d[p1 == COVEP, a := "U07"]
      d[p2 == COVEP, b := "U07"]
    }
  } else {
    p1 <- cn(d, c("p1", "phenotype1", "trait1"))
    p2 <- cn(d, c("p2", "phenotype2", "trait2"))
    if (is.na(p1) || is.na(p2)) stop("no p1/p2 columns in ", f)
    s1 <- basename(as.character(d[[p1]]))
    s2 <- basename(as.character(d[[p2]]))
    if (any(grepl("both_sexes", s1))) {
      k <- grepl("both_sexes", s1) & grepl("both_sexes", s2)
      d <- d[k]
      s1 <- s1[k]
      s2 <- s2[k]
    }
    if ("sex" %in% names(d)) {
      k <- d$sex %in% c("both_sexes", "both")
      d <- d[k]
      s1 <- s1[k]
      s2 <- s2[k]
    }
    ext <- function(s) {
      s <- sub("^(41202|41270|icd10)[_-]", "", s, ignore.case = TRUE)
      ifelse(grepl("^[A-Z][0-9]{2}(\\.|$)", s), substr(s, 1, 3), NA_character_)
    }
    d[, `:=`(a = ext(s1), b = ext(s2))]
  }
  rgc <- cn(d, c("rg"))
  sec <- cn(d, c("rg_se", "se"))
  pc <- cn(d, c("p", "pval", "p_value"))
  d <- d[
    !is.na(a) & !is.na(b) & a != b,
    .(a, b,
      rg = as.numeric(get(rgc)), se = as.numeric(get(sec)),
      p = if (!is.na(pc)) as.numeric(get(pc)) else NA_real_
    )
  ]
  d[is.na(p), p := 2 * pnorm(-abs(rg / se))]
  d <- d[is.finite(rg) & is.finite(se) & se > 0]
  d[, key := pk(a, b)]
  setorder(d, key, se)
  d <- unique(d, by = "key")
  log_cat("%s (%s): %d pairs of ICD-10 codes, %d codes\n", nm, basename(f), nrow(d), uniqueN(c(d$a, d$b)))
  d
}
RG <- lapply(names(SRC), function(s) read_rg(SRC[[s]], s))
names(RG) <- names(SRC)

#### Diagnoses analysed: in the three networks, with a genetic estimate, outside the dropped chapters ####
U3 <- Reduce(intersect, lapply(EPI, `[[`, "universe"))
U3 <- U3[!substr(U3, 1, 1) %in% DROPCH]
log_cat(
  "diagnoses in the three networks (chapters %s dropped): %d\n", paste(DROPCH, collapse = ""),
  length(U3)
)
for (s in names(RG)) {
  RG[[s]] <- RG[[s]][a %in% U3 & b %in% U3 & (if (CLEAN) isclean(a, b) else TRUE)]
  RG[[s]][, q := p.adjust(p, "BH")]
  log_cat(
    "  %s: %d clean pairs among %d of these diagnoses; positive with q <= %.2f: %d (%.1f%%), negative: %d\n",
    s, nrow(RG[[s]]), uniqueN(c(RG[[s]]$a, RG[[s]]$b)),
    QRG, sum(RG[[s]]$rg > 0 & RG[[s]]$q <= QRG), 100 * mean(RG[[s]]$rg > 0 & RG[[s]]$q <= QRG),
    sum(RG[[s]]$rg < 0 & RG[[s]]$q <= QRG)
  )
}
GL <- lapply(RG, function(d) list(
  nodes = unique(c(d$a, d$b)), tested = d$key,
  e = d[rg > 0 & q <= QRG, .(a = pmin(a, b), b = pmax(a, b))]
))
if (length(RG) > 1) {
  kk <- Reduce(intersect, lapply(RG, `[[`, "key"))
  pos <- Reduce(intersect, lapply(RG, function(d) d[rg > 0 & q <= QRG]$key))
  s <- tstrsplit(pos, " ")
  GL[["replicated"]] <- list(
    nodes = Reduce(intersect, lapply(GL[names(RG)], `[[`, "nodes")), tested = kk,
    e = data.table(a = s[[1]], b = s[[2]])
  )
  log_cat(
    "  replicated genetic layer (positive, q <= %.2f in every source): %d of %d pairs tested in all\n",
    QRG, length(pos), length(kk)
  )
}
GN <- names(GL)

#### All clean pairs among diagnoses with a genetic estimate (comorbid or not) ####
UG <- sort(unique(unlist(lapply(GL, `[[`, "nodes"))))
cb <- t(combn(UG, 2))
keep <- if (CLEAN) isclean(cb[, 1], cb[, 2]) else rep(TRUE, nrow(cb))
P <- data.table(a = cb[keep, 1], b = cb[keep, 2])
P[, key := paste(a, b)]
P[, `:=`(D = key %in% EPI$Denmark$k, C = key %in% EPI$Catalonia$k, A = key %in% EPI$Austria$k)]
P[, n_cohorts := D + C + A]
P[, combo := fifelse(
  n_cohorts == 0, "Not comorbid",
  fifelse(n_cohorts == 3, "All three", fifelse(D & C, "Denmark + Catalonia", fifelse(
    D & A, "Denmark + Austria",
    fifelse(
      C & A, "Catalonia + Austria",
      fifelse(D, "Denmark only", fifelse(C, "Catalonia only", "Austria only"))
    )
  )))
)]
log_cat(
  "clean pairs among the %d diagnoses with a genetic estimate: %d; %s\n", length(UG), nrow(P),
  paste(sprintf("%s %d", names(table(P$combo)), table(P$combo)), collapse = ", ")
)
for (g in GN) {
  G <- GL[[g]]
  ek <- pk(G$e$a, G$e$b)
  dg <- table(c(G$e$a, G$e$b))
  g0 <- function(x) {
    v <- as.numeric(dg[x])
    v[is.na(v)] <- 0
    v
  }
  set(P, j = paste0("t_", g), value = P$key %in% G$tested)
  set(P, j = paste0("e_", g), value = P$key %in% ek)
  set(P, j = paste0("da_", g), value = g0(P$a))
  set(P, j = paste0("db_", g), value = g0(P$b))
}
for (s in names(RG)) {
  cc <- c(paste0("rg_", s), paste0("se_", s))
  P[, (cc) := NA_real_]
  P[RG[[s]], on = "key", (cc) := .(i.rg, i.se)]
}
if (length(RG) > 1) P[, `:=`(
  rg_replicated = rowMeans(as.matrix(.SD[, paste0("rg_", names(RG)), with = FALSE])),
  se_replicated = sqrt(rowSums(as.matrix(.SD[, paste0("se_", names(RG)), with = FALSE])^2)) / length(RG)
)]

#### Literature and Austrian estimates (as in the three-populations script) ####
HAS_LIT <- FALSE
if (file.exists(PMIDS)) {
  d <- fread(PMIDS, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE, quote = "")
  if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
  setnames(d, 1:2, c("icd", "pmid"))
  d <- d[!is.na(pmid) & nzchar(pmid)]
  if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = icd]
  d[, `:=`(icd = toupper(icd), pmid = gsub("[^0-9]", "", pmid))]
  d <- unique(d[nzchar(pmid) & icd %in% c(UG, "U07")])
  ic <- sort(unique(d$icd))
  pm <- unique(d$pmid)
  X <- sparseMatrix(i = match(d$icd, ic), j = match(d$pmid, pm), x = 1, dims = c(length(ic), length(pm)))
  CO <- tcrossprod(X)
  NAR <- setNames(diag(CO), ic)
  ia <- match(P$a, ic)
  ib <- match(P$b, ic)
  ok <- !is.na(ia) & !is.na(ib)
  P[, `:=`(art_ab = 0, art_a = 0, art_b = 0, lit_ok = ok)]
  P[ok, art_ab := CO[cbind(ia[ok], ib[ok])]]
  P[!is.na(ia), art_a := NAR[ia[!is.na(ia)]]]
  P[!is.na(ib), art_b := NAR[ib[!is.na(ib)]]]
  HAS_LIT <- TRUE
  log_cat("literature: %s; pairs with both diagnoses in the index: %d of %d\n", PMIDS, sum(ok), nrow(P))
} else log_cat("no %s: literature covariates skipped\n", PMIDS)
HAS_AT <- file.exists(ATALL)
if (HAS_AT) {
  AT <- fread(ATALL)
  AT[, key := pk(toupper(disease_a), toupper(disease_b))]
  P[AT, on = "key", `:=`(at_or = i.OR, at_exp = i.expected)]
}

#### HDML layers (as in the three-populations script) ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
ann_file <- function(l) {
  m <- c(
    gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
    microbiome = "ICD10_microbiome.txt",
    methylome = "ICD10_methylome.txt", transcriptome = "ICD10_transcriptome.txt",
    symptom = "ICD10_mksymptom.txt",
    drugs = if (grepl("chemblall", ml)) "ICD10_drugchembl2.txt" else if (grepl(
      "chembl",
      ml
    )) "ICD10_drugchembl.txt" else "ICD10_drug.txt"
  )
  if (l %in% names(m)) paste0(DATA, m[[l]]) else ""
}
for (i in seq_along(layers)) {
  l <- layers[i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  setnames(e, c("a", "b"))
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
  e <- unique(e[, .(a = pmin(a, b), b = pmax(a, b))])
  nd <- unique(c(e$a, e$b))
  f <- ann_file(l)
  if (nzchar(f) && file.exists(f)) {
    t <- fread(f)
    nmz <- tolower(names(t))
    kp <- if ("occurrence" %in% nmz) as.numeric(t[[which(nmz == "occurrence")]]) > 0 else rep(TRUE, nrow(t))
    nd <- unique(c(nd, toupper(as.character(t[[1]])[kp])))
  }
  dg <- table(c(e$a, e$b))
  g0 <- function(x) {
    v <- as.numeric(dg[x])
    v[is.na(v)] <- 0
    v
  }
  set(P, j = paste0("lt_", l), value = P$a %in% nd & P$b %in% nd)
  set(P, j = paste0("le_", l), value = P$key %in% paste(e$a, e$b))
  set(P, j = paste0("lda_", l), value = g0(P$a))
  set(P, j = paste0("ldb_", l), value = g0(P$b))
}
fwrite(P, paste0(out_dir, "pairs.txt"), sep = "\t")

#### A. fold over the rewired genetic layer, by cohort set ####
SETS <- list(
  "Not comorbid" = P$n_cohorts == 0, "Comorbid (>= 1 cohort)" = P$n_cohorts >= 1,
  "1 cohort" = P$n_cohorts == 1, "2 cohorts" = P$n_cohorts == 2, "3 cohorts" = P$n_cohorts == 3,
  "Replicated DK-CAT" = P$D & P$C, "Denmark only (vs Catalonia)" = P$D & !P$C,
  "Catalonia only (vs Denmark)" = P$C & !P$D
)
SETS <- c(SETS, lapply(split(seq_len(nrow(P)), P$combo), function(ix) seq_len(nrow(P)) %in%
  ix)[setdiff(unique(P$combo), "Not comorbid")])
one_layer <- function(g) {
  G <- GL[[g]]
  if (nrow(G$e) < 10) return(NULL)
  inset <- lapply(SETS, function(m) P$key[m & P[[paste0("t_", g)]]])
  obs <- sapply(inset, function(k) sum(k %in% pk(G$e$a, G$e$b)))
  tst <- sapply(inset, length)
  gr <- graph_from_data_frame(G$e, directed = FALSE, vertices = data.frame(name = G$nodes))
  ne <- ecount(gr)
  gr <- rewire(gr, with = keeping_degseq(loops = FALSE, niter = 10 * ne))
  NUL <- matrix(0, NNULL, length(SETS))
  for (r in seq_len(NNULL)) {
    gr <- rewire(gr, with = keeping_degseq(loops = FALSE, niter = max(1, round(THIN * ne))))
    el <- as_edgelist(gr, names = TRUE)
    kk <- pk(el[, 1], el[, 2])
    NUL[r, ] <- sapply(inset, function(k) sum(k %in% kk))
  }
  data.table(
    layer = g, set = names(SETS), testable = tst, obs = obs, null_mean = colMeans(NUL),
    null_lo = apply(NUL, 2, quantile, 0.025), null_hi = apply(NUL, 2, quantile, 0.975),
    p = (1 + colSums(NUL >= rep(obs, each = NNULL))) / (1 + NNULL)
  )
}
log_cat("\nrewiring: %d copies per genetic layer, %d cores...\n", NNULL, CORES)
A <- rbindlist(mclapply(GN, one_layer, mc.cores = min(CORES, length(GN)), mc.preschedule = FALSE))
A[, `:=`(recall = obs / testable, fold = obs / null_mean)]
A[, q := p.adjust(p, "BH")]
fwrite(A, paste0(out_dir, "A_fold.txt"), sep = "\t")
log_cat(
  "\n################ A. genetic-layer edges among the pairs of each set: share (fold over rewired layer; * BH q <= 0.05) (%.1f min) ################\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
log_print(dcast(A[, .(set, layer,
  v = sprintf("%d/%d=%.3f (%.2f%s)", obs, testable, recall, fold, ifelse(q <= 0.05, "*", ""))
)], set ~
  layer, value.var = "v"))

#### B. logistic models for the genetic layer ####
orr <- function(m, tm, flip = FALSE) {
  if (is.null(m) || !tm %in% names(coef(m)) || is.na(coef(m)[tm])) return(rep(NA_real_, 4))
  b <- coef(m)[tm] * (if (flip) -1 else 1)
  se <- sqrt(diag(vcov(m)))[tm]
  if (!is.finite(se) || se > 5) return(rep(NA_real_, 4))
  c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se)))
}
gl <- function(
    f, D, fam = binomial(),
    w = NULL) tryCatch(suppressWarnings(if (is.null(w)) glm(as.formula(f),
  data = D,
  family = fam
) else glm(as.formula(f), data = D, family = fam, weights = w)), error = function(e) NULL)
lit <- " + log1p(art_ab) + log1p(art_a) + log1p(art_b)"
BR <- list()
addB <- function(g, adj, contrast, v, n) BR[[length(BR) + 1]] <<- data.table(
  layer = g, adjustment = adj,
  contrast = contrast, OR = v[1], lo = v[2], hi = v[3], p = v[4], n = n
)
for (g in GN) {
  D0 <- P[get(paste0("t_", g)) == TRUE]
  D0[, `:=`(
    y = get(paste0("e_", g)), da = get(paste0("da_", g)), db = get(paste0("db_", g)),
    lse = log(get(paste0("se_", g)))
  )]
  if (sum(D0$y) < 5) next
  for (adj in c("degree + precision", if (HAS_LIT) c("+ literature", "never co-mentioned"))) {
    D <- if (adj == "degree + precision") D0 else if (adj == "+ literature") D0[lit_ok == TRUE] else D0[lit_ok == TRUE &
      art_ab == 0]
    ff <- function(term) paste0(
      "y ~ ", term, " + log1p(da) + log1p(db) + lse",
      if (adj == "+ literature") lit else if (adj == "never co-mentioned") " + log1p(art_a) + log1p(art_b)" else ""
    )
    if (sum(D$y) < 5) next
    addB(
      g, adj, "comorbid in >= 1 cohort vs not comorbid (all clean pairs)",
      orr(gl(ff("I(n_cohorts > 0)"), D), "I(n_cohorts > 0)TRUE"), nrow(D)
    )
    Dc <- D[n_cohorts > 0]
    if (sum(Dc$y) >= 5) addB(
      g, adj, "per additional cohort (comorbid pairs)",
      orr(gl(ff("n_cohorts"), Dc), "n_cohorts"), nrow(Dc)
    )
    for (st in c("Denmark only", "Catalonia only")) {
      Ds <- D[(D & C) | (if (st == "Denmark only") D & !C else C & !D)]
      Ds[, rep := D & C]
      if (sum(Ds$y) >= 5 && sum(Ds$rep) >= 5) addB(
        g, adj, paste("Replicated DK-CAT vs", st),
        orr(gl(ff("rep"), Ds), "repTRUE"), nrow(Ds)
      )
    }
    if (HAS_AT) {
      De <- Dc[is.finite(at_or) & at_or > 0 & is.finite(at_exp)]
      if (nrow(De) > 30 && sum(De$y) >= 5) addB(
        g, adj, "per unit Austrian log OR (comorbid pairs)",
        orr(gl(paste0(ff("log(at_or)"), " + log1p(at_exp)"), De), "log(at_or)"), nrow(De)
      )
    }
  }
  ## rg as a continuous outcome (inverse-variance weighted), comorbid pairs, per additional cohort
  rgv <- if (g == "replicated") "rg_replicated" else paste0("rg_", g)
  sev <- if (g == "replicated") "se_replicated" else paste0("se_", g)
  Dl <- D0[n_cohorts > 0 & is.finite(get(rgv))]
  Dl[, `:=`(rgy = pmin(pmax(get(rgv), -1.5), 1.5), wt = 1 / get(sev)^2)]
  m <- tryCatch(lm(as.formula(paste0("rgy ~ n_cohorts + log1p(da) + log1p(db)", if (HAS_LIT) lit else "")),
    data = if (HAS_LIT) Dl[lit_ok == TRUE] else Dl, weights = wt
  ), error = function(e) NULL)
  if (!is.null(m)) {
    cf <- summary(m)$coefficients
    if ("n_cohorts" %in% rownames(cf)) BR[[length(BR) + 1]] <- data.table(
      layer = g, adjustment = if (HAS_LIT) "+ literature" else "degree",
      contrast = "rg difference per additional cohort (weighted linear)", OR = cf["n_cohorts", 1],
      lo = cf["n_cohorts", 1] - 1.96 * cf["n_cohorts", 2], hi = cf["n_cohorts", 1] + 1.96 *
        cf["n_cohorts", 2], p = cf["n_cohorts", 4], n = nrow(m$model)
    )
  }
}
B <- rbindlist(BR)[!is.na(OR)]
B[, q := p.adjust(p, "BH"), by = .(adjustment, contrast)]
fwrite(B, paste0(out_dir, "B_models.txt"), sep = "\t")
log_cat("\n################ B. odds ratio of a genetic-layer edge (rg difference for the linear model); * BH q <= 0.05 over genetic layers ################\n")
log_print(dcast(B[, .(contrast, adjustment, layer,
  v = sprintf("%.2f (%.2f-%.2f)%s", OR, lo, hi, ifelse(q <= 0.05, "*", ""))
)], contrast + adjustment ~
  layer, value.var = "v"))

#### C. do the HDML layers predict the genetic layer? ####
CR <- list()
for (g in GN) for (l in layers) {
  D0 <- P[get(paste0("t_", g)) == TRUE & get(paste0("lt_", l)) == TRUE]
  D0[, `:=`(
    y = get(paste0("e_", g)), x = get(paste0("le_", l)), da = get(paste0("da_", g)),
    db = get(paste0("db_", g)), la = get(paste0("lda_", l)), lb = get(paste0("ldb_", l)),
    lse = log(get(paste0("se_", g)))
  )]
  for (sub in c("all clean pairs", "comorbid pairs")) {
    for (adj in c("degrees + precision", if (HAS_LIT) "+ literature")) {
      D <- if (sub == "comorbid pairs") D0[n_cohorts > 0] else D0
      if (adj == "+ literature") D <- D[lit_ok == TRUE]
      if (sum(D$y) < 5 || sum(D$x) < 5) next
      v <- orr(gl(paste0(
        "y ~ x + log1p(da) + log1p(db) + log1p(la) + log1p(lb) + lse",
        if (adj == "+ literature") lit else ""
      ), D), "xTRUE")
      CR[[length(CR) + 1]] <- data.table(
        genetic = g, layer = l, pairs = sub, adjustment = adj, OR = v[1],
        lo = v[2], hi = v[3], p = v[4], n = nrow(D), both = sum(D$x & D$y)
      )
    }
  }
}
C1 <- rbindlist(CR)[!is.na(OR)]
C1[, q := p.adjust(p, "BH"), by = .(genetic, pairs, adjustment)]
fwrite(C1, paste0(out_dir, "C_layers.txt"), sep = "\t")
log_cat("\n################ C. odds ratio of a genetic-layer edge for an edge in each HDML layer (* BH q <= 0.05 over layers) ################\n")
log_print(dcast(
  C1[, .(layer,
    col = paste(genetic, "|", pairs, "|", adjustment),
    v = sprintf("%.2f (%.2f-%.2f)%s", OR, lo, hi, ifelse(q <= 0.05, "*", ""))
  )], layer ~ col,
  value.var = "v"
))

#### D. concordance between sources ####
if (length(RG) > 1) {
  s1 <- names(RG)[1]
  s2 <- names(RG)[2]
  M <- merge(RG[[s1]][, .(key, rg1 = rg, se1 = se, q1 = q)], RG[[s2]][, .(key, rg2 = rg, se2 = se, q2 = q)],
    by = "key"
  )
  M[, `:=`(sig1 = q1 <= QRG, sig2 = q2 <= QRG)]
  w <- 1 / (M$se1^2 + M$se2^2)
  D1 <- data.table(
    sources = paste(s1, "vs", s2), pairs = nrow(M), pearson = cor(M$rg1, M$rg2),
    weighted = cov.wt(cbind(M$rg1, M$rg2), wt = w / sum(w), cor = TRUE)$cor[1, 2],
    sig_in_1 = sum(M$sig1), same_sign_in_2 = sum(M$sig1 & sign(M$rg1) == sign(M$rg2)),
    sig_in_both_same_sign = sum(M$sig1 & M$sig2 & sign(M$rg1) == sign(M$rg2))
  )
  fwrite(D1, paste0(out_dir, "D_concordance.txt"), sep = "\t")
  log_cat("\n################ D. concordance between sources ################\n")
  log_print(D1)
}

#### E. COVID-19 ####
E <- NULL
fg <- if ("finngen" %in% names(SRC)) fread(SRC[["finngen"]]) else NULL
if (!is.null(fg) && all(c("p1", "p2") %in% names(fg)) && any(fg$p1 == COVEP | fg$p2 == COVEP)) {
  fg <- fg[p1 == COVEP | p2 == COVEP]
  fg[, other := fifelse(p1 == COVEP, code2, code1)]
  fg <- fg[!is.na(other) & other != "U07" & is.finite(rg)]
  fg <- fg[order(rg_se)][!duplicated(other)]
  fg[, q_covid := p.adjust(p, "BH")]
  cat_k <- EPI$Catalonia$k
  fg[, comorbid_cat := pk("U07", other) %in% cat_k]
  PT <- data.table(icd10 = character(0), role = character(0), n_cohorts = integer(0))
  if (nzchar(PASC) && file.exists(PASC)) {
    pt <- fread(PASC)
    pc <- cn(pt, c("icd10", "code", "code3"))
    PT <- data.table(
      icd10 = substr(toupper(pt[[pc]]), 1, 3),
      role = if ("role" %in% names(pt)) pt$role else "sequela",
      n_cohorts = if ("n_cohorts" %in% names(pt)) as.integer(pt$n_cohorts) else 1L
    )
  }
  SQ <- PT[role == "sequela", .(n_seq = max(n_cohorts)), by = icd10]
  RF <- PT[role == "risk_factor", .(n_rf = max(n_cohorts)), by = icd10]
  fg[SQ, on = c(other = "icd10"), n_seq := i.n_seq]
  fg[RF, on = c(other = "icd10"), n_rf := i.n_rf]
  fg[is.na(n_seq), n_seq := 0L]
  fg[is.na(n_rf), n_rf := 0L]
  fg[, group := fifelse(other == "G30", "Alzheimer (G30)", fifelse(other == "G20", "Parkinson (G20)", fifelse(
    other %in% c("F00", "F01", "F02", "F03"), "Dementia (F00-F03)",
    fifelse(
      n_seq >= 2, "Post-COVID condition (>= 2 cohorts)",
      fifelse(n_seq == 1, "Post-COVID condition (1 cohort)", fifelse(
        n_rf > 0, "Long-COVID risk factor",
        fifelse(comorbid_cat, "Comorbid with U07 (Catalonia)", "Other")
      ))
    )
  )))]
  fg[, pasc := n_seq > 0]
  E <- fg[, .(other, group, comorbid_cat, n_seq, n_rf, rg, rg_se, p, q_covid)]
  fwrite(E[order(p)], paste0(out_dir, "E_covid.txt"), sep = "\t")
  log_cat(
    "\n################ E. COVID-19 (%s as U07): genetic correlation with %d diagnoses ################\n",
    COVEP, nrow(E)
  )
  wp <- function(f, d) tryCatch(wilcox.test(f, data = d)$p.value, error = function(e) NA)
  log_cat(
    "positive with q <= %.2f: %d; comorbid with U07 in Catalonia: %d (median rg %.3f) vs not comorbid (median rg %.3f); Wilcoxon p = %.2g\n",
    QRG, sum(E$rg > 0 & E$q_covid <= QRG),
    sum(E$comorbid_cat), median(E[comorbid_cat == TRUE]$rg), median(E[comorbid_cat == FALSE]$rg),
    wp(rg ~ comorbid_cat, E)
  )
  m <- gl("I(rg > 0 & q_covid <= QRG) ~ comorbid_cat + log(rg_se)", E)
  v <- orr(m, "comorbid_catTRUE")
  log_cat(
    "odds ratio of a positive rg for comorbidity with U07 (adjusted for precision): %.2f (%.2f-%.2f), p = %.2g\n",
    v[1], v[2], v[3], v[4]
  )
  if (nrow(PT)) {
    G <- E[, .(
      n = .N, median_rg = median(rg), mean_rg = weighted.mean(rg, 1 / rg_se^2),
      positive_q05 = sum(rg > 0 & q_covid <= QRG)
    ),
    by = .(set = fifelse(
      n_seq >= 2, "post-COVID, >= 2 cohorts",
      fifelse(
        n_seq == 1, "post-COVID, 1 cohort",
        fifelse(n_rf > 0, "long-COVID risk factor only", "neither")
      )
    ))
    ][order(set)]
    log_cat("by post-COVID evidence (sequelae from %s):\n", basename(PASC))
    log_print(G)
    log_cat(
      "post-COVID conditions vs others: Wilcoxon p = %.2g; trend over 0 / 1 / >= 2 cohorts (inverse-variance weighted): p = %.2g; risk factors vs neither: Wilcoxon p = %.2g\n",
      wp(rg ~ I(n_seq > 0), E),
      tryCatch(summary(lm(rg ~ pmin(n_seq, 2), data = E, weights = 1 / rg_se^2))$coefficients[2, 4],
        error = function(e) NA
      ),
      wp(rg ~ I(n_rf > 0), E[n_seq == 0])
    )
  }
  log_print(E[group != "Other" | q_covid <= QRG][order(p)][
    1:min(.N, 30),
    .(other, group, rg = round(rg, 2), rg_se = round(rg_se, 2), p = signif(p, 2), q = signif(q_covid, 2))
  ])
} else log_cat("\nno COVID-19 endpoint %s in the FinnGen genetic correlations: section E skipped\n", COVEP)

#### Figure ####
pal <- c("#8FB8DE", "#F4A582", "#A6D96A", "#C2A5CF")
Af <- A[set %in% c("Not comorbid", "1 cohort", "2 cohorts", "3 cohorts")]
Af[, set := factor(set, c("Not comorbid", "1 cohort", "2 cohorts", "3 cohorts"))]
p1 <- ggplot(Af, aes(set, recall, colour = layer, group = layer)) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(shape = q <= 0.05), size = 2.2, fill = "white") +
  geom_point(aes(y = null_mean / testable), shape = 4, size = 1.6, show.legend = FALSE) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), name = "BH q <= 0.05") +
  scale_colour_manual(values = setNames(pal[seq_along(GN)], GN), name = "Genetic layer") +
  labs(
    x = NULL, y = "Pairs with positive genetic correlation (share)",
    title = "a  Genetic correlation by number of populations with the comorbidity",
    subtitle = "x: rewired genetic layer (expected share)"
  ) +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
pl <- list(p1)
if (nrow(C1)) {
  Cf <- C1[pairs == "all clean pairs" &
    adjustment == (if (HAS_LIT) "+ literature" else "degrees + precision")]
  pl[[2]] <- ggplot(Cf, aes(OR, layer, colour = genetic)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.5), size = 0.25) +
    scale_x_log10() +
    scale_colour_manual(values = setNames(pal[seq_along(GN)], GN), name = "Genetic layer") +
    labs(
      x = "Odds ratio of a genetic-layer edge (log scale)", y = NULL,
      title = "b  HDML layers that predict genetic correlation",
      subtitle = paste(
        "All clean pairs; adjusted for degrees, precision",
        if (HAS_LIT) "and literature" else ""
      )
    ) +
    theme_bw(base_size = 8) +
    theme(legend.position = "bottom")
}
if (!is.null(E)) {
  Ef <- E[group != "Other"]
  if (nrow(Ef)) pl[[length(pl) + 1]] <- ggplot(Ef[order(rg)], aes(rg, reorder(other, rg), colour = group)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(xmin = rg - 1.96 * rg_se, xmax = rg + 1.96 * rg_se), size = 0.2) +
    labs(x = "Genetic correlation with COVID-19 (FinnGen)", y = NULL, title = "c  COVID-19") +
    theme_bw(base_size = 7) +
    theme(legend.position = "bottom")
}
pdf(paste0(out_dir, "genetic_correlation.pdf"), width = 7.2, height = 4.2)
for (p in pl) print(p)
invisible(dev.off())
log_cat("\nOutputs in %s (%.1f min)\n", out_dir, as.numeric(difftime(Sys.time(), t0, units = "mins")))
