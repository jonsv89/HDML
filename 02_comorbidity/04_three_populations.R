## Support of the layers for comorbidities found in one, two or three populations
## (Denmark, Catalonia, Austria).
##
## A. Fold over rewired layers by number and combination of populations.
## B. Logistic models of a layer edge per additional population, adjusted for degree and literature.
## C. Austrian effect size as a continuous predictor.
##
## Usage: Rscript 04_three_populations.R <ml> <dk_file>,<cat_file>,<austria_file>
## Options: HDML_AT_ALL, HDML_PMIDS, HDML_NULL (1000), HDML_CORES, HDML_CLEAN, HDML_OUT_TAG
## Output: MultiplexAnalysis/ThreeCohorts_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
  library(parallel)
  library(Matrix)
})
options(width = 220, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 04_three_populations.R <ml> <dk_file>,<cat_file>,<austria_file>")
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
if (length(files) != 3) stop("give three comorbidity files: Denmark, Catalonia, Austria")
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
out_dir <- paste0("MultiplexAnalysis/ThreeCohorts_", ml, if (nzchar(TAG)) paste0("_", TAG), "/")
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

#### Comorbidity networks (filters of the layer recovery script for raw Catalan tables) ####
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
U3 <- Reduce(intersect, lapply(EPI, `[[`, "universe"))
log_cat(
  "networks: %s; diagnoses in the three: %d\n",
  paste(sprintf(
    "%s %d pairs / %d diagnoses", names(EPI), sapply(EPI, function(e) length(e$k)),
    sapply(EPI, function(e) length(e$universe))
  ), collapse = "; "), length(U3)
)
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
isclean <- function(a, b) !(substr(a, 1, 1) == substr(b, 1, 1) & !is.na(tn(a)) & tn(a) == tn(b)) &
  substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"
allk <- unique(unlist(lapply(EPI, `[[`, "k")))
s <- tstrsplit(allk, " ")
keep <- s[[1]] %in% U3 & s[[2]] %in% U3 & (if (CLEAN) isclean(s[[1]], s[[2]]) else TRUE)
P <- data.table(kk = allk[keep])
setnames(P, "kk", "key")
P[, c("a", "b") := tstrsplit(key, " ")]
P[, `:=`(D = key %in% EPI$Denmark$k, C = key %in% EPI$Catalonia$k, A = key %in% EPI$Austria$k)]
P[, n_cohorts := D + C + A]
P[, combo := fifelse(
  n_cohorts == 3, "All three",
  fifelse(D & C, "Denmark + Catalonia", fifelse(D & A, "Denmark + Austria", fifelse(
    C & A, "Catalonia + Austria",
    fifelse(D, "Denmark only", fifelse(C, "Catalonia only", "Austria only"))
  )))
)]
log_cat(
  "clean comorbid pairs among the %d diagnoses: %s\n", length(U3),
  paste(sprintf("%s %d", names(table(P$combo)), table(P$combo)), collapse = ", ")
)

#### Austrian estimates for every pair (power and continuous concordance) ####
HAS_AT <- file.exists(ATALL)
if (HAS_AT) {
  AT <- fread(ATALL)
  AT[, key := pk(toupper(disease_a), toupper(disease_b))]
  P[AT, on = "key", `:=`(
    at_or = i.OR, at_lo = i.ci_low, at_hi = i.ci_high, at_exp = i.expected,
    at_cases = i.cases_event
  )]
  log_cat(
    "Austrian estimates (%s): %d pairs; with an estimate among the comorbid pairs: %d of %d\n",
    basename(ATALL), nrow(AT), sum(!is.na(P$at_or)), nrow(P)
  )
} else log_cat("no %s: part C skipped\n", ATALL)
HAS_LIT <- FALSE
if (file.exists(PMIDS)) {
  d <- fread(PMIDS, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE, quote = "")
  if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
  setnames(d, 1:2, c("icd", "pmid"))
  d <- d[!is.na(pmid) & nzchar(pmid)]
  if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = icd]
  d[, `:=`(icd = toupper(icd), pmid = gsub("[^0-9]", "", pmid))]
  d <- unique(d[nzchar(pmid) & icd %in% U3])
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
  log_cat("literature covariates from %s\n", PMIDS)
} else log_cat("no %s: literature covariates skipped\n", PMIDS)

#### Layers ####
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
LE <- list()
NODES <- list()
for (i in seq_along(layers)) {
  l <- layers[i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  setnames(e, c("a", "b"))
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
  LE[[l]] <- unique(e[, .(a = pmin(a, b), b = pmax(a, b))])
  nd <- unique(c(e$a, e$b))
  f <- ann_file(l)
  if (nzchar(f) && file.exists(f)) {
    t <- fread(f)
    nmz <- tolower(names(t))
    kp <- if ("occurrence" %in% nmz) as.numeric(t[[which(nmz == "occurrence")]]) > 0 else rep(TRUE, nrow(t))
    nd <- unique(c(nd, toupper(as.character(t[[1]])[kp])))
  }
  NODES[[l]] <- nd
}
g0 <- function(tab, x) {
  v <- as.numeric(tab[x])
  v[is.na(v)] <- 0
  v
}
for (l in layers) {
  ek <- pk(LE[[l]]$a, LE[[l]]$b)
  dg <- table(c(LE[[l]]$a, LE[[l]]$b))
  set(P, j = paste0("t_", l), value = P$a %in% NODES[[l]] & P$b %in% NODES[[l]])
  set(P, j = paste0("e_", l), value = P$key %in% ek)
  set(P, j = paste0("da_", l), value = g0(dg, P$a))
  set(P, j = paste0("db_", l), value = g0(dg, P$b))
}
fwrite(P, paste0(out_dir, "pairs.txt"), sep = "\t")

#### A. rewired null by set ####
SETS <- c(
  list("3 cohorts" = P$n_cohorts == 3, "2 cohorts" = P$n_cohorts == 2, "1 cohort" = P$n_cohorts == 1),
  lapply(split(seq_len(nrow(P)), P$combo), function(ix) seq_len(nrow(P)) %in% ix)
)
one_layer <- function(l) {
  inset <- lapply(SETS, function(m) P$key[m])
  obs <- sapply(inset, function(k) sum(k %in% pk(LE[[l]]$a, LE[[l]]$b)))
  tst <- sapply(SETS, function(m) sum(m & P[[paste0("t_", l)]]))
  g <- graph_from_data_frame(LE[[l]], directed = FALSE)
  ne <- ecount(g)
  g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = 10 * ne))
  NUL <- matrix(0, NNULL, length(SETS))
  for (r in seq_len(NNULL)) {
    g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = max(1, round(THIN * ne))))
    el <- as_edgelist(g, names = TRUE)
    kk <- pk(el[, 1], el[, 2])
    NUL[r, ] <- sapply(inset, function(k) sum(k %in% kk))
  }
  data.table(
    layer = l, set = names(SETS), testable = tst, obs = obs, null_mean = colMeans(NUL),
    null_sd = apply(NUL, 2, sd), null_lo = apply(NUL, 2, quantile, 0.025),
    null_hi = apply(NUL, 2, quantile, 0.975), p = (1 + colSums(NUL >= rep(obs, each = NNULL))) / (1 + NNULL)
  )
}
log_cat("rewiring: %d copies per layer, %d cores...\n", NNULL, CORES)
A <- rbindlist(mclapply(layers, one_layer, mc.cores = CORES, mc.preschedule = FALSE))
A[, `:=`(recall = obs / testable, fold = obs / null_mean, z = (obs - null_mean) / null_sd)]
A[, q := p.adjust(p, "BH")]
fwrite(A, paste0(out_dir, "A_fold_by_set.txt"), sep = "\t")
log_cat(
  "\n################ A. fold over the rewired layer (* BH q <= 0.05) (%.1f min) ################\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
log_print(dcast(A[, .(layer, set, v = sprintf("%.2f%s", fold, ifelse(q <= 0.05, "*", "")))], layer ~ set,
  value.var = "v"
))

#### B. logistic models ####
lit <- if (HAS_LIT) " + log1p(art_ab) + log1p(art_a) + log1p(art_b)" else ""
orr <- function(m, tm, flip = FALSE) {
  if (is.null(m) || !tm %in% names(coef(m)) || is.na(coef(m)[tm])) return(rep(NA_real_, 4))
  b <- coef(m)[tm] * (if (flip) -1 else 1)
  se <- sqrt(diag(vcov(m)))[tm]
  if (!is.finite(se) || se > 5) return(rep(NA_real_, 4))
  c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se)))
}
gl <- function(f, D) tryCatch(suppressWarnings(glm(as.formula(f), data = D, family = binomial())),
  error = function(e) NULL
)
BR <- list()
for (l in layers) {
  D <- P[get(paste0("t_", l)) == TRUE]
  D[, `:=`(y = get(paste0("e_", l)), da = get(paste0("da_", l)), db = get(paste0("db_", l)))]
  if (sum(D$y) < 5) next
  Dall <- D
  b0 <- "y ~ %s + log1p(da) + log1p(db)"
  for (adj in c("degree", if (HAS_LIT) c("degree + literature", "never co-mentioned"))) {
    ff <- function(term) paste0(
      sprintf(b0, term),
      if (adj == "degree") "" else if (adj == "never co-mentioned") " + log1p(art_a) + log1p(art_b)" else lit
    )
    D <- if (adj == "degree") D else if (adj == "degree + literature") Dall[lit_ok == TRUE] else Dall[lit_ok == TRUE &
      art_ab == 0]
    if (sum(D$y) < 5) next
    v <- orr(gl(ff("n_cohorts"), D), "n_cohorts")
    BR[[length(BR) + 1]] <- data.table(
      layer = l, adjustment = adj, contrast = "per additional cohort",
      OR = v[1], lo = v[2], hi = v[3], p = v[4], n = nrow(D)
    )
    D2 <- D[n_cohorts == 2]
    if (uniqueN(D2$combo) > 1 && "Denmark + Austria" %in% D2$combo && sum(D2$y) >= 5) {
      D2[, combo := relevel(factor(combo), "Denmark + Austria")]
      m <- gl(ff("combo"), D2)
      for (ct in setdiff(levels(D2$combo), "Denmark + Austria")) {
        v <- orr(m, paste0("combo", ct), flip = TRUE)
        BR[[length(BR) + 1]] <- data.table(
          layer = l, adjustment = adj,
          contrast = paste("Denmark + Austria (hospital) vs", ct), OR = v[1], lo = v[2], hi = v[3],
          p = v[4], n = nrow(D2)
        )
      }
    }
  }
}
B <- rbindlist(BR)[!is.na(OR)]
B[, q := p.adjust(p, "BH"), by = .(adjustment, contrast)]
fwrite(B, paste0(out_dir, "B_models.txt"), sep = "\t")
log_cat("\n################ B. odds ratio of a layer edge (* BH q <= 0.05 over layers) ################\n")
log_print(dcast(
  B[, .(layer,
    col = paste(contrast, "|", adjustment),
    v = sprintf("%.2f (%.2f-%.2f)%s", OR, lo, hi, ifelse(q <= 0.05, "*", ""))
  )], layer ~ col,
  value.var = "v"
))

#### C. Austrian effect size ####
if (HAS_AT) {
  CR <- list()
  ST <- list()
  for (l in layers) {
    D <- P[get(paste0("t_", l)) == TRUE & (D | C)]
    D[, `:=`(y = get(paste0("e_", l)), da = get(paste0("da_", l)), db = get(paste0("db_", l)))]
    De <- D[is.finite(at_or) & at_or > 0 & is.finite(at_exp)]
    if (HAS_LIT) De <- De[lit_ok == TRUE]
    if (nrow(De) > 30 && sum(De$y) >= 5) {
      v <- orr(gl(paste0("y ~ log(at_or) + log1p(at_exp) + log1p(da) + log1p(db)", lit), De), "log(at_or)")
      CR[[length(CR) + 1]] <- data.table(
        layer = l,
        contrast = "per unit Austrian log OR (pairs comorbid in Denmark or Catalonia)", OR = v[1],
        lo = v[2], hi = v[3], p = v[4], n = nrow(De)
      )
    }
    for (st in c("Denmark only", "Catalonia only")) {
      X <- D[combo == st | (st == "Denmark only" & combo == "Denmark + Austria") |
        (st == "Catalonia only" & combo == "Catalonia + Austria")]
      X[, at_status := fifelse(
        A, "comorbid in Austria",
        fifelse(is.na(at_or), "no Austrian estimate (rare)", fifelse(
          at_or > 1 & at_lo > 1, "OR > 1, not comorbid",
          fifelse(at_hi < 1.5, "absent with power (upper 95% < 1.5)", "inconclusive")
        ))
      )]
      ST[[length(ST) + 1]] <- X[, .(n = .N, edges = sum(y), rate = mean(y)), by = at_status][
        ,
        `:=`(layer = l, set = sub(" only", "", st))
      ]
    }
  }
  C1 <- rbindlist(CR)
  if (nrow(C1)) {
    C1[, q := p.adjust(p, "BH")]
    fwrite(C1, paste0(out_dir, "C_austria_continuous.txt"), sep = "\t")
    log_cat("\n################ C. Austrian effect size as a continuous predictor ################\n")
    log_print(C1[, .(layer, OR = sprintf("%.2f (%.2f-%.2f)", OR, lo, hi), q = signif(q, 2), n)])
  }
  C2 <- rbindlist(ST)
  fwrite(C2, paste0(out_dir, "C_austria_status.txt"), sep = "\t")
  log_cat("\nlayer edge rate of the pairs comorbid in Denmark (or Catalonia) but not in the other, by their Austrian estimate:\n")
  log_print(dcast(C2[, .(layer, set, at_status, v = sprintf("%.3f (n=%d)", rate, n))], layer + set ~
    at_status, value.var = "v"))
}

#### Figure (vector PDF) ####
COL <- c(
  symptom = "#F6C28B", miRNA = "#A9D4EE", gene = "#9FD8B7", transcriptome = "#F4E79A",
  drugs = "#9DB4E0", microbiome = "#EFA9A0", metabolome = "#DDB3D6", methylome = "#CFCFCF"
)
DARK <- c(
  symptom = "#D9893A", miRNA = "#4F95C2", gene = "#3F9B6A", transcriptome = "#BFA92E",
  drugs = "#4C6FB5", microbiome = "#C9645A", metabolome = "#A86A9E", methylome = "#8A8A8A"
)
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
G <- A[set %in% c("1 cohort", "2 cohorts", "3 cohorts") & null_mean > 0][, `:=`(
  set = factor(set, c("1 cohort", "2 cohorts", "3 cohorts")), sig = q <= 0.05,
  lab = factor(ifelse(layer %in% names(LAB), LAB[layer], layer), LAB[names(LAB) %in% layer])
)]
p <- ggplot(G, aes(set, fold, group = layer, colour = layer)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(aes(fill = layer, shape = sig), size = 2.4, stroke = 0.5) +
  scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 1), guide = "none") +
  scale_colour_manual(values = DARK, labels = LAB, name = NULL) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_y_log10() +
  labs(
    x = "Populations in which the pair is comorbid (Denmark, Catalonia, Austria)",
    y = "Fold over rewired layer (log scale)", caption = "Filled symbols: BH q <= 0.05"
  ) +
  theme_classic(base_size = 9) +
  theme(legend.position = "right", axis.text = element_text(colour = "black", size = 8.5))
ggsave(paste0(out_dir, "three_cohorts.pdf"), p, width = 5.5, height = 3.6, device = "pdf")
log_cat("\nOutputs in %s (%.1f min)\n", out_dir, as.numeric(difftime(Sys.time(), t0, units = "mins")))
