## Do layers support replicated comorbidities more than single-cohort ones after accounting for
## study intensity and statistical power?
##
## Logistic models of a layer edge (reference: replicated pairs):
## M0 degree; M1 + literature; M2 + comorbidity degree; M3 + relative risk and number of patients;
## M4 Mantel-Haenszel matched; M5 relative risk as continuous predictor; M6 pairs never mentioned
## together. The forest plot is Supplementary Figure 6.
##
## Usage: Rscript 05_literature_and_power_controls.R <ml> <dk_file>,<cat_file>
## Options: HDML_RR_DK, HDML_RR_CAT, HDML_PMIDS, HDML_PAIR_EVIDENCE, HDML_CLEAN, HDML_MIN_CASES
## Output: MultiplexAnalysis/ReproducibilityControls_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(Matrix)
})
options(width = 220, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 05_literature_and_power_controls.R <ml> <dk_file>,<cat_file>")
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
CLEAN <- Sys.getenv("HDML_CLEAN", "1") == "1"
TAG <- Sys.getenv("HDML_OUT_TAG", "")
MIN_CASES <- as.integer(Sys.getenv("HDML_MIN_CASES", "100"))
RR_DK <- Sys.getenv("HDML_RR_DK", files[1])
RR_CAT <- Sys.getenv("HDML_RR_CAT", files[2])
PMIDS <- Sys.getenv("HDML_PMIDS", "Data/Symptoms_MK_31032025/ICD10_PMIDs.txt")
PEV <- Sys.getenv("HDML_PAIR_EVIDENCE", "MultiplexAnalysis/RobustComorbidity/pair_evidence.txt")
out_dir <- paste0("MultiplexAnalysis/ReproducibilityControls_", ml, if (nzchar(TAG)) paste0("_", TAG), "/")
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

#### Comorbidity networks (same filters as the layer recovery script) ####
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
  list(a = a[keep], b = b[keep], universe = unique(c(a, b)))
}
EPI <- lapply(files, read_como)
names(EPI) <- c("Denmark", "Catalonia")
U2 <- intersect(EPI$Denmark$universe, EPI$Catalonia$universe)
KD <- unique(pk(EPI$Denmark$a, EPI$Denmark$b))
KC <- unique(pk(EPI$Catalonia$a, EPI$Catalonia$b))
degtab <- function(k) {
  s <- tstrsplit(k, " ")
  table(c(s[[1]], s[[2]]))
}
CD_DK <- degtab(KD)
CD_CAT <- degtab(KC)

#### RR and cases per undirected pair (strongest direction when the table is directed) ####
read_rr <- function(f, lab) {
  if (!nzchar(f) || !file.exists(f)) {
    log_cat("%s: no RR table (%s)\n", lab, f)
    return(NULL)
  }
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "disease1", "a"))
  cb <- cn(d, c("disease_b", "disease2", "b"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  cl <- cn(d, c("log_rr_shrunk", "log_rr"))
  cr <- cn(d, c("rr_shrunk", "rr", "adjustedrr", "adjustedrr50", "relative_risk"))
  cc <- cn(d, c("cases_event", "caseswith", "n_events", "cases", "n", "n_ab", "count"))
  if (is.na(cc) && all(c("nwomen", "nmen") %in% tolower(names(d)))) {
    d[, n_both_sexes := as.numeric(get(names(d)[tolower(names(d)) == "nwomen"])) +
      as.numeric(get(names(d)[tolower(names(d)) == "nmen"]))]
    cc <- "n_both_sexes"
  }
  lr <- if (!is.na(cl)) as.numeric(d[[cl]]) else if (!is.na(cr)) log(as.numeric(d[[cr]])) else NULL
  if (is.null(lr)) {
    log_cat("%s: no RR column in %s (columns: %s)\n", lab, f, paste(names(d), collapse = ", "))
    return(NULL)
  }
  x <- data.table(
    kk = pk(toupper(as.character(d[[ca]])), toupper(as.character(d[[cb]]))), lrr = lr,
    cases = if (!is.na(cc)) as.numeric(d[[cc]]) else NA_real_
  )
  setnames(x, "kk", "key")
  x <- x[is.finite(lrr)][order(-lrr)][!duplicated(key)]
  log_cat(
    "%s: RR from %s (column %s, cases column %s): %d pairs\n", lab, basename(f),
    if (!is.na(cl)) cl else cr, if (!is.na(cc)) cc else "none", nrow(x)
  )
  x
}
RDK <- read_rr(RR_DK, "Denmark")
RCA <- read_rr(RR_CAT, "Catalonia")

#### Layers, degrees, testability (as the layer recovery script) ####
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
EDG <- list()
NODES <- list()
LDEG <- list()
for (i in seq_along(layers)) {
  l <- layers[i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  setnames(e, c("a", "b"))
  e <- unique(e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b])
  EDG[[l]] <- unique(pk(e$a, e$b))
  s <- tstrsplit(EDG[[l]], " ")
  LDEG[[l]] <- table(c(s[[1]], s[[2]]))
  nd <- unique(c(e$a, e$b))
  f <- ann_file(l)
  if (nzchar(f) && file.exists(f)) {
    t <- fread(f)
    nmz <- tolower(names(t))
    keep <- if ("occurrence" %in% nmz) as.numeric(t[[which(nmz == "occurrence")]]) > 0 else rep(TRUE, nrow(t))
    nd <- unique(c(nd, toupper(as.character(t[[1]])[keep])))
  }
  NODES[[l]] <- nd
}
log_cat("layers: %s\n", paste(sprintf("%s (%d edges)", layers, lengths(EDG)), collapse = ", "))
TSTK <- list()
if (file.exists(PEV)) {
  EV <- fread(PEV)
  if (all(c("shared_gene_supported", "shared_gene_q") %in% names(EV))) {
    EV[, key := pk(toupper(a), toupper(b))]
    EDG[["genes (curveball)"]] <- EV$key[EV$shared_gene_supported %in% TRUE]
    TSTK[["genes (curveball)"]] <- EV$key[!is.na(EV$shared_gene_q)]
    layers <- c(layers, "genes (curveball)")
    log_cat(
      "curveball outcome from %s: %d supported pairs of %d testable\n", PEV,
      length(EDG[["genes (curveball)"]]), length(TSTK[["genes (curveball)"]])
    )
  }
} else log_cat("no %s: curveball outcome skipped\n", PEV)

#### Comorbid pairs and covariates ####
inU <- function(k) {
  s <- tstrsplit(k, " ")
  k[s[[1]] %in% U2 & s[[2]] %in% U2]
}
P <- rbind(
  data.table(kk = intersect(inU(KD), KC), set = "Replicated"),
  data.table(kk = setdiff(inU(KD), KC), set = "Denmark only"),
  data.table(kk = setdiff(inU(KC), KD), set = "Catalonia only")
)
setnames(P, "kk", "key")
P[, c("a", "b") := tstrsplit(key, " ")]
if (CLEAN) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(P$a, 1, 1)
  l2 <- substr(P$b, 1, 1)
  P <- P[!(l1 == l2 & tn(a) == tn(b)) & l1 != "R" & l2 != "R"]
}
log_cat(
  "clean comorbid pairs among the %d diseases of both networks: %s\n", length(U2),
  paste(sprintf("%s %d", names(table(P$set)), table(P$set)), collapse = ", ")
)
g0 <- function(tab, x) {
  v <- as.numeric(tab[x])
  v[is.na(v)] <- 0
  v
}
P[, `:=`(cdk_a = g0(CD_DK, a), cdk_b = g0(CD_DK, b), cca_a = g0(CD_CAT, a), cca_b = g0(CD_CAT, b))]
if (!is.null(RDK)) P[RDK, on = "key", `:=`(lrr_dk = i.lrr, cases_dk = i.cases)]
if (!is.null(RCA)) P[RCA, on = "key", `:=`(lrr_cat = i.lrr, cases_cat = i.cases)]
for (v in c("lrr_dk", "cases_dk", "lrr_cat", "cases_cat")) if (!v %in% names(P)) P[, (v) := NA_real_]
HAS_LIT <- FALSE
if (file.exists(PMIDS)) {
  d <- fread(PMIDS, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE, quote = "")
  if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
  setnames(d, 1:2, c("icd", "pmid"))
  d <- d[!is.na(pmid) & nzchar(pmid)]
  if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = icd]
  d[, `:=`(icd = toupper(icd), pmid = gsub("[^0-9]", "", pmid))]
  d <- unique(d[nzchar(pmid) & icd %in% U2])
  ic <- sort(unique(d$icd))
  pm <- unique(d$pmid)
  X <- sparseMatrix(i = match(d$icd, ic), j = match(d$pmid, pm), x = 1, dims = c(length(ic), length(pm)))
  CO <- tcrossprod(X)
  NA_ <- setNames(diag(CO), ic)
  ia <- match(P$a, ic)
  ib <- match(P$b, ic)
  ok <- !is.na(ia) & !is.na(ib)
  P[, `:=`(art_ab = 0, art_a = 0, art_b = 0, lit_ok = ok)]
  P[ok, art_ab := CO[cbind(ia[ok], ib[ok])]]
  P[!is.na(ia), art_a := NA_[ia[!is.na(ia)]]]
  P[!is.na(ib), art_b := NA_[ib[!is.na(ib)]]]
  HAS_LIT <- TRUE
  log_cat(
    "literature: %d diseases, %d articles; median co-mentioning articles per comorbid pair %s (replicated %s, Denmark only %s, Catalonia only %s)\n",
    length(ic), length(pm), median(P$art_ab), median(P[set == "Replicated"]$art_ab),
    median(P[set == "Denmark only"]$art_ab), median(P[set == "Catalonia only"]$art_ab)
  )
} else log_cat("no %s: literature covariates skipped (M1, M2 equal M0 without them)\n", PMIDS)
for (l in layers) {
  tk <- if (!is.null(TSTK[[l]])) P$key %in% TSTK[[l]] else P$a %in% NODES[[l]] & P$b %in% NODES[[l]]
  set(P, j = paste0("t_", l), value = tk)
  set(P, j = paste0("e_", l), value = tk & P$key %in% EDG[[l]])
  dg <- if (!is.null(LDEG[[l]])) LDEG[[l]] else degtab(EDG[[l]])
  set(P, j = paste0("da_", l), value = g0(dg, P$a))
  set(P, j = paste0("db_", l), value = g0(dg, P$b))
}
if (HAS_LIT) {
  n0 <- nrow(P)
  P <- P[lit_ok == TRUE]
  log_cat(
    "literature: all models use the %d of %d comorbid pairs whose two diseases are in the article index (the others have no article counts)\n",
    nrow(P), n0
  )
  log_cat(
    "pairs never mentioned together in an article: %s\n",
    paste(
      sprintf(
        "%s %d of %d", P[, .N, by = set]$set,
        P[art_ab == 0, .N, by = set][match(P[, .N, by = set]$set, set)]$N, P[, .N, by = set]$N
      ),
      collapse = ", "
    )
  )
}
P[, litc := if (HAS_LIT) as.integer(cut(art_ab, c(-1, 0, 5, 50, Inf))) else 1L]
fwrite(P, paste0(out_dir, "pairs.txt"), sep = "\t")
log_cat("\ncovariates by set (medians):\n")
log_print(P[, .(
  n = .N, lrr_dk = median(lrr_dk, na.rm = TRUE), cases_dk = median(cases_dk, na.rm = TRUE),
  lrr_cat = median(lrr_cat, na.rm = TRUE), cases_cat = median(cases_cat, na.rm = TRUE),
  cdeg_dk = median(cdk_a + cdk_b), cdeg_cat = median(cca_a + cca_b),
  art_ab = if (HAS_LIT) median(art_ab) else NA_real_
), by = set])

#### Models ####
lit_terms <- if (HAS_LIT) " + log1p(art_ab) + log1p(art_a) + log1p(art_b)" else ""
fit_or <- function(D, form, term) {
  m <- tryCatch(suppressWarnings(glm(as.formula(form), data = D, family = binomial())),
    error = function(e) NULL
  )
  if (is.null(m) || !term %in% names(coef(m)) || is.na(coef(m)[term])) return(c(NA, NA, NA, NA))
  b <- coef(m)[term]
  se <- sqrt(diag(vcov(m)))[term]
  if (!is.finite(se) || se > 5) return(c(NA, NA, NA, NA)) # separation (no edge in one set)
  c(exp(-b), exp(-b - 1.96 * se), exp(-b + 1.96 * se), 2 * pnorm(-abs(b / se)))
} # sign flipped: Replicated vs other
mh_or <- function(y, g, s) {
  t <- table(factor(g, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE)), s)
  keep <- apply(t, 3, function(m) sum(m) > 1 && all(rowSums(m) > 0))
  t <- t[, , keep, drop = FALSE]
  if (dim(t)[3] < 2 || sum(t[, 1, ]) == 0) return(c(NA, NA, NA, NA))
  r <- tryCatch(mantelhaen.test(t), error = function(e) NULL)
  if (is.null(r) || !is.finite(r$conf.int[2]) || r$conf.int[1] <= 0) return(c(NA, NA, NA, NA))
  c(unname(r$estimate), r$conf.int[1], r$conf.int[2], r$p.value)
}
q5 <- function(x) {
  if (all(is.na(x)) || uniqueN(x[!is.na(x)]) < 2) return(rep(1L, length(x)))
  br <- unique(quantile(x, seq(0, 1, 0.2), na.rm = TRUE))
  as.integer(cut(x, br, include.lowest = TRUE))
}
RES <- list()
for (l in layers) {
  D <- P[get(paste0("t_", l)) == TRUE]
  if (!nrow(D)) next
  D[, `:=`(y = get(paste0("e_", l)), da = get(paste0("da_", l)), db = get(paste0("db_", l)))]
  D[, set := relevel(factor(set), "Replicated")]
  if (sum(D$y) < 5) {
    log_cat("%s: %d testable comorbid pairs, %d edges: skipped\n", l, nrow(D), sum(D$y))
    next
  }
  base <- "y ~ set + log1p(da) + log1p(db)"
  rr <- function(...) {
    v <- c(...)
    data.table(layer = l, OR = v[1], lo = v[2], hi = v[3], p = v[4])
  }
  add <- function(model, contrast, v, n) RES[[length(RES) + 1]] <<- cbind(
    rr(v),
    data.table(model = model, contrast = contrast, n_pairs = n)
  )
  for (ct in c("Denmark only", "Catalonia only")) {
    tm <- paste0("set", ct)
    add("M0 degree", ct, fit_or(D, base, tm), nrow(D))
    if (HAS_LIT) {
      D0 <- D[art_ab == 0]
      if (sum(D0$y) >= 5) add(
        "M6 never co-mentioned", ct,
        fit_or(D0, paste0(base, " + log1p(art_a) + log1p(art_b)"), tm), nrow(D0)
      )
    }
    add("M1 + literature", ct, fit_or(D, paste0(base, lit_terms), tm), nrow(D))
    add(
      "M2 + cohort degree", ct,
      fit_or(
        D, paste0(base, lit_terms, " + log1p(cdk_a) + log1p(cdk_b) + log1p(cca_a) + log1p(cca_b)"),
        tm
      ), nrow(D)
    )
  }
  Dd <- D[set %in% c("Replicated", "Denmark only") & is.finite(lrr_dk)]
  if (nrow(Dd) > 20 && uniqueN(Dd$set) == 2) {
    Dd[, set := droplevels(set)]
    cs <- if (all(is.na(Dd$cases_dk))) "" else " + log1p(cases_dk)"
    add(
      "M3 + RR and cases in the cohort", "Denmark only",
      fit_or(Dd[!is.na(cases_dk) | cs == ""], paste0(base, " + lrr_dk", cs, lit_terms), "setDenmark only"),
      nrow(Dd)
    )
    st <- paste(q5(Dd$lrr_dk), q5(Dd$cases_dk), q5(log1p(Dd$da) + log1p(Dd$db)), Dd$litc)
    add("M4 matched (MH)", "Denmark only", mh_or(Dd$set == "Replicated", Dd$y, st), nrow(Dd))
  }
  Dc <- D[set %in% c("Replicated", "Catalonia only") & is.finite(lrr_cat)]
  if (nrow(Dc) > 20 && uniqueN(Dc$set) == 2) {
    Dc[, set := droplevels(set)]
    cs <- if (all(is.na(Dc$cases_cat))) "" else " + log1p(cases_cat)"
    add(
      "M3 + RR and cases in the cohort", "Catalonia only",
      fit_or(
        Dc[!is.na(cases_cat) | cs == ""], paste0(base, " + lrr_cat", cs, lit_terms),
        "setCatalonia only"
      ), nrow(Dc)
    )
    st <- paste(q5(Dc$lrr_cat), q5(Dc$cases_cat), q5(log1p(Dc$da) + log1p(Dc$db)), Dc$litc)
    add("M4 matched (MH)", "Catalonia only", mh_or(Dc$set == "Replicated", Dc$y, st), nrow(Dc))
  }
  ## M5: strength in each cohort as continuous predictors (OR per unit log RR; not sign-flipped)
  Db <- D[is.finite(lrr_dk) & is.finite(lrr_cat)]
  if (nrow(Db) > 30) {
    m <- tryCatch(suppressWarnings(glm(as.formula(paste0(
      "y ~ lrr_dk + lrr_cat + log1p(da) + log1p(db)",
      lit_terms
    )), data = Db, family = binomial())), error = function(e) NULL)
    if (!is.null(m)) for (tm in c("lrr_dk", "lrr_cat")) {
      b <- coef(m)[tm]
      se <- sqrt(diag(vcov(m)))[tm]
      RES[[length(RES) + 1]] <- data.table(
        layer = l, OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
        model = "M5 continuous",
        contrast = if (tm == "lrr_dk") "per log RR Denmark" else "per log RR Catalonia", n_pairs = nrow(Db)
      )
    }
  }
}
R <- rbindlist(RES)
R <- R[!is.na(OR)]
R[, q := p.adjust(p, "BH"), by = .(model, contrast)]
fwrite(R[order(model, contrast, layer)], paste0(out_dir, "models.txt"), sep = "\t")
log_cat("\n################ Odds ratios, Replicated vs the other set (M0-M4) and per log RR (M5); BH q over layers ################\n")
W <- R[, .(layer, model, contrast,
  txt = sprintf("%.2f (%.2f-%.2f)%s", OR, lo, hi, ifelse(q <= 0.05, "*", ""))
)]
log_print(dcast(W, layer ~ model + contrast, value.var = "txt"))

#### Figure (vector PDF): forest plot of the contrasts ####
COL <- c(
  symptom = "#F6C28B", miRNA = "#A9D4EE", gene = "#9FD8B7", transcriptome = "#F4E79A",
  drugs = "#9DB4E0", microbiome = "#EFA9A0", metabolome = "#DDB3D6", methylome = "#CFCFCF",
  "genes (curveball)" = "#6FA055"
)
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome",
  "genes (curveball)" = "Genes (curveball)"
)
F <- R[model != "M5 continuous" & is.finite(lo) & is.finite(hi) & hi / lo < 1e3]
if (nrow(F)) {
  F[, `:=`(
    lab = ifelse(layer %in% names(LAB), LAB[layer], layer),
    contrast = factor(
      paste("Replicated vs", contrast),
      paste("Replicated vs", c("Denmark only", "Catalonia only"))
    ),
    model = factor(model, rev(c(
      "M0 degree", "M1 + literature", "M2 + cohort degree",
      "M3 + RR and cases in the cohort", "M4 matched (MH)", "M6 never co-mentioned"
    ))), sig = q <= 0.05
  )]
  ordl <- names(LAB)[names(LAB) %in% F$layer]
  F[, lab := factor(lab, LAB[ordl])]
  p <- ggplot(F, aes(OR, model)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
    geom_linerange(aes(xmin = lo, xmax = hi), colour = "grey40", linewidth = 0.5) +
    geom_point(aes(fill = layer, shape = sig), size = 2.3, stroke = 0.4) +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 1), guide = "none") +
    scale_fill_manual(values = COL, guide = "none") +
    scale_x_log10() +
    facet_grid(lab ~ contrast, scales = "free_x") +
    labs(
      x = "Odds ratio of a layer edge, Replicated vs the other set (log scale; filled = BH q <= 0.05)",
      y = NULL
    ) +
    theme_classic(base_size = 8.5) +
    theme(
      strip.background = element_rect(fill = "grey93", colour = NA),
      strip.text.y = element_text(angle = 0, hjust = 0), axis.text = element_text(colour = "black")
    )
  ggsave(paste0(out_dir, "forest.pdf"), p, width = 7.2, height = 1.1 + 0.62 * length(ordl), device = "pdf")
}
log_cat("\nOutputs in %s\n", out_dir)
