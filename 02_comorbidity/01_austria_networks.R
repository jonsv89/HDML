## Comorbidity networks from the Austrian hospital discharge data (2003-2014).
##
## Source: Dervic et al., Sci Data 12:215 (2025), figshare 10.6084/m9.figshare.27102553, which gives
## one 2 x 2 table per pair of ICD-10 codes and stratum. For every pair we compute the
## Cochran-Mantel-Haenszel odds ratio over strata; a pair is comorbid when OR > 1.5, p < 0.05 and at
## least 100 patients have both diagnoses (10 within an age group).
##
## Usage: Rscript 01_austria_networks.R <tables_dir> <codes_file> [out_dir=EHR/Austria]
## Options: HDML_AT_MIN_A, HDML_AT_MIN_A_AGE, HDML_AT_OR
## Output: Austria_pairs_{Male,Female,Both}.txt.gz, comorbidity_austria*.txt, edges_cooc.rds

suppressPackageStartupMessages({
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
TD <- if (length(args) >= 1 && nzchar(args[1])) sub("/$", "", args[1]) else "Data/2.ContingencyTables"
if (length(args) < 2) stop("Usage: Rscript 01_austria_networks.R <tables_dir> <codes_file> [out_dir]")
CF <- args[2]
OUT <- if (length(args) >= 3 && nzchar(args[3])) sub("/$", "", args[3]) else "EHR/Austria"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MINA <- as.numeric(Sys.getenv("HDML_AT_MIN_A", "100"))
MINA_AGE <- as.numeric(Sys.getenv("HDML_AT_MIN_A_AGE", "10"))
ORT <- as.numeric(Sys.getenv("HDML_AT_OR", "1.5"))
report <- file.path(OUT, "report.txt")
cat("", file = report)
log_cat <- function(...) {
  s <- sprintf(...)
  cat(s)
  cat(s, file = report, append = TRUE)
}
AGES <- c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79")
PER <- c("2003-04", "2005-06", "2007-08", "2009-10", "2011-12", "2013-14")

## codes: the gexf graphs of the release map node id (= row of the arrays, "diagnose_id") to the ICD-10 code; all ICD graphs are read so that
## every one of the 1,080 ids is found. A folder (Data/4.Graphs-gexffiles), a gexf file, or a plain list of codes (one per line) can be given.
codes <- {
  gx <- if (dir.exists(CF)) list.files(CF,
    pattern = "_ICD_.*\\.gexf$",
    full.names = TRUE
  ) else if (grepl("\\.gexf$", CF)) CF else character(0)
  if (length(gx)) {
    m <- rbindlist(lapply(gx, function(f) {
      x <- readLines(f, warn = FALSE)
      x <- x[grepl("<node id=", x, fixed = TRUE)]
      data.table(
        id = as.integer(sub('.*<node id="([0-9]+)".*', "\\1", x)),
        code = sub('.*label="([^"]+)".*', "\\1", x)
      )
    }))
    m <- unique(m)
    if (anyDuplicated(m$id)) stop("the same node id has different codes in the gexf files")
    log_cat(
      "codes: %d node ids (range %d-%d) from %d gexf files\n", nrow(m), min(m$id), max(m$id),
      length(gx)
    )
    v <- rep(NA_character_, max(m$id))
    v[m$id] <- m$code
    v
  } else {
    x <- readLines(CF, warn = FALSE)
    x <- trimws(gsub('"', "", sub("[,;\t].*$", "", x)))
    x <- x[nzchar(x)]
    if (!grepl("^[A-Z][0-9]{2}", x[1])) x <- x[-1]
    log_cat("codes: %d lines of %s\n", length(x), basename(CF))
    x
  }
}
codes <- toupper(substr(codes, 1, 3))
if (any(is.na(codes))) log_cat(
  "WARNING: %d array rows without a code (ids missing from the gexf files)\n",
  sum(is.na(codes))
)
log_cat(
  "first codes: %s ... last: %s\n", paste(head(codes, 5), collapse = " "),
  paste(tail(codes, 3), collapse = " ")
)

## accumulators of the Mantel-Haenszel sums for the upper-triangle pairs
new_acc <- function(n) list(
  R = numeric(n), S = numeric(n), PR = numeric(n), PSQR = numeric(n),
  QS = numeric(n), A = numeric(n), E = numeric(n), V = numeric(n)
)
add_stratum <- function(acc, a, b, c, d) {
  n <- a + b + c + d
  ok <- n > 1
  P <- (a + d) / n
  Q <- (b + c) / n
  R <- a * d / n
  S <- b * c / n
  R[!ok] <- 0
  S[!ok] <- 0
  P[!ok] <- 0
  Q[!ok] <- 0
  acc$R <- acc$R + R
  acc$S <- acc$S + S
  acc$PR <- acc$PR + P * R
  acc$PSQR <- acc$PSQR + P * S + Q * R
  acc$QS <- acc$QS + Q * S
  acc$A <- acc$A + a
  e <- ifelse(ok, (a + b) * (a + c) / n, 0)
  v <- ifelse(ok, (a + b) * (c + d) * (a + c) * (b + d) / (n^2 * (n - 1)), 0)
  acc$E <- acc$E + e
  acc$V <- acc$V + v
  acc
}
sum_acc <- function(x, y) {
  for (k in names(x)) x[[k]] <- x[[k]] + y[[k]]
  x
}
finish <- function(acc, I, J, prev, min_a) {
  or <- acc$R / acc$S
  lv <- acc$PR / (2 * acc$R^2) + acc$PSQR / (2 * acc$R * acc$S) + acc$QS / (2 * acc$S^2)
  chi <- (pmax(abs(acc$A - acc$E) - 0.5, 0))^2 / acc$V
  p <- pchisq(chi, 1, lower.tail = FALSE)
  d <- data.table(
    disease_a = pmin(codes[I], codes[J]), disease_b = pmax(codes[I], codes[J]), OR = or,
    ci_low = exp(log(or) - 1.96 * sqrt(lv)), ci_high = exp(log(or) + 1.96 * sqrt(lv)), p = p,
    cases_event = acc$A, expected = acc$E, prev_a = ifelse(codes[I] <= codes[J], prev[I], prev[J]),
    prev_b = ifelse(codes[I] <= codes[J], prev[J], prev[I])
  )
  d <- d[cases_event >= 1 & is.finite(OR)]
  d[, q := p.adjust(p, "BH")]
  d[, comorbid := OR > ORT & p < 0.05 & cases_event >= min_a]
  d
}

files <- c(
  Male = file.path(TD, "ICD_ContingencyTables_Male_Final.rds"),
  Female = file.path(TD, "ICD_ContingencyTables_Female_Final.rds")
)
ACC <- list()
ACCAGE <- list()
PREV <- list()
I <- J <- NULL
for (sx in names(files)) {
  if (!file.exists(files[sx])) {
    log_cat("missing %s\n", files[sx])
    next
  }
  tt <- readRDS(files[sx])
  dm <- dim(tt)
  log_cat("%s: array %s\n", sx, paste(dm, collapse = " x "))
  if (length(dm) != 5 || dm[1] != dm[2] || dm[5] != 4) stop("unexpected dimensions")
  if (dm[1] != length(codes)) stop(sprintf("codes file has %d codes, array has %d", length(codes), dm[1]))
  if (is.null(I)) {
    ut <- which(upper.tri(matrix(0, dm[1], dm[1])))
    I <- ((ut - 1) %% dm[1]) + 1
    J <- ((ut - 1) %/% dm[1]) + 1
  }
  acc <- new_acc(length(ut))
  accage <- lapply(seq_len(dm[4]), function(g) new_acc(length(ut)))
  pv <- numeric(dm[1])
  for (p in seq_len(dm[3])) for (g in seq_len(dm[4])) {
    a <- tt[, , p, g, 1][ut]
    b <- tt[, , p, g, 2][ut]
    c <- tt[, , p, g, 3][ut]
    d <- tt[, , p, g, 4][ut]
    acc <- add_stratum(acc, a, b, c, d)
    accage[[g]] <- add_stratum(accage[[g]], a, b, c, d)
    pv <- pv + diag(tt[, , p, g, 1])
  }
  PREVF <- Sys.getenv(
    "HDML_AT_PREV",
    file.path(dirname(TD), "1.Prevalence", "Prevalence_Sex_Age_Year_ICD.csv")
  )
  if (file.exists(PREVF)) {
    PR <- fread(PREVF)[sex == sx]
    PR[, per := match(as.character(year - (year - 2003) %% 2), as.character(seq(2003, 2013, 2)))]
    PR <- PR[!is.na(per), .(p = mean(p)), by = .(icd_code, Age_Group, per)]
    CK <- list()
    for (p in seq_len(dm[3])) for (g in seq_len(dm[4])) {
      dg <- diag(tt[, , p, g, 1])
      N <- dg + diag(tt[, , p, g, 4])
      ok <- N > 0
      CK[[length(CK) + 1]] <- data.table(icd_code = codes[ok], Age_Group = AGES[g], per = p, p_tab = dg[ok] /
        N[ok])
    }
    CK <- merge(rbindlist(CK), PR, by = c("icd_code", "Age_Group", "per"))
    CK <- CK[p_tab > 0 & p > 0]
    log_cat(
      "%s: prevalence check (diagonal of the tables vs Prevalence_Sex_Age_Year_ICD.csv, %d code x stratum values): correlation of log prevalence %.4f\n",
      sx, nrow(CK), if (nrow(CK) > 2) cor(log(CK$p_tab), log(CK$p)) else NA
    )
  }
  rm(tt)
  gc(verbose = FALSE)
  ACC[[sx]] <- acc
  ACCAGE[[sx]] <- accage
  PREV[[sx]] <- pv
  log_cat(
    "%s: %d patients with any diagnosis in the diagonal sum (prevalence counts), %d pairs with >= 1 patient with both\n",
    sx, as.integer(sum(pv)), sum(acc$A >= 1)
  )
}
if (length(ACC) == 2) {
  ACC$Both <- sum_acc(ACC$Male, ACC$Female)
  ACCAGE$Both <- Map(sum_acc, ACCAGE$Male, ACCAGE$Female)
  PREV$Both <- PREV$Male + PREV$Female
}

AGEN <- list()
for (sx in names(ACC)) {
  d <- finish(ACC[[sx]], I, J, PREV[[sx]], MINA)
  fwrite(d, file.path(OUT, sprintf("Austria_pairs_%s.txt.gz", sx)), sep = "\t")
  e <- d[comorbid == TRUE, .(disease_a, disease_b, OR, ci_low, ci_high, p, cases_event)]
  fwrite(e, file.path(OUT, sprintf(
    "comorbidity_austria%s.txt",
    if (sx == "Both") "" else paste0("_", tolower(sx))
  )), sep = "\t")
  log_cat(
    "%s, all strata: %d comorbid pairs (OR > %.1f, p < 0.05, >= %d patients with both), %d diagnoses\n",
    sx, nrow(e), ORT, MINA, uniqueN(c(e$disease_a, e$disease_b))
  )
  for (g in seq_along(ACCAGE[[sx]])) {
    x <- finish(ACCAGE[[sx]][[g]], I, J, PREV[[sx]], MINA_AGE)[comorbid == TRUE]
    if (nrow(x)) AGEN[[length(AGEN) + 1]] <- x[
      ,
      .(
        population = c(Male = "Men", Female = "Women", Both = "Combined")[sx], age_band = AGES[g],
        disease_a, disease_b, RR = OR, p, n_events = cases_event
      )
    ]
    log_cat("   %s age %s: %d comorbid pairs (>= %d patients with both)\n", sx, AGES[g], nrow(x), MINA_AGE)
  }
}
if (length(AGEN)) saveRDS(rbindlist(AGEN), file.path(OUT, "edges_cooc.rds"))
## check against the adjacency matrices of the release (same code order and same cells -> the odds ratios must agree)
ADJ <- file.path(dirname(TD), "3.AdjacencyMatrices")
for (sx in intersect(c("Male", "Female"), names(ACCAGE))) for (g in c(1, 6)) {
  f <- file.path(ADJ, sprintf("Adj_Matrix_%s_ICD_age_%d.rds", sx, g))
  if (!file.exists(f)) next
  M <- as.matrix(readRDS(f))
  storage.mode(M) <- "numeric"
  if (!all(dim(M) == length(codes))) {
    log_cat("check %s: dimensions %s, skipped\n", basename(f), paste(dim(M), collapse = "x"))
    next
  }
  x <- finish(ACCAGE[[sx]][[g]], I, J, PREV[[sx]], 0)
  ii <- match(x$disease_a, codes)
  jj <- match(x$disease_b, codes)
  x[, adj := M[cbind(ii, jj)]]
  y <- x[is.finite(adj) & adj > 0 & is.finite(OR) & OR > 0]
  log_cat(
    "check against %s: %d non-zero entries; correlation of log OR %.4f; median ratio adjacency / our OR %.3f\n",
    basename(f), nrow(y),
    if (nrow(y) > 2) cor(log(y$adj), log(y$OR)) else NA, if (nrow(y)) median(y$adj / y$OR) else NA
  )
}
log_cat("Outputs in %s\n", OUT)
