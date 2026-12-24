## Heritability and pairwise genetic correlations by LD score regression.
##
## Same estimator as LDSC in GenomicSEM (Bulik-Sullivan et al., 2015; Grotzinger et al., 2019):
## European 1000 Genomes LD scores, free intercepts, 200-block jackknife. Pairs of endpoints with
## heritability z >= 2 are written in chunks, so a stopped run can be resumed.
##
## Usage: Rscript 04_ld_score_regression.R <traits.tsv> GWAS/eur_w_ld_chr
## Options: HDML_CORES, HDML_H2Z, HDML_BLOCKS, HDML_LDSC_OUT (GWAS/LDSC; use GWAS/LDSC_UKB for UK Biobank)
## Output: h2.tsv, rg.tsv, report.txt

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
})
options(width = 200, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 04_ld_score_regression.R <traits.tsv> <eur_w_ld_chr folder>")
TR <- fread(args[1])
LDD <- args[2]
CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, min(6, detectCores() - 2))))
H2Z <- as.numeric(Sys.getenv("HDML_H2Z", "2"))
NB <- as.integer(Sys.getenv("HDML_BLOCKS", "200"))
OUTD <- Sys.getenv("HDML_LDSC_OUT", file.path(dirname(dirname(args[1])), "LDSC"))
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
report <- file.path(OUTD, "report.txt")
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

#### LD scores (also the weights) and M ####
L <- rbindlist(lapply(1:22, function(i) fread(file.path(LDD, paste0(i, ".l2.ldscore.gz")),
  select = c("CHR", "SNP", "BP", "L2")
)))
setorder(L, CHR, BP)
L <- unique(L, by = "SNP")
MT <- sum(sapply(1:22, function(i) sum(scan(file.path(LDD, paste0(i, ".l2.M_5_50")), quiet = TRUE))))
log_cat("LD scores: %d SNPs, M_5_50 = %d\n", nrow(L), MT)

#### Z matrix (SNPs x endpoints), aligned to the LD score SNP order ####
TR <- TR[file.exists(file)]
TR[, `:=`(neff = as.numeric(neff), num_cases = as.numeric(num_cases))]
K <- nrow(TR)
## Z stored as integers (Z x 10^4; 4 bytes per value instead of 8): ~2.3 GB for 500 endpoints x 1.16 M SNPs
log_cat(
  "Z matrix: %d SNPs x %d endpoints, ~%.1f GB in memory; %d cores\n", nrow(L), K, nrow(L) * K * 4 / 1e9,
  CORES
)
Z <- matrix(NA_integer_, nrow(L), K, dimnames = list(NULL, TR$phenocode))
for (k in seq_len(K)) {
  d <- fread(TR$file[k])
  i <- match(d$SNP, L$SNP)
  ok <- !is.na(i)
  cm <- max(80, 0.001 * TR$neff[k])
  ok <- ok & d$Z^2 <= cm
  Z[i[ok], k] <- as.integer(round(d$Z[ok] * 1e4))
  rm(d)
  if (k %% 50 == 0) {
    invisible(gc())
    log_cat("  loaded %d / %d endpoints\n", k, K)
  }
}
keep <- rowSums(!is.na(Z)) > 0
if (!all(keep)) {
  Z <- Z[keep, , drop = FALSE]
  L <- L[keep]
}
L2 <- L$L2
invisible(gc())
zc <- function(k, ok) Z[ok, k] / 1e4
log_cat(
  "endpoints: %d; SNPs with >= 1 endpoint: %d (%.1f min)\n", K, nrow(L),
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)

#### LDSC regression on a SNP subset with 200-block jackknife (GenomicSEM formulas) ####
## y: chi2 (h2) or Z1*Z2 (gcov); w: regression weights (normalised); returns total estimate, intercept, delete values of the slope term
blk <- function(n) {
  from <- floor(seq(1, n, length.out = NB + 1))
  b <- findInterval(seq_len(n), from[1:NB])
  b
}
reg2 <- function(y, w, l2, b, nbar) {
  x1 <- l2 * w
  x2 <- w
  yw <- y * w
  S <- rowsum(cbind(x1 * x1, x1 * x2, x2 * x2, x1 * yw, x2 * yw), b, reorder = TRUE)
  T <- colSums(S)
  sol <- function(a, bb, c, d, e) {
    det <- a * c - bb * bb
    cbind((c * d - bb * e) / det, (a * e - bb * d) / det)
  }
  tot <- sol(T[1], T[2], T[3], T[4], T[5])
  D <- sol(T[1] - S[, 1], T[2] - S[, 2], T[3] - S[, 3], T[4] - S[, 4], T[5] - S[, 5])
  ps <- NB * matrix(tot, NB, 2, byrow = TRUE) - (NB - 1) * D
  list(
    est = tot[1] / nbar * MT, int = tot[2], se = sqrt(var(ps[, 1]) / NB) / nbar * MT,
    int_se = sqrt(var(ps[, 2]) / NB), del = D[, 1] / nbar * MT
  )
}
hw <- function(chi, n, l2) {
  ta <- min(max(MT * (mean(chi) - 1) / mean(l2 * n), 0), 1)
  cc <- ta * n / MT
  sqrt(1 / (2 * (1 + cc * pmax(l2, 1))^2) / pmax(l2, 1))
}
h2_fit <- function(z, n, l2, b) {
  chi <- z^2
  iw <- hw(chi, n, l2)
  reg2(chi, iw / sum(iw), l2, b, n)
}

#### Heritability per endpoint ####
H2 <- rbindlist(lapply(seq_len(K), function(k) {
  ok <- !is.na(Z[, k])
  z <- zc(k, ok)
  n <- TR$neff[k]
  r <- h2_fit(z, n, L2[ok], blk(sum(ok)))
  data.table(
    phenocode = TR$phenocode[k], code3 = TR$code3[k], cases = TR$num_cases[k], neff = n, snps = sum(ok),
    h2 = r$est, h2_se = r$se, h2_z = r$est / r$se,
    intercept = r$int, intercept_se = r$int_se, mean_chi2 = mean(z^2), lambda_gc = median(z^2) /
      qchisq(0.5, 1)
  )
}))
fwrite(H2, file.path(OUTD, "h2.tsv"), sep = "\t")
log_cat(
  "\nheritability (observed scale, effective N): h2 z >= 2: %d, >= 4: %d of %d endpoints (%.1f min)\n",
  sum(H2$h2_z >= 2), sum(H2$h2_z >= 4), K,
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
log_print(H2[order(-h2_z)][
  1:min(10, K),
  .(phenocode, code3, cases,
    h2 = signif(h2, 3), h2_se = signif(h2_se, 2), h2_z = round(h2_z, 1),
    intercept = round(intercept, 3)
  )
])

#### Genetic correlations ####
use <- which(H2$h2_z >= H2Z & H2$h2 > 0)
PR <- if (length(use) > 1) t(combn(use, 2)) else matrix(integer(0), 0, 2)
log_cat("\npairs among the %d endpoints with h2 z >= %.1f: %d; %d cores\n", length(use), H2Z, nrow(PR), CORES)
rg_pair <- function(j, k) {
  ok <- !is.na(Z[, j]) & !is.na(Z[, k])
  z1 <- zc(j, ok)
  z2 <- zc(k, ok)
  l2 <- L2[ok]
  n1 <- TR$neff[j]
  n2 <- TR$neff[k]
  b <- blk(length(z1))
  h1 <- h2_fit(z1, n1, l2, b)
  h2 <- h2_fit(z2, n2, l2, b)
  w1 <- hw(z1^2, n1, l2)
  w2 <- hw(z2^2, n2, l2)
  wc <- (w1 + w2) / sum(w1 + w2)
  nb <- sqrt(n1 * n2)
  g <- reg2(z1 * z2, wc, l2, b, nb)
  if (h1$est <= 0 || h2$est <= 0) return(c(NA, NA, g$est, g$se, g$int, g$int_se, h1$est, h2$est, length(z1)))
  rg <- g$est / sqrt(h1$est * h2$est)
  dd <- g$del / sqrt(pmax(h1$del, 1e-12) * pmax(h2$del, 1e-12))
  ps <- NB * rg - (NB - 1) * dd
  c(rg, sqrt(var(ps) / NB), g$est, g$se, g$int, g$int_se, h1$est, h2$est, length(z1))
}
cols <- c("rg", "rg_se", "gcov", "gcov_se", "gcov_int", "gcov_int_se", "h2_1", "h2_2", "snps")
CH <- if (nrow(PR)) split(seq_len(nrow(PR)), ceiling(seq_len(nrow(PR)) / 2000)) else list()
cdir <- file.path(OUTD, "chunks")
dir.create(cdir, showWarnings = FALSE)
for (ci in seq_along(CH)) {
  f <- file.path(cdir, sprintf("rg_%04d.tsv", ci))
  if (file.exists(f)) next
  ix <- CH[[ci]]
  parts <- split(ix, cut(seq_along(ix), min(CORES, length(ix)), labels = FALSE))
  invisible(gc())
  fp <- function(p) t(sapply(p, function(i) rg_pair(PR[i, 1], PR[i, 2])))
  res <- mclapply(parts, function(p) tryCatch(fp(p), error = function(e) NULL),
    mc.cores = CORES,
    mc.preschedule = TRUE
  )
  bad <- which(sapply(res, function(x) is.null(x) || inherits(x, "try-error") || !is.matrix(x)))
  if (length(bad)) {
    log_cat(
      "  chunk %d: %d of %d parts failed (memory?); recomputed serially\n", ci, length(bad),
      length(parts)
    )
    for (bi in bad) res[[bi]] <- fp(parts[[bi]])
  }
  V <- do.call(rbind, res)
  rm(res)
  R <- data.table(p1 = TR$phenocode[PR[unlist(parts), 1]], p2 = TR$phenocode[PR[unlist(parts), 2]])
  R[, (cols) := as.data.table(V)]
  fwrite(R, f, sep = "\t")
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  log_cat("  chunk %d / %d (%.1f min elapsed)\n", ci, length(CH), el)
}
RG <- if (length(CH)) rbindlist(lapply(
  list.files(cdir, "^rg_.*tsv$", full.names = TRUE),
  fread
)) else data.table()
if (nrow(RG)) {
  RG[, `:=`(z = rg / rg_se, p = 2 * pnorm(-abs(rg / rg_se)))]
  RG[, q := p.adjust(p, "BH")]
  RG[H2, on = c(p1 = "phenocode"), code1 := i.code3]
  RG[H2, on = c(p2 = "phenocode"), code2 := i.code3]
  fwrite(RG, file.path(OUTD, "rg.tsv"), sep = "\t")
  log_cat(
    "\ngenetic correlations: %d pairs; estimable %d; BH q <= 0.05: %d (positive %d, negative %d); median |rg| %.2f; median cross-trait intercept %.3f\n",
    nrow(RG), sum(is.finite(RG$rg)), sum(RG$q <= 0.05, na.rm = TRUE),
    sum(RG$q <= 0.05 & RG$rg > 0, na.rm = TRUE), sum(RG$q <= 0.05 & RG$rg < 0, na.rm = TRUE),
    median(abs(RG$rg), na.rm = TRUE), median(RG$gcov_int, na.rm = TRUE)
  )
  log_print(RG[order(p)][
    1:min(10, .N),
    .(p1, p2, code1, code2, rg = round(rg, 2), rg_se = round(rg_se, 2), p = signif(p, 2))
  ])
}
log_cat(
  "\nOutputs in %s/ (h2.tsv, rg.tsv, report.txt) (%.1f min)\n", OUTD,
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
