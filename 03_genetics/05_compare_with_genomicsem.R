## Compare our LD score regression with GenomicSEM on 30 FinnGen endpoints.
##
## Usage: Rscript 05_compare_with_genomicsem.R <traits.tsv> GWAS/eur_w_ld_chr
## Requires GenomicSEM (remotes::install_github("GenomicSEM/GenomicSEM"))
## Output: MultiplexAnalysis/LDSC_validation/

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicSEM)
})
options(width = 200, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 05_compare_with_genomicsem.R <traits.tsv> <eur_w_ld_chr folder>")
LDD <- normalizePath(args[2])
GW <- dirname(dirname(args[1]))
N <- as.integer(Sys.getenv("HDML_NTRAITS", "30"))
LDSC <- Sys.getenv("HDML_LDSC_OUT", file.path(GW, "LDSC"))
out <- Sys.getenv("HDML_OUT", "MultiplexAnalysis/LDSC_validation")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out)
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

TR <- fread(args[1])
H2 <- fread(file.path(LDSC, "h2.tsv"))
RG <- fread(file.path(LDSC, "rg.tsv"))
hm3f <- Sys.getenv("HDML_HM3", "")
if (!nzchar(hm3f)) {
  cands <- c(
    file.path(LDD, "w_hm3.snplist"), file.path(LDD, "w_hm3.snplist.gz"),
    file.path(GW, "w_hm3.snplist"), file.path(GW, "w_hm3.snplist.gz")
  )
  hm3f <- cands[file.exists(cands)][1]
  if (is.na(hm3f)) stop("w_hm3.snplist not found; set HDML_HM3")
}
HM <- fread(hm3f)
setnames(HM, toupper(names(HM)))
HM <- HM[, .(SNP, A1 = toupper(A1), A2 = toupper(A2))]

#### Trait selection: evenly spaced over the ranking of h2 z ####
S <- H2[h2_z >= 2 & h2 > 0]
S <- S[phenocode %in% TR[file.exists(file)]$phenocode]
if ("code3" %in% names(S)) S <- S[order(-h2_z)][!duplicated(ifelse(is.na(code3) | code3 == "", phenocode,
  code3
))]
S <- S[order(h2_z)]
S <- S[unique(round(seq(1, nrow(S), length.out = min(N, nrow(S)))))]
K <- nrow(S)
log_cat("%d traits, h2 z from %.1f to %.1f; %d pairs\n", K, min(S$h2_z), max(S$h2_z), K * (K - 1) / 2)

#### Sumstats files in the GenomicSEM format (SNP N Z A1 A2; Z is aligned to the HapMap3 A1 allele) ####
tmp <- file.path(out, "sumstats")
dir.create(tmp, showWarnings = FALSE)
files <- character(K)
for (k in seq_len(K)) {
  r <- TR[phenocode == S$phenocode[k]][1]
  d <- fread(r$file)
  d <- HM[d, on = "SNP", nomatch = 0]
  files[k] <- file.path(tmp, paste0(r$phenocode, ".sumstats.gz"))
  fwrite(d[, .(SNP, N = as.numeric(r$neff), Z, A1, A2)], files[k], sep = "\t")
}

#### GenomicSEM ####
log_cat("running GenomicSEM::ldsc...\n")
old <- setwd(tmp)
G <- GenomicSEM::ldsc(
  traits = basename(files), sample.prev = rep(NA, K), population.prev = rep(NA, K), ld = LDD, wld = LDD,
  trait.names = paste0("t", seq_len(K)), stand = TRUE, ldsc.log = "genomicsem"
)
setwd(old)
idx <- which(lower.tri(matrix(0, K, K), diag = TRUE), arr.ind = TRUE) # order of vech, as V
mat <- function(M) M[idx]
C <- data.table(
  i = idx[, 1], j = idx[, 2], gcov_gs = mat(G$S), gcov_se_gs = sqrt(diag(G$V)),
  int_gs = mat(G$I), rg_gs = mat(G$S_Stand), rg_se_gs = sqrt(diag(G$V_Stand))
)

#### Panel h2 ####
h <- C[i == j][order(i)]
HC <- data.table(
  phenocode = S$phenocode, h2_ours = S$h2, h2_gs = h$gcov_gs, se_ours = S$h2_se,
  se_gs = h$gcov_se_gs, int_ours = S$intercept, int_gs = h$int_gs
)
fwrite(HC, file.path(out, "h2.txt"), sep = "\t")

#### Pairs ####
P <- C[i != j]
P[, `:=`(p1 = S$phenocode[j], p2 = S$phenocode[i])]
R1 <- RG[, .(p1, p2, rg, rg_se, gcov, gcov_int)]
R2 <- RG[, .(p1 = p2, p2 = p1, rg, rg_se, gcov, gcov_int)]
P <- merge(P, rbind(R1, R2), by = c("p1", "p2"))
P <- P[is.finite(rg) & is.finite(rg_gs)]
fwrite(P[, .(p1, p2,
  rg_ours = rg, rg_gs, se_ours = rg_se, se_gs = rg_se_gs, gcov_ours = gcov, gcov_gs,
  int_ours = gcov_int, int_gs
)], file.path(out, "rg.txt"), sep = "\t")

cmpf <- function(what, x, y) {
  k <- is.finite(x) & is.finite(y)
  data.table(
    quantity = what, n = sum(k), pearson = cor(x[k], y[k]), slope = unname(coef(lm(y[k] ~ x[k]))[2]),
    median_abs_diff = median(abs(x[k] - y[k])),
    max_abs_diff = max(abs(x[k] - y[k])), median_ratio_ours_over_gs = median(x[k] / y[k])
  )
}
Tb <- rbind(
  cmpf("h2", HC$h2_ours, HC$h2_gs), cmpf("h2 SE", HC$se_ours, HC$se_gs),
  cmpf("h2 intercept", HC$int_ours, HC$int_gs),
  cmpf("genetic covariance", P$gcov, P$gcov_gs), cmpf("cross-trait intercept", P$gcov_int, P$int_gs),
  cmpf("genetic correlation", P$rg, P$rg_gs), cmpf("genetic correlation SE", P$rg_se, P$rg_se_gs)
)
log_cat("\n################ agreement between our LD score regression and GenomicSEM\n")
log_print(Tb[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 4) else v)])

#### Genetic edges: apply the p cut-off that corresponds to BH q over all pairs of the main analysis ####
pa <- 2 * pnorm(-abs(RG$rg / RG$rg_se))
for (q in c(0.05, 0.001)) {
  qa <- p.adjust(pa, "BH")
  cut <- max(pa[which(qa <= q)])
  e1 <- P$rg > 0 & 2 * pnorm(-abs(P$rg / P$rg_se)) <= cut
  e2 <- P$rg_gs > 0 & 2 * pnorm(-abs(P$rg_gs / P$rg_se_gs)) <= cut
  po <- mean(e1 == e2)
  pe <- mean(e1) * mean(e2) + (1 - mean(e1)) * (1 - mean(e2))
  log_cat(
    "\nedges at the q <= %g cut-off (p <= %.2g): ours %d, GenomicSEM %d, both %d of %d pairs; agreement %.2f%%, kappa %.3f",
    q, cut, sum(e1), sum(e2), sum(e1 & e2), length(e1), 100 * po, (po - pe) / (1 - pe)
  )
}
log_cat("\n")
pdf(file.path(out, "ldsc_validation.pdf"), width = 7.2, height = 2.6)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 0.5), mgp = c(2.3, 0.7, 0), cex = 0.65)
sc <- function(x, y, m) {
  plot(x, y, pch = 16, col = "#6B9AC4AA", xlab = "This study", ylab = "GenomicSEM", main = m)
  abline(0, 1, lty = 2, col = "grey40")
}
sc(HC$h2_ours, HC$h2_gs, "Heritability")
sc(P$rg, P$rg_gs, "Genetic correlation")
sc(P$rg_se, P$rg_se_gs, "Standard error of rg")
invisible(dev.off())
unlink(files)
log_cat("\nOutputs in %s (%.1f min)\n", out, as.numeric(difftime(Sys.time(), t0, units = "mins")))
