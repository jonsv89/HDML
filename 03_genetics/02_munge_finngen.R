## Download the FinnGen summary statistics and keep the HapMap3 SNPs, as LDSC munge_sumstats does.
##
## Files are streamed, so the full summary statistics are never stored. Effective sample size is
## 4 / (1/cases + 1/controls). Finished endpoints are skipped on restart.
##
## Usage: Rscript 02_munge_finngen.R GWAS/finngen_selected.tsv GWAS/eur_w_ld_chr
## Options: HDML_CORES, HDML_MIN_ROWS, HDML_HM3, HDML_MUNGED, HDML_FG_EXTRA, HDML_FG_MANIFEST
## Output: GWAS/munged/<phenocode>.tsv.gz, GWAS/munged/traits.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
})
options(width = 200, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rthe interlayer step_munge_finngen.R <finngen_selected.tsv> <eur_w_ld_chr folder>")
SELF <- args[1]
LDD <- args[2]
GW <- dirname(SELF)
OUTD <- Sys.getenv("HDML_MUNGED", file.path(GW, "munged"))
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
CORES <- as.integer(Sys.getenv("HDML_CORES", "3"))
MINROWS <- as.integer(Sys.getenv("HDML_MIN_ROWS", "200000"))
logf <- file.path(OUTD, "munge_log.txt")
log_cat <- function(...) {
  s <- sprintf(...)
  cat(s)
  cat(s, file = logf, append = TRUE)
}

#### HapMap3 SNPs present in the LD scores ####
hm3f <- Sys.getenv("HDML_HM3", "")
if (!nzchar(hm3f)) {
  cands <- c(
    file.path(LDD, "w_hm3.snplist"), file.path(LDD, "w_hm3.snplist.gz"),
    file.path(GW, "w_hm3.snplist"), file.path(GW, "w_hm3.snplist.gz")
  )
  hm3f <- cands[file.exists(cands)][1]
  if (is.na(hm3f)) stop("w_hm3.snplist not found in ", LDD, " or ", GW)
}
H <- fread(hm3f)
setnames(H, toupper(names(H)))
H <- H[, .(SNP, A1 = toupper(A1), A2 = toupper(A2))]
amb <- (H$A1 == "A" & H$A2 == "T") | (H$A1 == "T" & H$A2 == "A") | (H$A1 == "C" & H$A2 == "G") |
  (H$A1 == "G" & H$A2 == "C")
H <- H[!amb]
ldf <- file.path(LDD, paste0(1:22, ".l2.ldscore.gz"))
if (!all(file.exists(ldf))) stop("LD score files 1..22.l2.ldscore.gz not found in ", LDD)
LDSNP <- unique(unlist(lapply(ldf, function(f) fread(f, select = "SNP")$SNP)))
H <- H[SNP %in% LDSNP]
setkey(H, SNP)
idf <- file.path(OUTD, "hm3_ids.txt")
fwrite(H[, .(SNP)], idf, col.names = FALSE)
log_cat("%s  HapMap3 SNPs (non-ambiguous, in the LD scores): %d\n", format(Sys.time()), nrow(H))

#### Endpoints to process ####
S <- fread(SELF)[, .(phenocode, code3, num_cases, num_controls, path_https)]
xf <- file.path(GW, "finngen_extra.tsv")
if (file.exists(xf)) {
  X <- fread(xf, colClasses = list(character = "code3"))
  if (nrow(X)) {
    log_cat("extra endpoints from %s: %s\n", xf, paste(X$phenocode, collapse = ", "))
    S <- unique(rbind(S, X[, .(phenocode, code3, num_cases, num_controls, path_https)]), by = "phenocode")
  }
}
ex <- Sys.getenv("HDML_FG_EXTRA", "")
if (nzchar(ex)) {
  M <- fread(Sys.getenv("HDML_FG_MANIFEST", file.path(GW, "finngen_R13_manifest.tsv")))
  setnames(M, tolower(names(M)))
  X <- M[
    phenocode %in% strsplit(ex, ",")[[1]],
    .(phenocode, code3 = NA_character_, num_cases, num_controls, path_https)
  ]
  log_cat("extra endpoints: %s\n", paste(X$phenocode, collapse = ", "))
  S <- unique(rbind(S, X), by = "phenocode")
}
S[, neff := 4 / (1 / num_cases + 1 / num_controls)]
todo <- S[!file.exists(file.path(OUTD, paste0(phenocode, ".tsv.gz")))]
# COVID-19 extras first, then by number of cases (most informative first if stopped early)
todo <- todo[order(!(is.na(code3) | code3 == ""), -num_cases)]
log_cat(
  "endpoints: %d, already munged: %d, to do: %d (%d in parallel)\n", nrow(S), nrow(S) - nrow(todo),
  nrow(todo), CORES
)

## awk: keeps rows whose rsid (first matching of the comma-separated rsids) is in HapMap3; output rsid ref alt beta se af_alt
AWK <- paste0(
  "awk -F'\\t' -v OFS='\\t' 'FNR==NR{h[$1]=1;next} FNR==1{for(i=1;i<=NF;i++){g=$i;sub(/^#/,\"\",g);c[g]=i}; ",
  "if(!c[\"rsids\"]||!c[\"ref\"]||!c[\"alt\"]||!c[\"beta\"]||!c[\"sebeta\"]||!c[\"af_alt\"]){print \"BADHEADER\";exit 3}; next} ",
  "{n=split($(c[\"rsids\"]),r,\",\");for(j=1;j<=n;j++) if(r[j] in h){print r[j],$(c[\"ref\"]),$(c[\"alt\"]),$(c[\"beta\"]),$(c[\"sebeta\"]),$(c[\"af_alt\"]);break}}' "
)
one <- function(i) {
  r <- todo[i]
  tmp <- file.path(OUTD, paste0(r$phenocode, ".part"))
  t1 <- Sys.time()
  for (attempt in 1:3) {
    cmd <- sprintf(
      "set -o pipefail; curl -sSL --retry 5 --retry-delay 10 '%s' | gzip -dc | %s '%s' - > '%s'",
      r$path_https, AWK, idf, tmp
    )
    st <- system2("bash", c("-c", shQuote(cmd)), stdout = FALSE, stderr = FALSE)
    nl <- if (file.exists(tmp)) length(readLines(tmp, n = MINROWS + 1)) else 0
    if (st == 0 && nl >= MINROWS) break
    Sys.sleep(30)
  }
  if (st != 0 || nl < MINROWS) {
    unlink(tmp)
    return(data.table(
      phenocode = r$phenocode, ok = FALSE, snps = 0L,
      msg = sprintf("failed (status %d, %d rows)", st, nl)
    ))
  }
  d <- fread(tmp, header = FALSE, col.names = c("SNP", "ref", "alt", "beta", "se", "af"))
  unlink(tmp)
  d <- d[is.finite(beta) & is.finite(se) & se > 0 & af >= 0.01 & af <= 0.99]
  d <- unique(d, by = "SNP")
  d <- H[d, on = "SNP", nomatch = 0]
  d[, Z := fifelse(alt == A1 & ref == A2, beta / se, fifelse(alt == A2 & ref == A1, -beta / se, NA_real_))]
  d <- d[is.finite(Z), .(SNP, Z = round(Z, 5))]
  fwrite(d, file.path(OUTD, paste0(r$phenocode, ".tsv.gz")), sep = "\t")
  data.table(
    phenocode = r$phenocode, ok = TRUE, snps = nrow(d),
    msg = sprintf("%.1f min", as.numeric(difftime(Sys.time(), t1, units = "mins")))
  )
}
t0 <- Sys.time()
R <- list()
if (nrow(todo)) {
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (CORES * 4)))
  for (ch in chunks) {
    rr <- rbindlist(mclapply(ch, one, mc.cores = CORES, mc.preschedule = FALSE))
    R[[length(R) + 1]] <- rr
    for (k in seq_len(nrow(rr))) log_cat(
      "%s  %-40s %s %d SNPs (%s)\n", format(Sys.time(), "%H:%M"),
      rr$phenocode[k], if (rr$ok[k]) "ok" else "FAILED", rr$snps[k], rr$msg[k]
    )
    done <- sum(sapply(R, nrow))
    el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
    log_cat("   %d / %d done, %.1f h elapsed, ~%.1f h left\n", done, nrow(todo), el, el / done *
      (nrow(todo) - done))
  }
}

#### Trait table (every munged endpoint) ####
S[, file := file.path(OUTD, paste0(phenocode, ".tsv.gz"))]
S <- S[file.exists(file)]
S[, snps := sapply(file, function(f) nrow(fread(f, select = "SNP")))]
fwrite(S[, .(phenocode, code3, num_cases, num_controls, neff, snps, file)], file.path(OUTD, "traits.tsv"),
  sep = "\t"
)
fl <- if (length(R)) rbindlist(R)[ok == FALSE] else data.table()
log_cat(
  "\nmunged endpoints: %d (median %d SNPs); failed in this run: %d%s\nOutput: %s/traits.tsv\n", nrow(S),
  as.integer(median(S$snps)), nrow(fl),
  if (nrow(fl)) paste0(
    " (", paste(fl$phenocode, collapse = ", "),
    "; relaunch the same command to retry)"
  ) else "", OUTD
)
