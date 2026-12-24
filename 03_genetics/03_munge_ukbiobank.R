## The same for the UK Biobank (Neale Lab round 2, ICD-10 three-character diagnoses).
##
## Usage: Rscript 03_munge_ukbiobank.R <file_manifest.xlsx> GWAS/eur_w_ld_chr <dk>,<cat>,<austria>
## Options: HDML_CORES, HDML_UKB_MIN_CASES, HDML_MIN_ROWS, HDML_HM3
## Output: GWAS/UKB/munged/

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
  library(readxl)
})
options(width = 200, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 03_munge_ukbiobank.R <Neale manifest .xlsx> <eur_w_ld_chr folder> <comorbidity files, comma-separated>")
MANX <- args[1]
LDD <- args[2]
files <- strsplit(args[3], ",")[[1]]
UKD <- dirname(MANX)
OUTD <- file.path(UKD, "munged")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
CORES <- as.integer(Sys.getenv("HDML_CORES", "3"))
MINC <- as.integer(Sys.getenv("HDML_UKB_MIN_CASES", "1000"))
MINROWS <- as.integer(Sys.getenv("HDML_MIN_ROWS", "200000"))
BASE <- Sys.getenv("HDML_UKB_BASE", "https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2")
logf <- file.path(OUTD, "munge_log.txt")
log_cat <- function(...) {
  s <- sprintf(...)
  cat(s)
  cat(s, file = logf, append = TRUE)
}
sh <- function(cmd) system2("bash", c("-c", shQuote(paste("set -o pipefail;", cmd))),
  stdout = FALSE,
  stderr = FALSE
)

#### HapMap3 SNPs in the LD scores (as for FinnGen) ####
hm3f <- Sys.getenv("HDML_HM3", "")
if (!nzchar(hm3f)) {
  cands <- c(
    file.path(LDD, "w_hm3.snplist"), file.path(LDD, "w_hm3.snplist.gz"),
    file.path(dirname(LDD), "w_hm3.snplist"), file.path(dirname(LDD), "w_hm3.snplist.gz")
  )
  hm3f <- cands[file.exists(cands)][1]
  if (is.na(hm3f)) stop("w_hm3.snplist not found")
}
H <- fread(hm3f)
setnames(H, toupper(names(H)))
H <- H[, .(SNP, A1 = toupper(A1), A2 = toupper(A2))]
H <- H[!((A1 == "A" & A2 == "T") | (A1 == "T" & A2 == "A") | (A1 == "C" & A2 == "G") |
  (A1 == "G" & A2 == "C"))]
LDSNP <- unique(unlist(lapply(
  file.path(LDD, paste0(1:22, ".l2.ldscore.gz")),
  function(f) fread(f, select = "SNP")$SNP
)))
H <- H[SNP %in% LDSNP]
log_cat("%s  HapMap3 SNPs (non-ambiguous, in the LD scores): %d\n", format(Sys.time()), nrow(H))

#### 1. variant ids of the HapMap3 SNPs (Neale variants.tsv.bgz, streamed once) ####
vf <- file.path(UKD, "hm3_variants.tsv.gz")
if (!file.exists(vf)) {
  idf <- file.path(OUTD, "hm3_rsids.txt")
  fwrite(H[, .(SNP)], idf, col.names = FALSE)
  tmp <- paste0(vf, ".part")
  awk <- paste0("awk -F'\\t' -v OFS='\\t' 'FNR==NR{h[$1]=1;next} FNR==1{for(i=1;i<=NF;i++)c[$i]=i; if(!c[\"variant\"]||!c[\"rsid\"]){print \"BADHEADER\";exit 3}; next} ($(c[\"rsid\"]) in h){print $(c[\"variant\"]),$(c[\"rsid\"])}' ")
  log_cat("downloading variants.tsv.bgz (once, ~1 GB streamed)...\n")
  st <- sh(sprintf(
    "curl -sSL --retry 5 '%s/annotations/variants.tsv.bgz' | gzip -dc | %s '%s' - | gzip > '%s'",
    BASE, awk, idf, tmp
  ))
  if (st != 0) stop("variants.tsv.bgz download failed (status ", st, "); relaunch")
  invisible(file.rename(tmp, vf))
}
V <- fread(vf, header = FALSE, col.names = c("variant", "SNP"))
V[, c("chr", "pos", "ref", "alt") := tstrsplit(variant, ":", fixed = TRUE)]
V <- H[V, on = "SNP", nomatch = 0]
V <- V[(alt == A1 & ref == A2) | (alt == A2 & ref == A1)]
V[, sgn := fifelse(alt == A1, 1, -1)]
V <- unique(V, by = "variant")
vid <- file.path(OUTD, "hm3_variant_ids.txt")
fwrite(V[, .(variant)], vid, col.names = FALSE)
setkey(V, variant)
log_cat("HapMap3 SNPs with a Neale variant id and matching alleles: %d\n", nrow(V))

#### 2. phenotypes: ICD-10 codes of the networks, both sexes, cases ####
M <- as.data.table(read_excel(MANX, sheet = "Manifest 201807", col_types = "text"))
fc <- grep("^file$", names(M), ignore.case = TRUE, value = TRUE)[1]
M <- data.table(file = M[[fc]])[grepl("\\.gwas\\.imputed_v3\\.both_sexes\\.tsv\\.bgz$", file)]
M[, code := sub("\\.gwas\\..*$", "", file)]
M <- M[grepl("^[A-Z][0-9]{2}$", code)]
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
codes <- unique(unlist(lapply(files, function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "disease1", "a"))
  cb <- cn(d, c("disease_b", "disease2", "b"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  substr(toupper(c(as.character(d[[ca]]), as.character(d[[cb]]))), 1, 3)
})))
pf <- file.path(UKD, "phenotypes.both_sexes.tsv")
if (!file.exists(pf)) {
  st <- sh(sprintf(
    "curl -sSL --retry 5 '%s/annotations/phenotypes.both_sexes.tsv.bgz' | gzip -dc > '%s'",
    BASE, pf
  ))
  if (st != 0) stop("phenotypes file download failed")
}
PH <- fread(pf, quote = "")
setnames(PH, tolower(names(PH)))
if (!all(c("phenotype", "n_cases", "n_controls") %in% names(PH))) stop(
  "phenotype file columns: ",
  paste(names(PH), collapse = ", ")
)
PH <- PH[, .(
  code = as.character(phenotype), num_cases = as.numeric(n_cases),
  num_controls = as.numeric(n_controls)
)]
S <- merge(M, PH, by = "code")[code %in% codes & num_cases >= MINC]
S[, `:=`(
  phenocode = code, code3 = code, neff = 4 / (1 / num_cases + 1 / num_controls),
  path_https = paste0(BASE, "/additive-tsvs/", file)
)]
fwrite(S, file.path(UKD, "ukb_selected.tsv"), sep = "\t")
log_cat(
  "Neale ICD-10 phenotypes (both sexes): %d; in the networks: %d; with >= %d cases: %d (median %d cases)\n",
  nrow(M), sum(M$code %in% codes), MINC, nrow(S), as.integer(median(S$num_cases))
)

#### 3. GWAS, streamed and reduced to HapMap3 ####
todo <- S[!file.exists(file.path(OUTD, paste0(phenocode, ".tsv.gz")))][order(-num_cases)]
# optional: a table (e.g. FinnGen GWAS/LDSC/rg.tsv with code1, code2; or a column code3/code) restricting the download to those ICD-10 3-char codes
ONLY <- Sys.getenv("HDML_UKB_ONLY", "")
if (nzchar(ONLY) && file.exists(ONLY)) {
  oo <- fread(ONLY, nrows = 1e6)
  nm <- tolower(names(oo))
  setnames(oo, nm)
  oc <- unique(toupper(unlist(oo[, intersect(c("code1", "code2", "code3", "code"), nm), with = FALSE])))
  oc <- oc[nzchar(oc) & !is.na(oc)]
  n0 <- nrow(todo)
  todo <- todo[code3 %in% oc]
  log_cat(
    "restricted to the %d codes of %s: %d of %d pending phenotypes remain\n", length(oc),
    basename(ONLY), nrow(todo), n0
  )
}
log_cat("to do: %d (%d in parallel)\n", nrow(todo), CORES)
AWK <- paste0(
  "awk -F'\\t' -v OFS='\\t' 'FNR==NR{h[$1]=1;next} FNR==1{for(i=1;i<=NF;i++)c[$i]=i; if(!c[\"variant\"]||!c[\"beta\"]||!c[\"se\"]||!c[\"minor_AF\"]||!c[\"low_confidence_variant\"]){print \"BADHEADER\";exit 3}; next} ",
  "($(c[\"variant\"]) in h){print $(c[\"variant\"]),$(c[\"beta\"]),$(c[\"se\"]),$(c[\"minor_AF\"]),$(c[\"low_confidence_variant\"])}' "
)
one <- function(i) {
  r <- todo[i]
  tmp <- file.path(OUTD, paste0(r$phenocode, ".part"))
  t1 <- Sys.time()
  raw <- file.path(OUTD, paste0(r$phenocode, ".raw.gz"))
  st <- 1L
  nl <- 0L
  # download to disk first (resumable with curl -C -), check the gzip, then reduce: a dropped connection no longer kills a streamed pipe
  for (attempt in 1:6) {
    sh(sprintf(
      "curl -sSL -C - --retry 8 --retry-delay 10 --retry-all-errors --connect-timeout 30 -o '%s' '%s'",
      raw, r$path_https
    ))
    if (system2("gzip", c("-t", shQuote(raw)), stdout = FALSE, stderr = FALSE) != 0) {
      Sys.sleep(30)
      next
    }
    st <- sh(sprintf("gzip -dc '%s' | %s '%s' - > '%s'", raw, AWK, vid, tmp))
    nl <- if (file.exists(tmp)) length(readLines(tmp, n = MINROWS + 1)) else 0
    if (st == 0 && nl >= MINROWS) break
    unlink(tmp)
    Sys.sleep(30)
  }
  unlink(raw)
  if (st != 0 || nl < MINROWS) {
    unlink(tmp)
    return(data.table(
      phenocode = r$phenocode, ok = FALSE, snps = 0L,
      msg = sprintf("failed (status %d, %d rows)", st, nl)
    ))
  }
  d <- fread(tmp, header = FALSE, col.names = c("variant", "beta", "se", "maf", "lowconf"))
  unlink(tmp)
  d <- d[is.finite(beta) & is.finite(se) & se > 0 & maf >= 0.01 &
    !(toupper(as.character(lowconf)) %in% c("TRUE", "T", "1"))]
  d <- V[d, on = "variant", nomatch = 0][, .(SNP, Z = round(sgn * beta / se, 5))]
  d <- unique(d, by = "SNP")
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
      "%s  %-8s %s %d SNPs (%s)\n", format(Sys.time(), "%H:%M"),
      rr$phenocode[k], if (rr$ok[k]) "ok" else "FAILED", rr$snps[k], rr$msg[k]
    )
    done <- sum(sapply(R, nrow))
    el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
    log_cat("   %d / %d done, %.1f h elapsed, ~%.1f h left\n", done, nrow(todo), el, el / done *
      (nrow(todo) - done))
  }
}
S[, file := file.path(OUTD, paste0(phenocode, ".tsv.gz"))]
S <- S[file.exists(file)]
S[, snps := sapply(file, function(f) nrow(fread(f, select = "SNP")))]
fwrite(S[, .(phenocode, code3, num_cases, num_controls, neff, snps, file)], file.path(OUTD, "traits.tsv"),
  sep = "\t"
)
fl <- if (length(R)) rbindlist(R)[ok == FALSE] else data.table()
log_cat(
  "\nmunged phenotypes: %d (median %d SNPs); failed in this run: %d%s\nOutput: %s/traits.tsv\n", nrow(S),
  as.integer(median(S$snps)), nrow(fl),
  if (nrow(fl)) paste0(
    " (", paste(fl$phenocode, collapse = ", "),
    "; relaunch the same command to retry)"
  ) else "", OUTD
)
