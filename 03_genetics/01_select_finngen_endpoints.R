## One FinnGen endpoint per ICD-10 three-character code of the comorbidity networks.
##
## An endpoint is specific for a code when all the codes in its definition fall within it. Full
## coverage is preferred, then the number of cases (at least 1,000).
##
## Usage: Rscript 01_select_finngen_endpoints.R <manifest.tsv> <definitions.xlsx> <dk>,<cat>,<austria>
## Output: GWAS/finngen_selected.tsv, GWAS/finngen_extra.tsv (COVID-19 endpoints)

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})
options(width = 200, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 01_select_finngen_endpoints.R <manifest.tsv> <endpoints.xlsx> <comorbidity files, comma-separated>")
MAN <- args[1]
XL <- args[2]
files <- strsplit(args[3], ",")[[1]]
MINC <- as.integer(Sys.getenv("HDML_FG_MIN_CASES", "1000"))
OUT <- dirname(MAN)
report <- file.path(OUT, "finngen_select_report.txt")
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

#### Diagnoses of the networks ####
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
  toupper(c(as.character(d[[ca]]), as.character(d[[cb]])))
})))
codes <- sort(unique(substr(codes[grepl("^[A-Z][0-9]{2}", codes)], 1, 3)))
log_cat(
  "diagnoses in the networks (%s): %d 3-character codes\n", paste(basename(files), collapse = ", "),
  length(codes)
)

#### Manifest ####
M <- fread(MAN)
setnames(M, tolower(names(M)))
if (!all(c("phenocode", "num_cases", "num_controls", "path_https") %in%
  names(M))) stop("manifest without phenocode / num_cases / num_controls / path_https")
log_cat("manifest: %d endpoints, %d with >= %d cases\n", nrow(M), sum(M$num_cases >= MINC), MINC)

#### Endpoint definitions (first sheet with NAME and HD_ICD_10; header in one of the first rows) ####
read_def <- function(x) {
  for (sh in excel_sheets(x)) {
    for (sk in 0:5) {
      d <- suppressMessages(tryCatch(as.data.table(read_excel(x, sheet = sh, skip = sk, col_types = "text")),
        error = function(e) NULL
      ))
      if (!is.null(d) && all(c("NAME", "HD_ICD_10") %in% toupper(names(d)))) {
        setnames(d, toupper(names(d)))
        log_cat("definitions: sheet '%s', %d endpoints\n", sh, nrow(d))
        return(d)
      }
    }
  }
  stop("no sheet with NAME and HD_ICD_10 columns in ", x)
}
DEF <- read_def(XL)
clean_rx <- function(x) {
  x <- trimws(gsub("\\.", "", toupper(x)))
  x[is.na(x) | x %in% c("", "NA", "$!$", "ANY")] <- NA
  x
}
DEF[, rx_hd := clean_rx(HD_ICD_10)]
DEF[, rx_op := if ("OUTPAT_ICD" %in% names(DEF)) clean_rx(OUTPAT_ICD) else NA_character_]
DEF[, has_include := if ("INCLUDE" %in% names(DEF)) !is.na(INCLUDE) & nzchar(trimws(INCLUDE)) else FALSE]
DEF <- DEF[NAME %in% M$phenocode]
log_cat(
  "definitions with summary statistics: %d; with an ICD-10 rule: %d; built from other endpoints (INCLUDE, not used): %d\n",
  nrow(DEF), sum(!is.na(DEF$rx_hd) | !is.na(DEF$rx_op)), sum(DEF$has_include)
)

#### Expand the regular expressions over the codes and their subcodes ####
cand <- data.table(code3 = rep(codes, each = 11), sub = paste0(rep(codes, each = 11), c("", 0:9)))
mt <- function(rx, x) {
  if (is.na(rx)) return(rep(FALSE, length(x)))
  r <- tryCatch(grepl(paste0("^(", rx, ")"), x, perl = TRUE), error = function(e) NA)
  if (anyNA(r)) rep(FALSE, length(x)) else r
}
RES <- vector("list", nrow(DEF))
for (i in seq_len(nrow(DEF))) {
  if (DEF$has_include[i]) next
  rx <- c(DEF$rx_hd[i], DEF$rx_op[i])
  if (all(is.na(rx))) next
  hit <- mt(rx[1], cand$sub) | mt(rx[2], cand$sub)
  if (!any(hit)) next
  h <- cand[hit]
  c3 <- unique(h$code3)
  if (length(c3) != 1) next
  full <- (paste0(c3, "") %in% h$sub) || all(paste0(c3, 0:9) %in% h$sub)
  RES[[i]] <- data.table(
    code3 = c3, phenocode = DEF$NAME[i],
    longname = if ("LONGNAME" %in% names(DEF)) DEF$LONGNAME[i] else NA_character_,
    coverage = if (full) "full" else "partial", rule = paste(na.omit(rx), collapse = " ; ")
  )
}
CAND <- rbindlist(RES)
if (!nrow(CAND)) stop("no endpoint specific to a single 3-character code: check the definitions file")
CAND <- merge(CAND, M[, .(phenocode,
  phenotype = if ("phenotype" %in% names(M)) phenotype else phenocode,
  num_cases, num_controls, path_https
)], by = "phenocode")
CAND[, neff := 4 / (1 / num_cases + 1 / num_controls)]
setorder(CAND, code3, -num_cases)
fwrite(CAND, file.path(OUT, "finngen_candidates.tsv"), sep = "\t")
log_cat(
  "specific endpoints: %d for %d codes (%d with >= %d cases)\n", nrow(CAND), uniqueN(CAND$code3),
  uniqueN(CAND[num_cases >= MINC]$code3), MINC
)

SEL <- CAND[num_cases >= MINC][order(code3, coverage != "full", -num_cases)][, .SD[1], by = code3]
fwrite(SEL, file.path(OUT, "finngen_selected.tsv"), sep = "\t")
log_cat(
  "\nselected: %d codes (%d full coverage, %d partial); median cases %d; chapters:\n", nrow(SEL),
  sum(SEL$coverage == "full"), sum(SEL$coverage == "partial"), as.integer(median(SEL$num_cases))
)
log_print(table(substr(SEL$code3, 1, 1)))
log_cat("\nfirst rows:\n")
log_print(head(SEL[, .(code3, phenocode, coverage, num_cases, phenotype = substr(phenotype, 1, 50))], 15))
miss <- setdiff(codes, CAND$code3)
log_cat(
  "\ncodes without a specific endpoint: %d; with one but < %d cases: %d\n", length(miss), MINC,
  length(setdiff(CAND$code3, SEL$code3))
)

#### COVID-19 endpoints in the manifest (for the COVID-19 analyses) ####
cv <- M[grepl("covid|sars|coronav|U07|U09",
  paste(phenocode, if ("phenotype" %in% names(M)) phenotype else ""),
  ignore.case = TRUE
)]
log_cat("\nCOVID-19 endpoints in the manifest: %d\n", nrow(cv))
if (nrow(cv)) log_print(cv[, .(phenocode, phenotype = substr(phenotype, 1, 60), num_cases, num_controls)])
cvx <- cv[
  num_cases >= MINC & !phenocode %in% SEL$phenocode,
  .(phenocode, code3 = NA_character_, num_cases, num_controls, path_https)
]
fwrite(cvx, file.path(OUT, "finngen_extra.tsv"), sep = "\t")
log_cat(
  "COVID-19 endpoints with >= %d cases added to the downloads (finngen_extra.tsv): %d\n", MINC,
  nrow(cvx)
)
log_cat("\nOutputs: %s/finngen_selected.tsv, finngen_candidates.tsv, finngen_select_report.txt\n", OUT)
