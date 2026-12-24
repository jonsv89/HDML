## Filtered copies of the FinnGen correlations for the sensitivity analyses: heritability z >= 4,
## at least 4,500 cases, or both. The COVID-19 endpoint is always kept.
##
## Usage: Rscript 07_sensitivity_sets.R [GWAS/LDSC]
## Output: rg_h2z4.tsv, rg_n4500.tsv, rg_both.tsv

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
D <- if (length(args)) args[1] else "GWAS/LDSC"
Z <- as.numeric(Sys.getenv("HDML_H2Z_MIN", "4"))
NC <- as.numeric(Sys.getenv("HDML_CASES_MIN", "4500"))
COV <- Sys.getenv("HDML_COVID_EP", "U22_COVID19_CONFIRMED")
H <- fread(file.path(D, "h2.tsv"))
RG <- fread(file.path(D, "rg.tsv"))
need <- c("phenocode", "h2_z", "cases")
if (!all(need %in% names(H))) stop("h2.tsv lacks: ", paste(setdiff(need, names(H)), collapse = ", "))
if (!all(c("p1", "p2") %in% names(RG))) stop("rg.tsv lacks p1/p2")
cat(sprintf(
  "endpoints: %d; h2 z >= 2: %d; z >= %g: %d; cases >= %g: %d; both: %d\n", nrow(H),
  sum(H$h2_z >= 2, na.rm = TRUE), Z, sum(H$h2_z >= Z, na.rm = TRUE), NC, sum(H$cases >= NC),
  sum(H$h2_z >= Z & H$cases >= NC, na.rm = TRUE)
))
cat(sprintf(
  "COVID endpoint %s: h2 z = %s, cases = %s\n", COV,
  paste(round(H[phenocode == COV]$h2_z, 1), collapse = ","),
  paste(H[phenocode == COV]$cases, collapse = ",")
))
one <- function(keep, nm) {
  keep <- unique(c(keep, COV))
  x <- RG[p1 %in% keep & p2 %in% keep]
  f <- file.path(D, nm)
  fwrite(x, f, sep = "\t")
  cat(sprintf(
    "  %-14s %4d endpoints, %6d pairs (of %d), BH q <= 0.05 within the original table: %d\n", nm,
    length(intersect(keep, unique(c(RG$p1, RG$p2)))), nrow(x), nrow(RG), sum(x$q <= 0.05, na.rm = TRUE)
  ))
}
one(H[h2_z >= Z]$phenocode, "rg_h2z4.tsv")
one(H[cases >= NC]$phenocode, "rg_n4500.tsv")
one(H[h2_z >= Z & cases >= NC]$phenocode, "rg_both.tsv")
