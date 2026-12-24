## Download the GEO sample descriptions of the stratified diseases into a small SQLite file.
##
## Usage: Rscript 03_fetch_geo_annotations.R <stratification_dir>
## Output: <stratification_dir>/Annotation/GEO_annotations.sqlite

suppressPackageStartupMessages({
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
SD <- if (length(args) >= 1 && nzchar(args[1])) sub(
  "/?$", "/",
  args[1]
) else "MultiplexAnalysis/TranscriptomeStrat_export100/"
od <- paste0(SD, "Annotation/")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
cache <- paste0(od, "geo_soft/")
dir.create(cache, showWarnings = FALSE)
MEM <- fread(paste0(SD, "members.txt"))
gse <- sort(unique(regmatches(MEM$study, regexpr("GSE[0-9]+", MEM$study))))
gse <- union(gse, sort(unique(unlist(regmatches(MEM$dataset, gregexpr("GSE[0-9]+", MEM$dataset))))))
has_gsm <- grepl("GSM[0-9]+", MEM$sample)
cat(sprintf(
  "%d samples (%d with a GSM id in the CEL name), %d GEO series to fetch\n", nrow(MEM),
  sum(has_gsm), length(gse)
))
if (!any(has_gsm)) cat(
  "WARNING: no CEL file name contains a GSM id; the annotations cannot be matched by sample. Example names: ",
  paste(head(MEM$sample, 3), collapse = ", "), "\n"
)

parse_soft <- function(lines) {
  st <- grep("^\\^SAMPLE = ", lines)
  if (!length(st)) return(NULL)
  en <- c(st[-1] - 1, length(lines))
  rbindlist(lapply(seq_along(st), function(i) {
    x <- lines[st[i]:en[i]]
    val <- function(tag) {
      v <- sub(paste0("^!Sample_", tag, " = "), "", grep(paste0("^!Sample_", tag, " = "), x, value = TRUE))
      v
    }
    data.table(
      gsm = sub("^\\^SAMPLE = ", "", x[1]), series_id = paste(val("series_id"), collapse = ","),
      title = paste(val("title"), collapse = " "),
      source_name_ch1 = paste(val("source_name_ch1"), collapse = "; "),
      characteristics_ch1 = paste(val("characteristics_ch1"), collapse = ";\t")
    )
  }))
}

res <- list()
log <- character(0)
for (g in gse) {
  f <- paste0(cache, g, ".soft")
  if (!file.exists(f) || file.size(f) < 100) {
    u <- sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=gsm&form=text&view=brief", g)
    ok <- tryCatch(
      {
        download.file(u, f, quiet = TRUE, mode = "wb")
        TRUE
      },
      error = function(e) FALSE
    )
    Sys.sleep(0.4) # NCBI asks for <= 3 requests per second
    if (!ok) {
      log <- c(log, sprintf("%s: download failed", g))
      next
    }
  }
  d <- parse_soft(readLines(f, warn = FALSE))
  if (is.null(d) || !nrow(d)) {
    log <- c(log, sprintf("%s: no samples parsed", g))
    next
  }
  res[[g]] <- d
  cat(sprintf("  %s: %d samples\n", g, nrow(d)))
}
G <- unique(rbindlist(res), by = "gsm")
writeLines(log, paste0(od, "geo_fetch_log.txt"))
ids <- unique(unlist(regmatches(MEM$sample, regexpr("GSM[0-9]+", MEM$sample))))
cat(sprintf(
  "\nannotated GSMs: %d | stratified samples matched: %d / %d | failures: %d (see geo_fetch_log.txt)\n",
  nrow(G), sum(ids %in% G$gsm), sum(has_gsm), length(log)
))
if (requireNamespace("RSQLite", quietly = TRUE)) {
  db <- paste0(od, "GEO_annotations.sqlite")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbWriteTable(con, "gsm", as.data.frame(G), overwrite = TRUE)
  DBI::dbDisconnect(con)
  cat(sprintf("written: %s\nnext: Rscript 04_subgroup_annotation.R Data/SHDC %s %s 12\n", db, SD, db))
} else {
  fwrite(G, paste0(od, "GEO_annotations.txt"), sep = "\t")
  cat("RSQLite not installed: install.packages('RSQLite') and run again (downloads are cached)\n")
}
