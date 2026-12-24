## Disease-gene table restricted to different evidence sources.
##
## all          every curated DisGeNET association
## no_psygenet  without associations whose only source is PsyGeNET
## genetic      with at least one genetics-based source
## pmids3       supported by three or more publications
##
## Usage: Rscript 11_gene_source_sets.R [disgenet_file] [dictionary] [covid_genes]
## Output: WorkFiles/ICD10_Omics_<set>/ICD10_gene.txt

suppressPackageStartupMessages(library(data.table))
options(width = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
dg_f <- if (length(args) >= 1 &&
  nzchar(args[1])) args[1] else "Data/Genes_DisGeNET_20230113/curated_gene_disease_associations.tsv"
dic_f <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "DiseaseName_ICD10_dictionary.txt"
cov_f <- if (length(args) >= 3 &&
  nzchar(args[3])) args[3] else "Data/Genes_DisGeNET_20230113/CTD_D000086382_genes_20250130134713.csv"
GENETIC <- c("CLINGEN", "GENOMICS_ENGLAND", "ORPHANET", "UNIPROT", "CGI", "GENCC")
for (f in c(dg_f, dic_f)) if (!file.exists(f)) stop("not found: ", f)

dg <- fread(dg_f)
nm <- tolower(names(dg))
col <- function(o) {
  k <- match(tolower(o), nm)
  k <- k[!is.na(k)]
  if (!length(k)) stop(
    "column not found: ", paste(o, collapse = "/"), "\ncolumns: ",
    paste(names(dg), collapse = ", ")
  )
  names(dg)[k[1]]
}
dg <- data.table(
  gene = toupper(as.character(dg[[col(c("geneSymbol", "gene_symbol"))]])),
  disease = tolower(as.character(dg[[col(c("diseaseName", "disease_name"))]])),
  source = toupper(as.character(dg[[col(c("source", "sources"))]])),
  npmid = suppressWarnings(as.numeric(dg[[col(c("NofPmids", "nofpmids", "n_pmids"))]]))
)
dic <- fread(dic_f)
dn <- tolower(names(dic))
dic <- unique(data.table(
  disease = tolower(as.character(dic[[which(dn %in% c("disease", "name"))[1]]])),
  icd10 = toupper(as.character(dic[[which(dn %in% c("icd10", "icd"))[1]]]))
))
cat(sprintf(
  "DisGeNET curated: %d associations, %d genes, %d disease names; dictionary: %d names -> %d ICD-10 codes\n",
  nrow(dg), uniqueN(dg$gene), uniqueN(dg$disease), nrow(dic), uniqueN(dic$icd10)
))
src <- strsplit(dg$source, "[;,|]")
dg[, n_src := lengths(src)]
cat("\nassociations by source (an association can have several):\n")
print(sort(table(unlist(src)), decreasing = TRUE))
dg[, `:=`(
  only_psygenet = sapply(src, function(s) all(trimws(s) == "PSYGENET")),
  genetic = sapply(src, function(s) any(trimws(s) %in% GENETIC))
)]
cov <- NULL
if (file.exists(cov_f)) {
  cv <- fread(cov_f)
  cn <- names(cv)
  ev <- grep("direct evidence", cn, ignore.case = TRUE)
  gs <- grep("gene symbol", cn, ignore.case = TRUE)
  if (length(ev) && length(gs)) cov <- unique(data.table(
    icd10 = "U07",
    gene = toupper(cv[[gs[1]]][grepl("marker", cv[[ev[1]]])])
  ))
}

to_icd <- function(d) {
  m <- merge(d[, .(gene, disease)], dic, by = "disease", allow.cartesian = TRUE)
  m <- unique(m[, .(icd10, gene)])
  m <- m[!grepl("mir", gene, ignore.case = TRUE)]
  if (!is.null(cov)) m <- unique(rbind(m, cov))
  m
}
SETS <- list(
  all = dg, no_psygenet = dg[only_psygenet == FALSE], genetic = dg[genetic == TRUE],
  pmids3 = dg[!is.na(npmid) & npmid >= 3]
)
ref <- "WorkFiles/ICD10_Omics/ICD10_gene.txt"
others <- setdiff(list.files("WorkFiles/ICD10_Omics/", pattern = "^ICD10_.*\\.txt$"), "ICD10_gene.txt")
cat("\n")
for (s in names(SETS)) {
  m <- to_icd(SETS[[s]])
  od <- paste0("WorkFiles/ICD10_Omics_", s, "/")
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  m[, `:=`(ifs = 1 / .N, fs = .N), by = gene]
  m[, fs := fs / max(fs)]
  fwrite(m, paste0(od, "ICD10_gene.txt"), sep = "\t")
  for (o in others) {
    tgt <- normalizePath(paste0("WorkFiles/ICD10_Omics/", o))
    lk <- paste0(od, o)
    if (!file.exists(lk)) file.symlink(tgt, lk)
  }
  cat(sprintf(
    "%-12s %7d DisGeNET rows -> %6d ICD-10-gene associations, %4d ICD-10 codes, %5d genes  -> %s\n",
    s, nrow(SETS[[s]]), nrow(m), uniqueN(m$icd10), uniqueN(m$gene), od
  ))
}
if (file.exists(ref)) {
  r <- fread(ref)
  r <- unique(data.table(icd10 = toupper(r[[1]]), gene = toupper(r[[2]])))
  a <- fread("WorkFiles/ICD10_Omics_all/ICD10_gene.txt")[, .(icd10, gene)]
  k1 <- paste(r$icd10, r$gene)
  k2 <- paste(a$icd10, a$gene)
  cat(sprintf(
    "\ncheck 'all' vs %s: %d vs %d associations, %d in common (should be almost all)\n", ref,
    length(k1), length(k2), length(intersect(k1, k2))
  ))
}
cat("\nNext: run the curveball and gene module scripts on each folder (HDML_OMICS=WorkFiles/ICD10_Omics_<set>/ HDML_OUT_TAG=<set>).\n")
