## Remove from the symptom layer the effect of articles that mention both diseases of a pair.
##
## The symptom layer comes from PubMed co-mentions, so an article that discusses two comorbid
## diseases adds the same symptoms to both. For every edge the symptom mentions of the joint
## articles are removed, the weighted Jaccard index is recomputed (idf kept fixed) and the edge is
## dropped if it no longer passes the threshold.
##
## Usage: Rscript 08_symptom_layer_without_joint_articles.R <ml> <dk_file>,<cat_file> [cores=8]
## Options: HDML_MK_DIR, HDML_SIM_FILE, HDML_OMICS
## Output: MultiplexAnalysis/SymptomLiterature_<ml>/
##         MultiplexAnalysis/Networks_<ml>_noleak/symptom.txt
##         MultiplexAnalysis/layer_list_<ml>_noleak.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
})
options(width = 200, datatable.print.class = FALSE, datatable.optimize = 1L)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
cores <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 8L
MK <- Sys.getenv("HDML_MK_DIR", "Data/Symptoms_MK_31032025/")
if (!grepl("/$", MK)) MK <- paste0(MK, "/")
SIMF <- Sys.getenv(
  "HDML_SIM_FILE",
  "Similarities/Similarities_with_fdr/ICD10_mksymptom_tfidf_weightedjaccardindex.txt"
)
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
out_dir <- paste0("MultiplexAnalysis/SymptomLiterature_", ml, "/")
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
t0 <- Sys.time()

#### Symptom layer edges ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
sl <- which(grepl("symptom", lt[[2]]))[1]
E <- fread(lt[[1]][sl], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
setnames(E, c("a", "b"))
E <- unique(E[!is.na(a) & !is.na(b) & a != b][, `:=`(a = toupper(pmin(a, b)), b = toupper(pmax(a, b)))])
E[, eid := .I]
log_cat("symptom layer (%s): %d edges\n", lt[[1]][sl], nrow(E))

#### Tf-idf table -> occurrences ####
T <- fread(paste0(DATA, "ICD10_mksymptom.txt"))
nmT <- tolower(names(T))
T <- data.table(
  icd = toupper(as.character(T[[1]])), symptom = tolower(as.character(T[[2]])),
  tfidf = as.numeric(T[[which(nmT == "tfidf")]])
)
Nicd <- uniqueN(T$icd)
T <- T[!is.na(tfidf) & tfidf > 0]
df <- T[, .(df = uniqueN(icd)), by = symptom][, idf := log(Nicd / df)]
T <- merge(T, df[, .(symptom, idf)], by = "symptom")
T[, occ := tfidf / idf]
log_cat(
  "tf-idf table: %d diseases, %d symptoms, %d positive associations; occurrences recovered as tfidf/idf (integer within 1e-6: %.1f%%)\n",
  Nicd, uniqueN(T$symptom), nrow(T), 100 * mean(abs(T$occ - round(T$occ)) < 1e-6)
)
T[, occ := round(occ)]

#### Articles ####
# long (term, pmid) or wide (term, "pmid1;pmid2;..." / several pmid columns); pmids as character
read_pm <- function(f, nm) {
  d <- fread(f, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE)
  if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
  setnames(d, 1:2, c("term", "pmid"))
  d <- d[!is.na(pmid) & nzchar(pmid)]
  if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = term]
  d[, pmid := gsub("[^0-9]", "", pmid)]
  d <- unique(d[nzchar(pmid)])
  if (!grepl("^[0-9]+$", d$term[1]) && grepl("^(pmid|id)", tolower(d$term[1]))) d <- d[-1]
  log_cat(
    "%s: %d terms, %d term-article links, %d articles\n", basename(f), uniqueN(d$term), nrow(d),
    uniqueN(d$pmid)
  )
  setnames(d, "term", nm)
  d
}
ip <- read_pm(paste0(MK, "ICD10_PMIDs.txt"), "icd")[, icd := toupper(icd)]
sp <- read_pm(paste0(MK, "Symptom_PMIDs.txt"), "symptom")[, symptom := tolower(symptom)]
log_cat("articles: %d disease-article and %d symptom-article links\n", nrow(ip), nrow(sp))
multi <- ip[, .N, by = pmid][N >= 2]$pmid
ip2 <- unique(ip[pmid %in% multi & pmid %in% sp$pmid])
sp2 <- unique(sp[pmid %in% ip2$pmid])
setkey(sp2, pmid)
log_cat(
  "articles indexed with >= 2 diseases and >= 1 symptom: %d (only these can create joint support)\n",
  uniqueN(ip2$pmid)
)
P <- split(ip2$pmid, ip2$icd)

#### Joint-article symptom counts per edge (grouped by disease a, in parallel) ####
by_a <- split(E, E$a)
JS <- mclapply(by_a, function(ea) {
  a <- ea$a[1]
  Pa <- P[[a]]
  if (is.null(Pa)) return(NULL)
  J <- ip2[icd %chin% ea$b & pmid %in% Pa, .(b = icd, pmid)]
  if (!nrow(J)) return(NULL)
  r <- sp2[J, on = "pmid", nomatch = 0L, allow.cartesian = TRUE][, .(cJ = .N), by = .(b, symptom)]
  r[, a := a]
  list(js = r, nj = J[, .(n_joint = .N), by = b][, a := a])
}, mc.cores = cores, mc.preschedule = TRUE)
ok <- !sapply(JS, function(x) is.null(x) || inherits(x, "try-error"))
if (any(sapply(JS, inherits, "try-error"))) stop(
  "a worker failed: ",
  JS[sapply(JS, inherits, "try-error")][[1]]
)
JSY <- rbindlist(lapply(JS[ok], `[[`, "js"))
NJ <- rbindlist(lapply(JS[ok], `[[`, "nj"))
E <- merge(E, NJ, by = c("a", "b"), all.x = TRUE)
E[is.na(n_joint), n_joint := 0L]
log_cat(
  "edges with >= 1 joint article: %d (%.1f%%); median joint articles among them: %s (%.1f min)\n",
  sum(E$n_joint > 0), 100 * mean(E$n_joint > 0),
  median(E$n_joint[E$n_joint > 0]), as.numeric(difftime(Sys.time(), t0, units = "mins"))
)

#### Weighted Jaccard with and without joint articles ####
Ta <- merge(E[, .(eid, icd = a)], T[, .(icd, symptom, oa = occ, idf)], by = "icd", allow.cartesian = TRUE)[
  ,
  icd := NULL
]
Tb <- merge(E[, .(eid, icd = b)], T[, .(icd, symptom, ob = occ, idf2 = idf)],
  by = "icd",
  allow.cartesian = TRUE
)[, icd := NULL]
M <- merge(Ta, Tb, by = c("eid", "symptom"), all = TRUE)
M[is.na(idf), idf := idf2][, idf2 := NULL]
M[is.na(oa), oa := 0]
M[is.na(ob), ob := 0]
if (nrow(JSY)) {
  JSY <- merge(JSY, E[, .(a, b, eid)], by = c("a", "b"))[, .(eid, symptom, cJ)]
  M <- merge(M, JSY, by = c("eid", "symptom"), all.x = TRUE)
} else M[, cJ := NA_real_]
M[is.na(cJ), cJ := 0]
M[, `:=`(ta = oa * idf, tb = ob * idf, ta2 = pmax(oa - cJ, 0) * idf, tb2 = pmax(ob - cJ, 0) * idf)]
S <- M[, .(
  wj = sum(pmin(ta, tb)) / sum(pmax(ta, tb)), wj2 = sum(pmin(ta2, tb2)) / max(sum(pmax(ta2, tb2)), 1e-12),
  joint_share = 1 - sum(pmin(ta2, tb2)) / max(sum(pmin(ta, tb)), 1e-12)
), by = eid]
E <- merge(E, S, by = "eid", all.x = TRUE)
## permutation mean/sd of the similarity file
if (file.exists(SIMF)) {
  R <- fread(SIMF)
  nmR <- tolower(names(R))
  R <- data.table(
    k = pk(toupper(R[[1]]), toupper(R[[2]])), sim = as.numeric(R[[3]]),
    rmean = as.numeric(R[[which(nmR == "random_mean")]]), rsd = as.numeric(R[[which(nmR == "random_sd")]])
  )
  E[, k := pk(a, b)]
  E <- merge(E, R, by = "k", all.x = TRUE)
  log_cat(
    "check: recomputed weighted Jaccard vs similarity file: Pearson r = %.4f, median |diff| = %.2g (n = %d)\n",
    cor(E$wj, E$sim, use = "complete.obs"),
    median(abs(E$wj - E$sim), na.rm = TRUE), sum(!is.na(E$sim))
  )
  E[, `:=`(z_obs = (wj - rmean) / rsd, z_excl = (wj2 - rmean) / rsd)]
  zmin <- min(E$z_obs, na.rm = TRUE)
  E[, `:=`(survives = z_excl >= zmin, survives_strict = z_excl >= 3.72)]
  log_cat("lowest z among accepted edges: %.2f (lenient threshold); strict threshold 3.72\n", zmin)
} else {
  log_cat(
    "similarity file %s not found: survival uses the retained similarity >= 0.9 x observed as a proxy\n",
    SIMF
  )
  E[, `:=`(survives = wj2 >= 0.9 * wj, survives_strict = wj2 >= 0.95 * wj)]
}
E[is.na(survives), survives := TRUE][is.na(survives_strict), survives_strict := TRUE]

#### Comorbidity status of the edges ####
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
read_como <- function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "disease1", "a"))
  cb <- cn(d, c("disease_b", "disease2", "b"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  a <- toupper(as.character(d[[ca]]))
  b <- toupper(as.character(d[[cb]]))
  list(k = unique(pk(a, b)), u = unique(c(a, b)))
}
DK <- read_como(files[1])
CA <- read_como(files[2])
U2 <- intersect(DK$u, CA$u)
E[, k := pk(a, b)][, inU := a %in% U2 & b %in% U2]
E[, status := fifelse(
  !inU, "outside common universe",
  fifelse(
    k %in% DK$k & k %in% CA$k, "replicated",
    fifelse(k %in% DK$k, "Denmark only", fifelse(k %in% CA$k, "Catalonia only", "not comorbid"))
  )
)]
ST <- E[, .(
  edges = .N, with_joint = mean(n_joint > 0), median_joint_articles = as.numeric(median(n_joint)),
  median_joint_share = median(joint_share, na.rm = TRUE),
  mean_joint_share = mean(joint_share, na.rm = TRUE), survives = mean(survives),
  survives_strict = mean(survives_strict)
), by = status][order(status)]
log_cat("\n################ literature dependence of symptom edges by comorbidity status ################\n")
log_print(ST[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
w <- E[status %in% c("replicated", "not comorbid")]
if (length(unique(w$status)) == 2) {
  wt <- wilcox.test(joint_share ~ status, data = w)
  log_cat(
    "joint_share replicated vs not comorbid: Wilcoxon p = %.2g; survival replicated %.1f%% vs not comorbid %.1f%% (Fisher p = %.2g)\n",
    wt$p.value,
    100 * mean(w[status == "replicated"]$survives), 100 * mean(w[status == "not comorbid"]$survives),
    fisher.test(table(w$status, w$survives))$p.value
  )
}
fwrite(
  E[, .(a, b, status, n_joint, wj, wj2, joint_share,
    z_obs = if ("z_obs" %in% names(E)) z_obs else NA,
    z_excl = if ("z_excl" %in% names(E)) z_excl else NA, survives, survives_strict
  )],
  paste0(out_dir, "edges_literature.txt"),
  sep = "\t"
)
log_cat("\ntop 15 replicated edges most dependent on joint articles:\n")
log_print(E[status == "replicated"][order(-joint_share)][
  1:min(15, .N),
  .(a, b, n_joint,
    wj = signif(wj, 3), wj2 = signif(wj2, 3), joint_share = round(joint_share, 2),
    survives
  )
])

#### Leak-free layer + layer list ####
nd <- paste0("MultiplexAnalysis/Networks_", ml, "_noleak/")
dir.create(nd, showWarnings = FALSE, recursive = TRUE)
fwrite(E[survives == TRUE, .(node1 = a, node2 = b, weight = wj2)], paste0(nd, "symptom.txt"), sep = "\t")
lt2 <- copy(lt)
lt2[[1]][sl] <- paste0(nd, "symptom.txt")
fwrite(lt2, paste0("MultiplexAnalysis/layer_list_", ml, "_noleak.tsv"), sep = "\t", col.names = FALSE)
log_cat(
  "\nleak-free symptom layer: %d of %d edges kept -> %s ; layer list MultiplexAnalysis/layer_list_%s_noleak.tsv\n",
  sum(E$survives), nrow(E), nd, ml
)
log_cat(
  "next: Rthe interlayer step_layer_recovery.R %s_noleak <dk>,<cat> layers 30   (done in %.1f min)\n",
  ml, as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
