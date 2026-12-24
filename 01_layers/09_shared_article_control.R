## Do miRNA and CTD drug edges depend on articles that report both diseases?
##
## For every edge the associations supported only by shared articles are removed, the similarity is
## recomputed and the edge is kept if it still beats all 10,000 permutations. Two definitions of a
## shared article: cited by the database for both diseases, or also indexed with both in PubMed.
##
## Usage: Rscript 09_shared_article_control.R chembl_noleak <dk_file>,<cat_file>
## Options: HDML_SRC, HDML_PMIDS, HDML_CORES, HDML_PERM (10000), HDML_CTD_ML (ctd)
## Output: MultiplexAnalysis/Leakage71/

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
})
options(width = 200, datatable.print.class = FALSE, warn = 1)
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 09_shared_article_control.R <ml> <dk>,<cat>")
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
NPERM <- as.integer(Sys.getenv("HDML_PERM", "10000"))
CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, detectCores() - 1)))
out <- "MultiplexAnalysis/Leakage71"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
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
RNGkind("L'Ecuyer-CMRG")
set.seed(1)
ROOTS <- c(Sys.getenv("HDML_DATA_DIR"), ".")
ROOTS <- ROOTS[nzchar(ROOTS)]
find_file <- function(rel) {
  p <- path.expand(c(if (file.exists(rel)) rel, file.path(ROOTS, rel)))
  p <- p[file.exists(p)]
  if (length(p)) p[1] else NA_character_
}
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
isclean <- function(a, b) !(substr(a, 1, 1) == substr(b, 1, 1) & !is.na(tn(a)) & tn(a) == tn(b)) &
  substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"

#### Comorbidity (as in the other comorbidity scripts) ####
read_como <- function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "disease1", "a"))
  cb <- cn(d, c("disease_b", "disease2", "b"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  a <- toupper(as.character(d[[ca]]))
  b <- toupper(as.character(d[[cb]]))
  keep <- rep(TRUE, nrow(d))
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce <- cn(d, c("cases_event", "caseswith"))
    keep <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce)) TRUE else d[[ce]] >= 100)
  }
  keep[is.na(keep)] <- FALSE
  list(k = unique(pk(a[keep], b[keep])), universe = unique(c(a, b)))
}
EPI <- lapply(files, read_como)

#### Shared inputs ####
dict_f <- find_file("DiseaseName_ICD10_dictionary.txt")
pm_f <- find_file(Sys.getenv("HDML_PMIDS", "Data/Symptoms_MK_31032025/ICD10_PMIDs.txt"))
if (is.na(dict_f) || is.na(pm_f)) stop(
  "missing: ",
  paste(c(if (is.na(dict_f)) "DiseaseName_ICD10_dictionary.txt", if (is.na(pm_f)) "ICD10_PMIDs.txt"),
    collapse = ", "
  ), " (set HDML_DATA_DIR)"
)
dict <- fread(dict_f, header = TRUE)
setnames(
  dict, c(cn(dict, c("disease", "diseasename", "name")), cn(dict, c("icd10", "icd", "code"))),
  c("disease", "icd10")
)
dict <- unique(dict[, .(disease = tolower(disease), icd10 = toupper(icd10))])
d <- fread(pm_f, header = FALSE, colClasses = "character", sep = "\t", fill = TRUE, quote = "")
if (ncol(d) > 2) d <- melt(d, id.vars = 1, value.name = "V2")[, .(V1, V2)]
setnames(d, 1:2, c("icd", "pmid"))
d <- d[!is.na(pmid) & nzchar(pmid)]
if (any(grepl("[,;| ]", d$pmid))) d <- d[, .(pmid = unlist(strsplit(pmid, "[,;| ]+"))), by = icd]
d[, `:=`(icd = toupper(icd), pmid = suppressWarnings(as.integer(gsub("[^0-9]", "", pmid))))]
d <- unique(d[!is.na(pmid)])
PUB <- split(d$pmid, d$icd)
rm(d)
log_cat("dictionary: %s\nPubMed index: %s (%d diagnoses)\n", dict_f, pm_f, length(PUB))

#### Layer files ####
read_layer <- function(f) {
  e <- fread(f, header = "auto")
  if (grepl("^[A-Za-z][0-9]{2}$", names(e)[1])) e <- fread(f, header = FALSE)
  if (ncol(e) < 3) e[, weight := NA_real_]
  e <- e[, 1:3]
  setnames(e, c("a", "b", "weight"))
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][
    ,
    `:=`(a = toupper(a), b = toupper(b), weight = as.numeric(weight))
  ]
  e <- unique(e[a != b], by = c("a", "b"))
  e[isclean(a, b)]
}
layer_path <- function(m, l) {
  f <- paste0("MultiplexAnalysis/layer_list_", m, ".tsv")
  if (!file.exists(f)) return(NA_character_)
  lt <- fread(f, header = FALSE, sep = "\t")
  p <- lt[[1]][lt[[2]] == l]
  if (length(p) && file.exists(p[1])) p[1] else NA_character_
}

#### Permutation test: TRUE if no permutation reaches the observed similarity ####
sim <- function(va, wa, vb, wb, metric) {
  k <- match(va, vb)
  s <- !is.na(k)
  if (!any(s)) return(0)
  if (metric == "weighted Jaccard") {
    m <- sum(pmin(wa[s], wb[k[s]]))
    m / (sum(wa) + sum(wb) - m)
  } else sum(wa[s] * wb[k[s]]) / sqrt(sum(wa^2) * sum(wb^2))
}
beats_all <- function(wa, wb, V, obs, metric) {
  if (length(wb) > length(wa)) {
    z <- wa
    wa <- wb
    wb <- z
  }
  ka <- length(wa)
  kb <- length(wb)
  S <- sum(wa) + sum(wb)
  Q <- sqrt(sum(wa^2) * sum(wb^2))
  wj <- metric == "weighted Jaccard"
  thr <- obs - 1e-10
  for (r in seq_len(NPERM)) {
    p <- sample.int(V, kb)
    h <- p <= ka
    if (any(h)) {
      x <- wa[p[h]]
      y <- wb[h]
      v <- if (wj) {
        m <- sum(x + y - abs(x - y)) / 2
        m / (S - m)
      } else sum(x * y) / Q
      if (v >= thr) return(FALSE)
    }
  }
  TRUE
}

#### One layer ####
run_layer <- function(label, lay_f, assoc_rel, source_rel, var_cols) {
  as_f <- find_file(assoc_rel)
  so_f <- find_file(source_rel)
  miss <- c(
    if (is.na(lay_f)) paste(label, "layer file"), if (is.na(as_f)) assoc_rel,
    if (is.na(so_f)) source_rel
  )
  if (length(miss)) {
    log_cat("\n%s SKIPPED, missing: %s\n", label, paste(miss, collapse = ", "))
    return(NULL)
  }
  log_cat(
    "\n################ %s\nlayer: %s\nassociations: %s\nsource with articles: %s\n", label, lay_f,
    as_f, so_f
  )
  E <- read_layer(lay_f)
  A <- fread(as_f, header = TRUE)
  setnames(A, 1:2, c("icd", "var"))
  A <- unique(A[, .(icd = toupper(icd), var = as.character(var), w = as.numeric(fs))], by = c("icd", "var"))
  A <- A[is.finite(w) & w > 0]
  S <- fread(so_f, header = TRUE, sep = "\t", quote = "", fill = TRUE)
  dc <- cn(S, c("disease", "diseasename"))
  vc <- cn(S, var_cols)
  pc <- cn(S, c("pmid", "pmids", "pubmedids"))
  log_cat("source columns: %s\n", paste(names(S), collapse = ", "))
  if (is.na(dc) || is.na(vc) || is.na(pc)) stop(
    "cannot find disease / variable / PMID columns in ", so_f,
    ": ", paste(names(S), collapse = ", ")
  )
  S <- S[, .(
    disease = tolower(as.character(get(dc))), var = as.character(get(vc)),
    pmid = as.character(get(pc))
  )]
  S <- merge(S, dict, by = "disease", allow.cartesian = TRUE)[, .(icd = icd10, var, pmid)]
  S <- S[, .(pmid = unlist(strsplit(pmid, "[^0-9]+"))), by = .(icd, var)]
  S <- unique(S[nzchar(pmid)])
  S[, pmid := as.integer(pmid)]
  A[, id := .I]
  SA <- merge(S, A[, .(icd, var, id)], by = c("icd", "var"))
  log_cat("associations: %d; with at least one article in the source: %.1f%%\n", nrow(A), 100 *
    uniqueN(SA$id) / nrow(A))
  V <- uniqueN(A$var)
  A[, vid := match(var, unique(A$var))]
  codes <- unique(A$icd)
  D <- setNames(vector("list", length(codes)), codes)
  byd <- split(A, by = "icd")
  bys <- split(SA, by = "icd")
  for (x in codes) {
    a <- byd[[x]]
    s <- bys[[x]]
    i <- if (is.null(s)) integer(0) else match(s$id, a$id)
    D[[x]] <- list(
      v = a$vid, w = a$w, i = i, pm = if (is.null(s)) integer(0) else s$pmid,
      n = tabulate(i, nrow(a))
    )
  }
  E <- E[a %in% codes & b %in% codes]
  ## which similarity reproduces the layer
  M <- c("weighted Jaccard", "cosine")
  R <- sapply(M, function(m) mapply(function(a, b) sim(D[[a]]$v, D[[a]]$w, D[[b]]$v, D[[b]]$w, m), E$a, E$b))
  chk <- sample.int(nrow(E), min(300, nrow(E)))
  pass <- function(m) mean(unlist(mclapply(chk, function(k) {
    a <- D[[E$a[k]]]
    b <- D[[E$b[k]]]
    R[k, m] > 0 && beats_all(a$w, b$w, V, R[k, m], m)
  }, mc.cores = CORES)))
  log_cat("clean edges with both diagnoses annotated: %d\n", nrow(E))
  # no weights in the layer file: keep the similarity under which the edges pass the permutation test
  if (all(is.na(E$weight))) {
    ps <- sapply(M, pass)
    metric <- M[which.max(ps)]
    log_cat(
      "the layer file has no weights; share of %d random edges passing the permutation test: %s\n",
      length(chk), paste(sprintf("%s %.1f%%", M, 100 * ps), collapse = "; ")
    )
    log_cat("using %s\n", metric)
  } else {
    md <- sapply(M, function(m) median(abs(R[, m] - E$weight)))
    metric <- M[which.min(md)]
    log_cat(
      "reconstruction of the layer weights: %s\n",
      paste(sprintf("%s median absolute difference %.2g", M, md), collapse = "; ")
    )
    log_cat("using %s\n", metric)
    log_cat(
      "check: %.1f%% of %d randomly chosen edges pass the permutation test before removing anything\n",
      100 * pass(metric), length(chk)
    )
  }
  E[, sim0 := R[, metric]]
  drop_J <- function(x, J) {
    if (!length(J) || !length(x$pm)) return(rep(FALSE, length(x$v)))
    left <- tabulate(x$i[!(x$pm %in% J)], length(x$v))
    x$n > 0 & left == 0
  }
  one_edge <- function(k) {
    a <- D[[E$a[k]]]
    b <- D[[E$b[k]]]
    J1 <- intersect(a$pm, b$pm)
    J2 <- union(J1, intersect(PUB[[E$a[k]]], PUB[[E$b[k]]]))
    test <- function(J) {
      da <- drop_J(a, J)
      db <- drop_J(b, J)
      nd <- sum(da) + sum(db)
      if (!nd) return(list(nd = 0, s = E$sim0[k], keep = TRUE, key = ""))
      s <- sim(a$v[!da], a$w[!da], b$v[!db], b$w[!db], metric)
      list(
        nd = nd, s = s, keep = s > 0 && beats_all(a$w[!da], b$w[!db], V, s, metric),
        key = paste(c(which(da), 0, which(db)), collapse = ",")
      )
    }
    x <- test(J1)
    y <- if (length(J2) == length(J1)) x else {
      da <- drop_J(a, J2)
      db <- drop_J(b, J2)
      if (paste(c(which(da), 0, which(db)), collapse = ",") == x$key) x else test(J2)
    }
    c(
      removed1 = x$nd, sim1 = x$s, keep1 = x$keep, removed2 = y$nd, sim2 = y$s, keep2 = y$keep,
      total = length(a$v) + length(b$v)
    )
  }
  log_cat(
    "testing %d edges (%.1f min so far)...\n", nrow(E),
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  )
  res <- do.call(rbind, mclapply(seq_len(nrow(E)), one_edge, mc.cores = CORES))
  E <- cbind(E, res)
  key <- pk(E$a, E$b)
  E[, class := "not comorbid"]
  E[key %in% EPI[[1]]$k & !(key %in% EPI[[2]]$k), class := "Danish only"]
  E[key %in% EPI[[2]]$k & !(key %in% EPI[[1]]$k), class := "Catalan only"]
  E[key %in% EPI[[1]]$k & key %in% EPI[[2]]$k, class := "replicated"]
  U <- intersect(EPI[[1]]$universe, EPI[[2]]$universe)
  E[!(a %in% U & b %in% U), class := "outside the comorbidity networks"]
  tab <- function(x) x[, .(
    edges = .N, changed_source = sum(removed1 > 0), kept_source = sum(keep1),
    pct_source = round(100 * mean(keep1), 1),
    changed_comention = sum(removed2 > 0), kept_comention = sum(keep2),
    pct_comention = round(100 * mean(keep2), 1),
    mean_pct_assoc_removed = round(100 * mean(removed2 / total), 1)
  )]
  log_cat("edges that remain after removing the associations of the shared articles:\n")
  log_print(rbind(E[, tab(.SD), by = class], cbind(class = "all", tab(E))))
  for (v in c("keep1", "keep2")) {
    x <- E[class %in% c("replicated", "not comorbid")]
    f <- fisher.test(table(factor(x$class), factor(x[[v]] > 0, c(TRUE, FALSE))))
    log_cat(
      "replicated vs not comorbid, %s: Fisher p = %.2g\n",
      c(keep1 = "same source article", keep2 = "+ PubMed co-mention")[v], f$p.value
    )
  }
  E[, layer := label]
  E
}

safe <- function(...) tryCatch(run_layer(...), error = function(e) {
  log_cat("\nERROR in %s: %s\n", ..1, conditionMessage(e))
  NULL
})
M <- safe(
  "miRNA", layer_path(ml, "miRNA"), "WorkFiles/ICD10_Omics/ICD10_miRNA.txt",
  "WorkFiles/DiseaseName_Omics/DiseaseName_miRNA.txt", c("mirna", "mir")
)
ctd_f <- layer_path(Sys.getenv("HDML_CTD_ML", "ctd"), "drugs")
if (is.na(ctd_f)) ctd_f <- find_file("Networks/Intralayer/drugs_ctd.txt")
C <- safe(
  "drugs (CTD)", ctd_f, "WorkFiles/ICD10_Omics/ICD10_drug.txt",
  "WorkFiles/DiseaseName_Omics/DiseaseName_drug.txt", c("drug", "chemicalname")
)
fwrite(rbind(M, C), file.path(out, "edges.txt"), sep = "\t")

#### Layer list with the strictest miRNA layer, for the layer union script ####
if (!is.null(M)) {
  nf <- file.path(out, "miRNA_lit.txt")
  fwrite(M[keep2 > 0, .(disease1 = a, disease2 = b, weight = sim2)], nf, sep = "\t")
  lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
  lt[[1]][lt[[2]] == "miRNA"] <- nf
  fwrite(lt, paste0("MultiplexAnalysis/layer_list_", ml, "_lit.tsv"), sep = "\t", col.names = FALSE)
  log_cat(
    "\nwritten: MultiplexAnalysis/layer_list_%s_lit.tsv (miRNA: %d of %d clean edges)\n", ml,
    sum(M$keep2 > 0), nrow(M)
  )
}
log_cat("\nOutputs in %s (%.1f min)\n", out, as.numeric(difftime(Sys.time(), t0, units = "mins")))
