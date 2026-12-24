## Do the links between variables add information about comorbidity beyond the multiplex?
## Logistic models with and without them, against shuffled links.
##
## Usage: Rscript 09_links_incremental_value.R <ml> <comorbidity_files> [links] [n_perm=200]
## Output: MultiplexAnalysis/PairIncremental_<ml>[_<tag>]/

suppressPackageStartupMessages(library(data.table))
options(width = 220, datatable.print.nrows = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
inter <- strsplit(if (length(args) >= 3 &&
  nzchar(args[3])) args[3] else "drug_gene,drug_mirna,drug_microbiome", ",")[[1]]
n_perm <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 200L
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
IL_DIR <- Sys.getenv("HDML_INTERLAYERS", "HDMLN/Interlayers/")
name_map <- c(ctd = "CTD", chembl = "ChEMBL", chemblall = "ChEMBLall")
out_dir <- paste0("MultiplexAnalysis/PairIncremental_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
tok <- c(
  drug = "drugs", drugs = "drugs", mirna = "miRNA", gene = "gene", metabolome = "metabolome",
  microbiome = "microbiome", symptom = "symptom"
)

## multiplex cosine
e <- new.env()
load(paste0("MultiplexAnalysis/Multiplex_", name_map[[ml]], "_diffusion_profile_matrix.Rdata"), envir = e)
mat <- e$matriz
mat[is.na(mat)] <- 0
diag(mat) <- 1
X <- mat / pmax(sqrt(rowSums(mat^2)), 1e-300)
COS <- tcrossprod(X)
dimnames(COS) <- list(toupper(rownames(mat)), toupper(rownames(mat)))
mdis <- rownames(COS)
## intralayers
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
INTRA <- lapply(seq_along(layers), function(i) {
  x <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(x) <- c("a", "b")
  x <- x[a != b]
  data.table(a = toupper(x$a), b = toupper(x$b))
})
## interlayers
IL <- list()
for (nm in inter) {
  f <- paste0(IL_DIR, nm, ".txt")
  if (!file.exists(f)) stop("not found: ", f)
  x <- fread(f, header = TRUE, sep = "\t")
  w <- as.numeric(x[[3]])
  IL[[nm]] <- data.table(a = toupper(x[[1]]), b = toupper(x[[2]]))[w > 0 & !is.na(w)]
}
inter <- names(IL)

key_of <- function(i, j) paste0(pmin(i, j), "|", pmax(i, j)) # unordered pair key
## per-network pair table
tags <- sub("\\.[^.]*$", "", basename(files))
PT <- list()
intra_keys <- NULL
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  a <- toupper(as.character(cm[[1]]))
  b <- toupper(as.character(cm[[2]]))
  U <- sort(intersect(mdis, unique(c(a, b))))
  ij <- which(upper.tri(matrix(0, length(U), length(U))), arr.ind = TRUE)
  ek <- key_of(a, b)
  pa <- U[ij[, 1]]
  pb <- U[ij[, 2]]
  pr <- data.table(a = pa, b = pb, pk = key_of(pa, pb), cos = COS[cbind(match(pa, mdis), match(pb, mdis))])
  pr[, y := as.integer(pk %in% ek)]
  PT[[tags[k]]] <- pr
}
## intralayer edge counts (keys)
n_layer <- function(keys) {
  ik <- unlist(lapply(INTRA, function(x) unique(key_of(x$a, x$b))))
  tab <- table(ik)
  as.integer(tab[keys])
}
for (tg in tags) {
  n <- n_layer(PT[[tg]]$pk)
  n[is.na(n)] <- 0L
  PT[[tg]][, n_layer := n]
}
## interlayer features: observed or shuffled
inter_feat <- function(keys, shuffle) {
  cnt <- integer(length(keys))
  tot <- integer(length(keys))
  for (z in IL) {
    b <- z$b
    if (shuffle) b <- sample(b)
    kk <- unique(key_of(z$a, b))
    hit <- keys %in% kk
    cnt <- cnt + hit
  }
  list(direct = as.integer(cnt > 0), n = cnt)
}
auroc <- function(s, y) {
  np <- as.numeric(sum(y))
  nn <- as.numeric(length(y)) - np
  r <- rank(s)
  (sum(r[y == 1]) - np * (np + 1) / 2) / (np * nn)
}
fit_stat <- function(d) {
  b <- glm(y ~ cos + n_layer, data = d, family = binomial())
  f <- glm(y ~ cos + n_layer + idirect + inter_n, data = d, family = binomial())
  c(
    dev_drop = b$deviance - f$deviance, auc_gain = auroc(fitted(f), d$y) - auroc(fitted(b), d$y),
    auc_base = auroc(fitted(b), d$y), auc_full = auroc(fitted(f), d$y),
    coef_direct = unname(coef(f)["idirect"]), coef_n = unname(coef(f)["inter_n"])
  )
}

res <- list()
strata <- list()
log_cat("interlayers: %s\n", paste(sprintf("%s=%d", inter, sapply(IL, nrow)), collapse = "; "))
for (tg in tags) {
  d <- copy(PT[[tg]])
  fe <- inter_feat(d$pk, FALSE)
  d[, `:=`(idirect = fe$direct, inter_n = fe$n)]
  log_cat(
    "\n#### %s: %d pairs, %d comorbid (%.2f%%); %d pairs with an interlayer edge; %d with >=1 intralayer edge\n",
    tg, nrow(d), sum(d$y), 100 * mean(d$y), sum(d$idirect), sum(d$n_layer > 0)
  )
  obs <- fit_stat(d)
  ## stratified enrichment
  d[, cos_top10 := cos >= quantile(cos, 0.9)]
  st <- function(nm, sub) {
    x <- d[sub]
    r1 <- mean(x$y[x$idirect == 1])
    r0 <- mean(x$y[x$idirect == 0])
    data.table(
      network = tg, stratum = nm, n_pairs = nrow(x), n_inter = sum(x$idirect), rate_inter = r1,
      rate_no_inter = r0, fold = r1 / r0,
      p_fisher = tryCatch(fisher.test(table(x$idirect, x$y))$p.value, error = function(e) NA_real_)
    )
  }
  strata[[tg]] <- rbind(
    st("all pairs", rep(TRUE, nrow(d))), st("no intralayer edge", d$n_layer == 0),
    st("multiplex cosine in bottom 90%", !d$cos_top10),
    st("no intralayer edge & bottom 90%", d$n_layer == 0 & !d$cos_top10)
  )
  ## null
  nf <- paste0(out_dir, "null_", tg, ".rds")
  NUL <- if (file.exists(nf)) readRDS(nf) else list()
  set.seed(7)
  for (r in seq_len(n_perm)) {
    if (r <= length(NUL)) next
    set.seed(500 + r)
    fs <- inter_feat(d$pk, TRUE)
    dd <- d
    dd[, `:=`(idirect = fs$direct, inter_n = fs$n)]
    NUL[[r]] <- fit_stat(dd)
    saveRDS(NUL, nf)
  }
  nl <- do.call(rbind, NUL)
  res[[tg]] <- data.table(
    network = tg, n_perm = nrow(nl), auc_base = obs["auc_base"], auc_full = obs["auc_full"],
    auc_gain = obs["auc_gain"], null_auc_gain_mean = mean(nl[, "auc_gain"]),
    p_auc_gain = (1 + sum(nl[, "auc_gain"] >= obs["auc_gain"])) / (1 + nrow(nl)), dev_drop = obs["dev_drop"],
    null_dev_mean = mean(nl[, "dev_drop"]),
    p_dev = (1 + sum(nl[, "dev_drop"] >= obs["dev_drop"])) / (1 + nrow(nl)),
    OR_direct = exp(obs["coef_direct"]), OR_per_interlayer = exp(obs["coef_n"])
  )
  log_print(res[[tg]][, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 4) else v)])
  log_print(strata[[tg]][, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
}
fwrite(rbindlist(res), paste0(out_dir, "model_summary.txt"), sep = "\t")
fwrite(rbindlist(strata), paste0(out_dir, "strata.txt"), sep = "\t")
log_cat("\nReading guide: model_summary = does adding the interlayer link to cos + n_layer_edges improve the fit more than shuffled interlayers do (p_auc_gain, p_dev)?\n")
log_cat("OR_direct = odds ratio of comorbidity for a pair with an interlayer edge, adjusted for cos and n_layer. strata: fold = comorbidity rate with / without interlayer edge.\n")
log_cat("Outputs in %s\n", out_dir)
