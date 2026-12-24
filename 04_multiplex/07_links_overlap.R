## Do the links between layers recover comorbidities beyond the layers themselves?
##
## Null: bipartite degree-preserving shuffle of the links. These links were built with the CTD drug
## table and an earlier symptom vocabulary.
##
## Usage: Rscript 07_links_overlap.R <ml> <comorbidity_files> [n_perm=1000] [n_perm_count=100] [links]
## Output: MultiplexAnalysis/Interlayers_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
})
options(width = 230, datatable.print.nrows = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
n_perm <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 1000L
n_cnt <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 100L
cnt_inter <- strsplit(if (length(args) >= 5 &&
  nzchar(args[5])) args[5] else "mirna_gene,metabolome_gene,drug_gene,drug_mirna,drug_microbiome", ",")[[1]]
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
IL_DIR <- Sys.getenv("HDML_INTERLAYERS", "HDMLN/Interlayers/")
out_dir <- paste0("MultiplexAnalysis/Interlayers_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
set.seed(20251202)
## interlayers that do not use the same vocabulary as the multiplex layers (see the interlayer step)
flag_vocab <- function(nm) ifelse(grepl("^symptom", nm), "OLD symptom layer (ICD10_symptom, not MK)",
  ifelse(grepl("drug", nm), "CTD drugs", "ok")
)

#### Intralayers of the multiplex ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
INTRA <- list()
for (i in seq_len(nrow(lt))) {
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(e) <- c("a", "b")
  e <- e[!is.na(b) & a != b]
  INTRA[[lt[[2]][i]]] <- unique(data.table(a = toupper(e$a), b = toupper(e$b)))
}
#### Interlayers ####
ilf <- list.files(IL_DIR, pattern = "\\.txt$")
INTER <- list()
for (f in ilf) {
  nm <- sub("\\.txt$", "", f)
  e <- fread(paste0(IL_DIR, f), header = TRUE, sep = "\t")
  w <- if (ncol(e) >= 3) as.numeric(e[[3]]) else rep(1, nrow(e))
  e <- data.table(a = toupper(e[[1]]), b = toupper(e[[2]]), w = w)[w > 0 & !is.na(a) & !is.na(b)]
  INTER[[nm]] <- unique(e[, .(a, b)], by = c("a", "b"))
}
log_cat(
  "intralayers (%s): %s\n", ml,
  paste(sprintf("%s=%d", names(INTRA), sapply(INTRA, nrow)), collapse = ", ")
)
log_cat(
  "interlayers (positive edges): %s\n",
  paste(sprintf("%s=%d", names(INTER), sapply(INTER, nrow)), collapse = ", ")
)

#### Epidemiology and keys ####
tags <- sub("\\.[^.]*$", "", basename(files))
EPI <- list()
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  EPI[[tags[k]]] <- data.table(a = toupper(as.character(cm[[1]])), b = toupper(as.character(cm[[2]])))
}
all_dis <- sort(unique(c(
  unlist(lapply(INTRA, function(e) c(e$a, e$b))),
  unlist(lapply(INTER, function(e) c(e$a, e$b))), unlist(lapply(EPI, function(e) c(e$a, e$b)))
)))
nD <- length(all_dis)
ukey <- function(a, b) {
  i <- match(a, all_dis)
  j <- match(b, all_dis)
  ok <- !is.na(i) & !is.na(j) & i != j
  ifelse(ok, (pmin(i, j) - 1) * nD + pmax(i, j), NA_real_)
}
INTRA_K <- lapply(INTRA, function(e) unique(na.omit(ukey(e$a, e$b))))
INTRA_UNION <- unique(unlist(INTRA_K))
INTRA_NODES <- unique(unlist(lapply(INTRA, function(e) c(e$a, e$b))))
log_cat("%d diseases in total; %d with an intralayer edge\n", nD, length(INTRA_NODES))

chap <- function(x) {
  l <- substr(x, 1, 1)
  n <- suppressWarnings(as.integer(substr(x, 2, 3)))
  ifelse(l %in% c("A", "B"), "I",
    ifelse(l == "C" | (l == "D" & !is.na(n) & n <= 48), "II",
      ifelse(l == "D", "III", ifelse(l == "H" & !is.na(n) & n >= 60, "VIII",
        ifelse(l == "S" | l == "T", "XIX", ifelse(l %in% c("V", "W", "X", "Y"), "XX", l))
      ))
    )
  )
}
CHAP <- chap(all_dis) # approximate ICD-10 chapter of every code (letter, with the D and H splits)
same_chap <- function(keys) {
  i <- (keys - 1) %/% nD + 1
  j <- (keys - 1) %% nD + 1
  CHAP[i] == CHAP[j]
}
shuffle_keys <- function(a, b) {
  b2 <- sample(b)
  unique(na.omit(ukey(a, b2)))
} # bipartite degree-preserving shuffle
pv <- function(o, nl) (1 + sum(nl >= o)) / (1 + length(nl))

#### A. interlayer vs epidemiology ####
resA <- list()
for (tg in tags) {
  ep <- EPI[[tg]]
  en <- unique(c(ep$a, ep$b))
  Ck <- unique(na.omit(ukey(ep$a, ep$b)))
  for (nm in names(INTER)) {
    e <- INTER[[nm]][a %in% en & b %in% en]
    if (nrow(e) < 20) {
      log_cat("%s / %s: fewer than 20 edges in the epidemiological universe (skipped)\n", tg, nm)
      next
    }
    A <- unique(e$a)
    B <- unique(e$b)
    ## universe of possible pairs: x in A and y in B (either orientation), x != y
    ## number of comorbid pairs inside the universe
    ci <- ep[(a %in% A & b %in% B) | (a %in% B & b %in% A)]
    C_u <- unique(na.omit(ukey(ci$a, ci$b)))
    Ek <- unique(na.omit(ukey(e$a, e$b)))
    ov <- sum(Ek %in% C_u)
    Cnovel <- setdiff(C_u, INTRA_UNION)
    ovn <- sum(Ek %in% Cnovel)
    nl <- numeric(n_perm)
    nn <- numeric(n_perm)
    ncx <- numeric(n_perm)
    nsc <- numeric(n_perm)
    Cs <- same_chap(C_u)
    C_cross <- C_u[!Cs]
    C_same <- C_u[Cs]
    for (r in seq_len(n_perm)) {
      k2 <- shuffle_keys(e$a, e$b)
      nl[r] <- sum(k2 %in% C_u)
      nn[r] <- sum(k2 %in% Cnovel)
      ncx[r] <- sum(k2 %in% C_cross)
      nsc[r] <- sum(k2 %in% C_same)
    }
    ov_cx <- sum(Ek %in% C_cross)
    ov_sc <- sum(Ek %in% C_same)
    resA[[length(resA) + 1]] <- data.table(
      network = tg, interlayer = nm, vocabulary = flag_vocab(nm), n_edges = length(Ek), n_left = length(A),
      n_right = length(B),
      n_comorbid = length(C_u), overlap = ov, null_mean = mean(nl), fold = ov / mean(nl), p = pv(ov, nl),
      recall = 100 * ov / length(C_u), precision = 100 * ov / length(Ek),
      novel_comorbid = length(Cnovel), novel_overlap = ovn, novel_null = mean(nn), novel_fold = ovn /
        mean(nn), novel_p = pv(ovn, nn),
      cross_chapter_overlap = ov_cx, cross_fold = ov_cx / mean(ncx), cross_p = pv(ov_cx, ncx),
      same_chapter_overlap = ov_sc, same_fold = ov_sc / mean(nsc), same_p = pv(ov_sc, nsc),
      frac_edges_same_chapter = mean(same_chap(Ek))
    )
  }
}
A <- rbindlist(resA)
A[, `:=`(q = p.adjust(p, "BH"), novel_q = p.adjust(novel_p, "BH"), cross_q = p.adjust(cross_p, "BH")),
  by = network
]
num <- names(A)[sapply(A, is.numeric) & !names(A) %in%
  c(
    "n_edges", "n_left", "n_right", "n_comorbid", "overlap", "novel_comorbid", "novel_overlap",
    "cross_chapter_overlap", "same_chapter_overlap"
  )]
A[, (num) := lapply(.SD, signif, 3), .SDcols = num]
fwrite(A, paste0(out_dir, "A_interlayer_overlap.txt"), sep = "\t")
log_cat("\n################ A. interlayers vs comorbidity (%d bipartite shuffles) ################\n", n_perm)
log_cat("fold = overlap / shuffled mean (degree of every disease on both sides kept); novel_* = only comorbid pairs that no intralayer edge covers.\n")
log_cat("vocabulary: 'CTD drugs' / 'OLD symptom layer' = built from files different from the chembl multiplex (the interlayer step); interpret with care.\n")
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(A[network == tg, .(
    interlayer, vocabulary, n_edges, n_comorbid, overlap, fold, p, q, recall,
    precision, novel_overlap, novel_fold, novel_p
  )])
}
log_cat("\n---- the same, split by ICD-10 chapter (approximate, letter-based): the fold between different chapters is the one that is not a same-chapter artefact ----\n")
for (tg in tags) {
  log_cat("#### %s\n", tg)
  log_print(A[network == tg, .(
    interlayer, frac_edges_same_chapter, cross_chapter_overlap, cross_fold,
    cross_p, cross_q, same_chapter_overlap, same_fold, same_p
  )])
}

#### B. redundancy ####
resB <- rbindlist(lapply(names(INTER), function(nm) {
  Ek <- unique(na.omit(ukey(INTER[[nm]]$a, INTER[[nm]]$b)))
  rows <- lapply(names(INTRA_K), function(l) data.table(
    interlayer = nm, intralayer = l, jaccard = length(intersect(Ek, INTRA_K[[l]])) /
      length(union(Ek, INTRA_K[[l]])),
    frac_of_interlayer_in_intra = length(intersect(Ek, INTRA_K[[l]])) / length(Ek)
  ))
  rows[[length(rows) + 1]] <- data.table(
    interlayer = nm, intralayer = "UNION", jaccard = length(intersect(Ek, INTRA_UNION)) /
      length(union(Ek, INTRA_UNION)),
    frac_of_interlayer_in_intra = length(intersect(Ek, INTRA_UNION)) / length(Ek)
  )
  rbindlist(rows)
}))
resB[, c("jaccard", "frac_of_interlayer_in_intra") := lapply(.SD, signif, 3),
  .SDcols = c("jaccard", "frac_of_interlayer_in_intra")
]
fwrite(resB, paste0(out_dir, "B_redundancy.txt"), sep = "\t")
log_cat("\n################ B. redundancy: fraction of each interlayer's pairs that is also an edge of an intralayer ################\n")
log_print(dcast(resB, interlayer ~ intralayer, value.var = "frac_of_interlayer_in_intra"))

#### C. support count ####
miss <- setdiff(cnt_inter, names(INTER))
if (length(miss)) log_cat("count_inter not found: %s\n", paste(miss, collapse = ","))
cnt_inter <- intersect(cnt_inter, names(INTER))
SRC_I <- INTER[cnt_inter]
log_cat(
  "\n################ C. number of independent sources per pair (intralayers: %s; interlayers: %s) ################\n",
  paste(names(INTRA), collapse = ","), paste(cnt_inter, collapse = ",")
)
src_keys <- function(rew) { # list of unordered-key vectors for every source, observed or rewired
  out <- vector("list", length(INTRA) + length(SRC_I))
  names(out) <- c(names(INTRA), cnt_inter)
  for (l in names(INTRA)) {
    out[[l]] <- if (!rew) INTRA_K[[l]] else {
      e <- INTRA[[l]]
      nodes <- unique(c(e$a, e$b))
      g <- graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = nodes))
      g2 <- rewire(g, with = keeping_degseq(loops = FALSE, niter = ecount(g) * 10))
      el <- as_edgelist(g2, names = TRUE)
      unique(na.omit(ukey(el[, 1], el[, 2])))
    }
  }
  for (l in cnt_inter) out[[l]] <- if (!rew) unique(na.omit(ukey(
    SRC_I[[l]]$a,
    SRC_I[[l]]$b
  ))) else shuffle_keys(SRC_I[[l]]$a, SRC_I[[l]]$b)
  out
}
slope_tab <- list()
cnt_tab <- list()
OBS <- src_keys(FALSE)
log_cat("rewiring all sources %d times (shared by the networks) ... ", n_cnt)
t0 <- Sys.time()
REW <- lapply(seq_len(n_cnt), function(r) src_keys(TRUE))
log_cat("(%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
for (tg in tags) {
  ep <- EPI[[tg]]
  U <- intersect(unique(c(ep$a, ep$b)), INTRA_NODES)
  iu <- match(U, all_dis)
  iu <- sort(iu)
  pr <- which(upper.tri(matrix(0, length(iu), length(iu))), arr.ind = TRUE)
  pk <- (iu[pr[, 1]] - 1) * nD + iu[pr[, 2]]
  pk <- sort(pk) # all unordered pairs of the universe (keys sorted)
  y <- as.integer(pk %in% unique(na.omit(ukey(ep$a, ep$b))))
  kvec <- function(keys) {
    k <- integer(length(pk))
    for (v in keys) {
      m <- match(v, pk)
      m <- m[!is.na(m)]
      k[m] <- k[m] + 1L
    }
    k
  }
  fit_slope <- function(k) {
    kk <- pmin(k, 8L)
    n <- tabulate(kk + 1L, 9)
    c1 <- tabulate(kk[y == 1] + 1L, 9)
    ok <- n > 0
    g <- suppressWarnings(glm(cbind(c1[ok], n[ok] - c1[ok]) ~ I(which(ok) - 1), family = binomial))
    unname(coef(g)[2])
  }
  k_obs <- kvec(OBS)
  s_obs <- fit_slope(k_obs)
  tb <- data.table(network = tg, k = pmin(k_obs, 5L))[, .(n_pairs = .N), by = .(network, k)]
  tb <- tb[order(k)]
  tb[, n_comorbid := sapply(k, function(kk) sum(y[pmin(k_obs, 5L) == kk]))][, rate := n_comorbid / n_pairs]
  base_rate <- tb[k == 0, rate]
  tb[, RR_vs_0 := rate / base_rate]
  log_cat(
    "\n#### %s: %d diseases, %d pairs, %d comorbid (%.1f%%); %d null replicates ... ", tg, length(iu),
    length(pk), sum(y), 100 * mean(y), n_cnt
  )
  t0 <- Sys.time()
  s_null <- numeric(n_cnt)
  nullrate <- matrix(NA_real_, n_cnt, 6)
  for (r in seq_len(n_cnt)) {
    k2 <- kvec(REW[[r]])
    s_null[r] <- fit_slope(k2)
    kk <- pmin(k2, 5L)
    for (j in 0:5) nullrate[r, j + 1] <- if (any(kk == j)) mean(y[kk == j]) else NA
  }
  log_cat("(%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  tb[, null_rate := colMeans(nullrate, na.rm = TRUE)[k + 1]][, fold_vs_null := rate / null_rate]
  cnt_tab[[tg]] <- tb
  slope_tab[[tg]] <- data.table(
    network = tg, slope_obs = s_obs, slope_null_mean = mean(s_null),
    slope_null_sd = sd(s_null), p = (1 + sum(s_null >= s_obs)) / (1 + n_cnt)
  )
  log_print(tb[, .(
    k_sources = k, n_pairs, n_comorbid, rate = signif(rate, 3), RR_vs_0 = signif(RR_vs_0, 3),
    null_rate = signif(null_rate, 3), fold_vs_null = signif(fold_vs_null, 3)
  )])
}
cnt_tab <- rbindlist(cnt_tab)
slope_tab <- rbindlist(slope_tab)
fwrite(cnt_tab, paste0(out_dir, "C_support_count.txt"), sep = "\t")
fwrite(slope_tab, paste0(out_dir, "C_support_slope.txt"), sep = "\t")
log_cat("\nlogistic slope of comorbidity per extra supporting source (observed vs sources rewired independently):\n")
log_print(slope_tab[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
log_cat("\nOutputs in %s\n", out_dir)
