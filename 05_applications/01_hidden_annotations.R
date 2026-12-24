## Can the comorbid neighbours of a disease predict its annotations?
##
## A fraction of the annotations of each disease is hidden and every variable is scored by the number
## of neighbours annotated with it. Comorbid neighbours are compared with random diseases of matched
## annotation size and with similar diseases in the same or another layer.
##
## Usage: Rscript 01_hidden_annotations.R <ml> <dk_file>,<cat_file> [layers] [cores]
## Options: HDML_OMICS, HDML_CLEAN, HDML_MIN_ANN, HDML_MIN_NB, HDML_FOLDS, HDML_RANDOM, HDML_SEED
## Output: MultiplexAnalysis/NeighborHoldout/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(parallel)
})
options(width = 220, datatable.print.nrows = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
LAY <- if (length(args) >= 3 && nzchar(args[3])) strsplit(args[3], ",")[[1]] else c(
  "gene", "miRNA", "drugs",
  "symptom", "metabolome"
)
CORES <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else max(1L, detectCores() - 1L)
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
CLEAN <- Sys.getenv("HDML_CLEAN", "1") == "1"
MIN_ANN <- as.integer(Sys.getenv("HDML_MIN_ANN", "10"))
MIN_NB <- as.integer(Sys.getenv("HDML_MIN_NB", "3"))
KF <- as.integer(Sys.getenv("HDML_FOLDS", "5"))
NR <- as.integer(Sys.getenv("HDML_RANDOM", "10"))
SEED <- as.integer(Sys.getenv("HDML_SEED", "20261211"))
PRED_MIN <- as.integer(Sys.getenv("HDML_PRED_MIN", "3"))
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0("MultiplexAnalysis/NeighborHoldout", if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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

#### Comorbidity sets (same logic as 38) ####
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
  keep <- rep(TRUE, nrow(d))
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce <- cn(d, c("cases_event", "caseswith"))
    keep <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce)) TRUE else d[[ce]] >= 100)
  }
  keep[is.na(keep)] <- FALSE
  list(a = a[keep], b = b[keep], universe = unique(c(a, b)))
}
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
EPI <- lapply(files, read_como)
names(EPI) <- c("Denmark", "Catalonia")[seq_along(files)]
SETS <- list()
for (nm in names(EPI)) SETS[[nm]] <- unique(pk(EPI[[nm]]$a, EPI[[nm]]$b))
if (length(EPI) == 2) {
  U2 <- intersect(EPI[[1]]$universe, EPI[[2]]$universe)
  r <- intersect(SETS[[1]], SETS[[2]])
  s <- tstrsplit(r, " ")
  SETS[["Replicated"]] <- r[s[[1]] %in% U2 & s[[2]] %in% U2]
  inU <- function(k) {
    s <- tstrsplit(k, " ")
    k[s[[1]] %in% U2 & s[[2]] %in% U2]
  }
  SETS[["Denmark only"]] <- setdiff(inU(SETS[[1]]), SETS[[2]])
  SETS[["Catalonia only"]] <- setdiff(inU(SETS[[2]]), SETS[[1]])
}
if (CLEAN) SETS <- lapply(SETS, function(C) {
  s <- tstrsplit(C, " ")
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(s[[1]], 1, 1)
  l2 <- substr(s[[2]], 1, 1)
  C[!(l1 == l2 & tn(s[[1]]) == tn(s[[2]])) & l1 != "R" & l2 != "R"]
})
NB <- lapply(SETS, function(C) {
  s <- tstrsplit(C, " ")
  e <- data.table(x = c(s[[1]], s[[2]]), y = c(s[[2]], s[[1]]))
  split(e$y, e$x)
})
log_cat(
  "comorbidity sets (%s): %s\n", if (CLEAN) "clean pairs" else "all pairs",
  paste(sprintf("%s %d", names(SETS), lengths(SETS)), collapse = " | ")
)

#### Annotation matrices (disease x variable, binary) ####
ann_file <- function(l) c(
  gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
  microbiome = "ICD10_microbiome.txt",
  methylome = "ICD10_methylome.txt", symptom = "ICD10_mksymptom.txt",
  drugs = if (grepl("chemblall", ml)) "ICD10_drugchembl2.txt" else if (grepl(
    "chembl",
    ml
  )) "ICD10_drugchembl.txt" else "ICD10_drug.txt"
)[[l]]
MAT <- list()
for (l in LAY) {
  f <- paste0(DATA, ann_file(l))
  if (!file.exists(f)) stop("missing annotation table for layer ", l, ": ", f)
  t <- fread(f)
  nmz <- tolower(names(t))
  # drop zero-weight rows (the tf-idf symptom table lists every pair)
  wc <- intersect(c("occurrence", "tfidf", "fs", "ifs", "weight"), nmz)[1]
  keep <- if (!is.na(wc)) suppressWarnings(as.numeric(t[[which(nmz == wc)]])) > 0 else rep(TRUE, nrow(t))
  keep[is.na(keep)] <- FALSE
  d <- unique(data.table(dis = toupper(as.character(t[[1]])), v = as.character(t[[2]]))[keep &
    !is.na(t[[1]]) & !is.na(t[[2]])])
  ds <- sort(unique(d$dis))
  vs <- sort(unique(d$v))
  M <- sparseMatrix(
    i = match(d$dis, ds), j = match(d$v, vs), x = 1, dims = c(length(ds), length(vs)),
    dimnames = list(ds, vs)
  )
  MAT[[l]] <- M
  log_cat(
    "layer %-10s %5d diseases, %6d variables, %7d annotations (median %d per disease)\n", l, nrow(M),
    ncol(M), nnzero(M), as.integer(median(rowSums(M)))
  )
}

#### Helpers ####
idf_of <- function(M) log(nrow(M) / pmax(colSums(M), 1))
auc_counts <- function(spos, sneg) {
  if (!length(spos) || !length(sneg)) return(NA_real_)
  m <- max(spos, sneg)
  tn <- tabulate(sneg + 1L, nbins = m + 1L)
  cs <- cumsum(tn)
  below <- ifelse(spos > 0, cs[pmax(spos, 1L)], 0)
  eq <- tn[spos + 1L]
  (sum(below) + 0.5 * sum(eq)) / (length(spos) * length(sneg))
}
# global and popularity-stratified AUC; S integer scores over variables
auc_pair <- function(S, pos, neg, bin) {
  S <- as.integer(round(S))
  g <- auc_counts(S[pos], S[neg])
  bp <- bin[pos]
  bn <- bin[neg]
  num <- 0
  den <- 0
  for (b in unique(bp)) {
    p <- pos[bp == b]
    n <- neg[bn == b]
    if (length(p) && length(n)) {
      a <- auc_counts(S[p], S[n])
      num <- num + a * length(p)
      den <- den + length(p)
    }
  }
  c(auc = g, auc_strat = if (den > 0) num / den else NA_real_)
}
# IDF-weighted cosine of every row of M with the binary vector a (given as 0/1 numeric over variables)
cos_sim <- function(M, idf2, rn, a_idx_vec) {
  num <- as.numeric(M %*% (idf2 * a_idx_vec))
  den <- rn * sqrt(sum(idf2 * a_idx_vec))
  ifelse(den > 0, num / den, 0)
}

PRE <- lapply(MAT, function(M) {
  i2 <- idf_of(M)^2
  list(idf2 = i2, rn = sqrt(as.numeric(M %*% i2)), nann = rowSums(M), pop = colSums(M))
})
for (l in LAY) {
  p <- PRE[[l]]$pop
  PRE[[l]]$bin <- as.integer(cut(rank(p, ties.method = "first"),
    breaks = quantile(rank(p, ties.method = "first"), 0:10 / 10), include.lowest = TRUE, labels = FALSE
  ))
}

#### One disease x one target layer ####
eval_disease <- function(A, l) {
  M <- MAT[[l]]
  P <- PRE[[l]]
  if (!(A %in% rownames(M))) return(NULL)
  ia <- match(A, rownames(M))
  full <- which(M[ia, ] > 0)
  nA <- length(full)
  if (nA < MIN_ANN) return(NULL)
  neg <- setdiff(seq_len(ncol(M)), full)
  set.seed(SEED + 7919L * ia + 31L * match(l, LAY))
  pop_o <- P$pop - as.numeric(M[ia, ] > 0)
  fold <- sample(rep_len(seq_len(KF), nA))
  pool <- setdiff(rownames(M), A)
  qn <- as.integer(cut(rank(P$nann, ties.method = "first"),
    breaks = quantile(rank(P$nann, ties.method = "first"), 0:5 / 5), include.lowest = TRUE, labels = FALSE
  ))
  names(qn) <- rownames(M)
  cands <- split(names(qn), qn)
  ## neighbour sets that do not depend on the fold
  nbs <- list()
  for (st in names(NB)) {
    n <- intersect(NB[[st]][[A]], pool)
    if (length(n) >= MIN_NB) nbs[[st]] <- n
  }
  if (!length(nbs)) return(NULL)
  score_of <- function(nb) as.numeric(Matrix::colSums(M[nb, , drop = FALSE]))
  S_fixed <- list()
  K <- list()
  for (st in names(nbs)) {
    n <- nbs[[st]]
    k <- length(n)
    K[[st]] <- k
    S_fixed[[paste0("comorbid|", st)]] <- score_of(n)
    rr <- lapply(seq_len(NR), function(r) {
      sapply(n, function(b) {
        cand <- cands[[as.character(qn[b])]]
        cand <- cand[cand != A & cand != b]
        if (!length(cand)) b else cand[sample.int(length(cand), 1)]
      })
    })
    S_fixed[[paste0("random|", st)]] <- rr
  } # list of draws; handled below
  ## cross-layer similarity neighbours (full rows of the other layer, restricted to diseases annotated in the target layer)
  S_cross <- list()
  for (l2 in setdiff(LAY, l)) {
    M2 <- MAT[[l2]]
    if (!(A %in% rownames(M2)) || sum(M2[A, ]) == 0) next
    sim <- cos_sim(M2, PRE[[l2]]$idf2, PRE[[l2]]$rn, as.numeric(M2[A, ]))
    names(sim) <- rownames(M2)
    sim <- sim[intersect(pool, names(sim))]
    sim <- sim[names(sim) %in% rownames(M)]
    if (length(sim) < 5) next
    od <- sort(sim, decreasing = TRUE)
    for (st in names(nbs)) S_cross[[paste0(
      "sim_", l2, "|",
      st
    )]] <- score_of(names(od)[seq_len(min(K[[st]], length(od)))])
  }
  out <- list()
  for (f in seq_len(KF)) {
    pos <- full[fold == f]
    if (!length(pos)) next
    a_tr <- as.numeric(M[ia, ] > 0)
    a_tr[pos] <- 0
    ## own-layer similarity on the training variables only
    sim <- cos_sim(M, P$idf2, P$rn, a_tr)
    names(sim) <- rownames(M)
    sim <- sim[pool]
    od <- names(sort(sim, decreasing = TRUE))
    res <- function(S, type, st) {
      z <- auc_pair(S, pos, neg, P$bin)
      data.table(
        disease = A, layer = l, fold = f, set = st, type = type, n_ann = nA, k = K[[st]],
        n_hidden = length(pos), auc = z[["auc"]], auc_strat = z[["auc_strat"]]
      )
    }
    out[[length(out) + 1]] <- data.table(
      disease = A, layer = l, fold = f, set = "all", type = "popularity",
      n_ann = nA, k = NA_integer_, n_hidden = length(pos), auc = auc_pair(pop_o, pos, neg, P$bin)[["auc"]],
      auc_strat = 0.5
    )
    for (st in names(nbs)) {
      k <- K[[st]]
      Ssim <- score_of(od[seq_len(min(k, length(od)))])
      out[[length(out) + 1]] <- res(S_fixed[[paste0("comorbid|", st)]], "comorbid", st)
      rr <- S_fixed[[paste0("random|", st)]]
      zr <- lapply(rr, function(nb) {
        Sr <- score_of(nb)
        rbind(auc_pair(Sr, pos, neg, P$bin), auc_pair(Ssim + Sr, pos, neg, P$bin))
      })
      out[[length(out) + 1]] <- data.table(
        disease = A, layer = l, fold = f, set = st, type = "random", n_ann = nA, k = k,
        n_hidden = length(pos),
        auc = mean(sapply(zr, function(z) z[1, 1])),
        auc_strat = mean(sapply(zr, function(z) z[1, 2]), na.rm = TRUE)
      )
      out[[length(out) + 1]] <- res(Ssim, "sim_same", st)
      out[[length(out) + 1]] <- res(Ssim + S_fixed[[paste0("comorbid|", st)]], "sim_same+comorbid", st)
      out[[length(out) + 1]] <- data.table(
        disease = A, layer = l, fold = f, set = st, type = "sim_same+random", n_ann = nA, k = k,
        n_hidden = length(pos),
        auc = mean(sapply(zr, function(z) z[2, 1])),
        auc_strat = mean(sapply(zr, function(z) z[2, 2]), na.rm = TRUE)
      )
      for (nmx in if (length(S_cross)) names(S_cross)[endsWith(
        names(S_cross),
        paste0("|", st)
      )] else character(0)) out[[length(out) + 1]] <- res(
        S_cross[[nmx]],
        sub("\\|.*$", "", nmx), st
      )
    }
  }
  rbindlist(out)
}

t0 <- Sys.time()
ALL <- list()
for (l in LAY) {
  ds <- rownames(MAT[[l]])[PRE[[l]]$nann >= MIN_ANN]
  ds <- ds[ds %in% unique(unlist(lapply(NB, names)))]
  log_cat(
    "\n[%s] evaluating %d diseases with >= %d annotations and >= %d comorbid neighbours in some set (%d cores)\n",
    l, length(ds), MIN_ANN, MIN_NB, CORES
  )
  R <- mclapply(ds, eval_disease, l = l, mc.cores = CORES, mc.preschedule = TRUE)
  bad <- sapply(R, function(x) inherits(x, "try-error"))
  if (any(bad)) stop("worker failed: ", R[bad][[1]])
  ALL[[l]] <- rbindlist(R)
  log_cat("[%s] done (%.1f min)\n", l, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
FOLD <- rbindlist(ALL)
if (!nrow(FOLD)) stop("nothing evaluated: check the annotation tables, MIN_ANN and the comorbidity sets")
PD <- FOLD[, .(
  auc = weighted.mean(auc, n_hidden, na.rm = TRUE),
  auc_strat = weighted.mean(auc_strat, n_hidden, na.rm = TRUE), n_ann = n_ann[1], k = k[1]
),
by = .(disease, layer, set, type)
]
fwrite(PD, paste0(out_dir, "per_disease.txt"), sep = "\t")

#### Summary and paired tests ####
se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
SM <- PD[type != "popularity",
  .(
    n_diseases = .N, mean_auc = mean(auc, na.rm = TRUE), mean_auc_strat = mean(auc_strat, na.rm = TRUE),
    se_strat = se(auc_strat), median_k = as.numeric(median(k, na.rm = TRUE))
  ),
  by = .(layer, set, type)
]
POP <- PD[type == "popularity", .(pop_auc = mean(auc, na.rm = TRUE)), by = layer]
SM <- merge(SM, POP, by = "layer")
setorder(SM, layer, set, type)
fwrite(SM, paste0(out_dir, "summary.txt"), sep = "\t")
pair_test <- function(x, y, lab) {
  d <- merge(PD[type == x, .(disease, layer, set, a = auc_strat)],
    PD[type == y, .(disease, layer, set, b = auc_strat)],
    by = c("disease", "layer", "set")
  )
  d[, .(
    contrast = lab, n = sum(!is.na(a - b)), delta = mean(a - b, na.rm = TRUE),
    p = if (sum(!is.na(a - b) & (a - b) != 0) >= 5) suppressWarnings(wilcox.test(a, b,
      paired = TRUE
    )$p.value) else NA_real_
  ), by = .(layer, set)]
}
TT <- rbindlist(c(
  list(
    pair_test("comorbid", "random", "comorbid - random"),
    pair_test("sim_same+comorbid", "sim_same+random", "own-layer similarity + comorbid - + random"),
    pair_test("sim_same+comorbid", "sim_same", "own-layer similarity + comorbid - own-layer similarity")
  ),
  lapply(
    setdiff(LAY, character(0)),
    function(l2) pair_test(
      "comorbid", paste0("sim_", l2),
      paste0("comorbid - cross-layer similarity (", l2, ")")
    )
  )
), fill = TRUE)
TT <- TT[!is.na(n) & n > 0]
TT[, q := p.adjust(p, "BH")]
fwrite(TT, paste0(out_dir, "tests.txt"), sep = "\t")
sig <- function(d) {
  d[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)]
}
log_cat("\n################ popularity-adjusted AUC of the hidden annotations (0.5 = chance after adjusting for variable popularity) ################\n")
W <- dcast(SM[type %in% c("comorbid", "random", "sim_same", "sim_same+comorbid", "sim_same+random")], layer +
  set ~ type, value.var = "mean_auc_strat")
log_print(sig(W))
log_cat("\nnumber of diseases per layer and set:\n")
log_print(dcast(SM[type == "comorbid"], layer ~ set, value.var = "n_diseases"))
log_cat("\n################ paired tests over diseases (delta = mean difference in popularity-adjusted AUC; BH over all rows) ################\n")
log_print(sig(TT[!grepl("cross-layer", contrast)][order(contrast, layer, set)]))
log_cat("(cross-layer contrasts: tests.txt)\n")
log_cat("\ncross-layer similarity neighbours (rows = layer of the hidden variables, columns = layer used to choose neighbours), Replicated k:\n")
CX <- SM[grepl("^sim_", type) & !type %in% c("sim_same", "sim_same+comorbid", "sim_same+random") &
  set == "Replicated", .(layer, from = sub("^sim_", "", type), mean_auc_strat)]
if (nrow(CX)) log_print(sig(dcast(CX, layer ~ from, value.var = "mean_auc_strat")))
by_size <- PD[type %in% c("comorbid", "random", "sim_same") & set == "Replicated"][
  ,
  bin := cut(n_ann, c(0, 20, 50, 200, Inf), labels = c("10-20", "21-50", "51-200", ">200"))
]
BS <- by_size[, .(n = .N, auc_strat = mean(auc_strat, na.rm = TRUE)), by = .(layer, bin, type)]
fwrite(BS, paste0(out_dir, "by_annotation_size.txt"), sep = "\t")
log_cat("\nReplicated neighbours by number of annotations of the disease (popularity-adjusted AUC):\n")
log_print(sig(dcast(BS, layer + bin ~ type, value.var = "auc_strat")))

#### Novel predictions (Replicated neighbours; support above the popularity expectation) ####
for (l in intersect(LAY, c("gene", "drugs", "miRNA", "metabolome"))) {
  M <- MAT[[l]]
  P <- PRE[[l]]
  nD <- nrow(M)
  PR <- list()
  for (A in intersect(names(NB[["Replicated"]]), rownames(M))) {
    n <- intersect(NB[["Replicated"]][[A]], rownames(M))
    if (length(n) < PRED_MIN) next
    s <- as.numeric(Matrix::colSums(M[n, , drop = FALSE]))
    have <- M[A, ] > 0
    ok <- which(s >= PRED_MIN & !have)
    if (!length(ok)) next
    ex <- length(n) * P$pop[ok] / nD
    p <- ppois(s[ok] - 1, ex, lower.tail = FALSE)
    PR[[length(PR) + 1]] <- data.table(
      disease = A, variable = colnames(M)[ok], support = s[ok],
      n_neighbours = length(n), expected = ex, ratio = s[ok] / pmax(ex, 1e-6), p = p,
      n_annotations_A = sum(have)
    )
  }
  if (length(PR)) {
    PR <- rbindlist(PR)
    PR[, q := p.adjust(p, "BH")]
    PR <- PR[q <= 0.05][order(disease, -ratio)]
    fwrite(PR, paste0(out_dir, "predictions_", l, ".txt"), sep = "\t")
    log_cat(
      "predictions_%s.txt: %d (disease, variable) pairs supported by >= %d Replicated neighbours above popularity expectation (BH q <= 0.05), %d diseases\n",
      l, nrow(PR), PRED_MIN, uniqueN(PR$disease)
    )
  }
}

#### Figure (PDF only) ####
suppressPackageStartupMessages(library(ggplot2))
tryCatch(
  {
    D <- SM[type %in% c("comorbid", "random", "sim_same", "sim_same+comorbid", "sim_same+random")]
    D[, type := factor(type, c("random", "comorbid", "sim_same", "sim_same+random", "sim_same+comorbid"))]
    D[, set := factor(set, intersect(c(
      "Replicated", "Denmark only", "Catalonia only", "Denmark",
      "Catalonia"
    ), unique(set)))]
    p <- ggplot(D[type %in% c("random", "comorbid")], aes(set, mean_auc_strat, colour = type)) +
      geom_hline(yintercept = 0.5, linetype = 2, colour = "grey60") +
      geom_pointrange(aes(ymin = mean_auc_strat - 1.96 * se_strat, ymax = mean_auc_strat + 1.96 * se_strat),
        position = position_dodge(0.5), size = 0.35
      ) +
      facet_wrap(~layer, scales = "free_y") +
      scale_colour_manual(values = c(random = "grey55", comorbid = "#d95f02"), name = NULL) +
      labs(
        title = "Hidden annotations predicted from comorbid neighbours",
        subtitle = "popularity-adjusted AUC, mean over diseases (+/- 95% CI); random = size-matched diseases",
        x = NULL, y = "AUC"
      ) +
      theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")
    ggsave(paste0(out_dir, "neighbor_holdout.pdf"), p, width = 10, height = 6.5, device = "pdf")
    p2 <- ggplot(
      D[type %in% c("sim_same", "sim_same+random", "sim_same+comorbid")],
      aes(set, mean_auc_strat, colour = type)
    ) +
      geom_hline(yintercept = 0.5, linetype = 2, colour = "grey60") +
      geom_pointrange(aes(ymin = mean_auc_strat - 1.96 * se_strat, ymax = mean_auc_strat + 1.96 * se_strat),
        position = position_dodge(0.5), size = 0.35
      ) +
      facet_wrap(~layer, scales = "free_y") +
      scale_colour_manual(values = c(
        sim_same = "#1b9e77", `sim_same+random` = "grey55",
        `sim_same+comorbid` = "#d95f02"
      ), name = NULL) +
      labs(
        title = "Does comorbidity add to own-layer similarity?", x = NULL,
        y = "AUC (popularity adjusted)"
      ) +
      theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")
    ggsave(paste0(out_dir, "neighbor_holdout_added_value.pdf"), p2, width = 10, height = 6.5, device = "pdf")
  },
  error = function(e) log_cat("  [plot skipped: %s]\n", conditionMessage(e))
)
log_cat("\nOutputs in %s (%.1f min)\n", out_dir, as.numeric(difftime(Sys.time(), t0, units = "mins")))
