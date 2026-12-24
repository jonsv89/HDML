## Transcriptome layer built from patient subgroups.
##
## For each disease, cases are expressed relative to the controls of their study and sex, clustered
## (PAM) and accepted as subgroups when they are large enough, stable under subsampling and not a
## copy of the study partition. Each subgroup gets its own limma profile; two diseases are linked if
## any profile of one is similar to any profile of the other. Random partitions of the same sizes
## are the control.
##
## Usage: Rscript 01_stratified_layer.R <expression_dir> <ml> <dk_file>,<cat_file> [cores]
## Options: HDML_TSTRAT_* (profile, permutations, minimum subgroup size, stability, ...)
## Output: MultiplexAnalysis/TranscriptomeStrat[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(cluster)
  library(parallel)
})
options(datatable.optimize = 1)
args <- commandArgs(trailingOnly = TRUE)
SHDC <- if (length(args) >= 1 && nzchar(args[1])) sub("/?$", "/", args[1]) else "Data/SHDC/"
ml <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "chembl"
files <- if (length(args) >= 3 && nzchar(args[3])) strsplit(
  args[3],
  ","
)[[1]] else c("EHR/comorbidity_denmark.txt", "EHR/comorbidity_cat_0_5.txt")
CORES <- if (length(args) >= 4) as.integer(args[4]) else max(1L, detectCores() - 1L)
gv <- function(k, d) {
  v <- Sys.getenv(k, "")
  if (nzchar(v)) v else d
}
COMP <- gv("HDML_TSTRAT_COMPARISON", "Adjusted")
PROFILE <- gv("HDML_TSTRAT_PROFILE", "all")
NPERM <- as.integer(gv("HDML_TSTRAT_NPERM", "10000"))
NRAND <- as.integer(gv("HDML_TSTRAT_RANDOM", "5"))
MIN_SIZE <- as.integer(gv("HDML_TSTRAT_MIN_SIZE", "8"))
KMAX <- as.integer(gv("HDML_TSTRAT_KMAX", "5"))
NFEAT <- as.integer(gv("HDML_TSTRAT_NFEAT", "2000"))
STAB <- as.numeric(gv("HDML_TSTRAT_STAB", "0.6"))
SIL <- as.numeric(gv("HDML_TSTRAT_SIL", "0.05"))
KEEP_BATCH <- gv("HDML_TSTRAT_KEEP_BATCH", "0") == "1"
CORR <- gv("HDML_TSTRAT_CORR", "bonferroni")
CENTER <- gv("HDML_TSTRAT_CENTER", "1") == "1"
TAG <- gv("HDML_OUT_TAG", "")
NBOOT <- 50L
base <- paste0(SHDC, "Microarrays/ICD10/Comparisons/", COMP, "/")
out <- paste0("MultiplexAnalysis/TranscriptomeStrat", if (nzchar(TAG)) paste0("_", TAG), "/")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
report <- paste0(out, "report.txt")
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
RNGkind("L'Ecuyer-CMRG")
log_cat(
  "transcriptome stratification | %s | comparison %s | profile=%s | nperm=%d | random partitions=%d | min size %d, kmax %d, nfeat %d, stability>=%.2f, silhouette>=%.2f, keep batch=%s, centre within stratum=%s | cores %d\n",
  format(Sys.time()), COMP, PROFILE, NPERM, NRAND, MIN_SIZE, KMAX, NFEAT, STAB, SIL, KEEP_BATCH, CENTER, CORES
)

#### Helpers ####
read_rn <- function(f) { # tables written by write.table(..., row.names = TRUE): header has one field fewer
  h <- strsplit(readLines(f, n = 2), "\t", fixed = TRUE)
  d <- fread(f, sep = "\t", header = FALSE, skip = 1, data.table = FALSE, quote = "")
  nm <- if (length(h[[1]]) == length(h[[2]]) - 1) c("rn", h[[1]]) else c("rn", h[[1]][-1])
  names(d) <- nm
  rn <- as.character(d$rn)
  d$rn <- NULL
  m <- as.matrix(d)
  suppressWarnings(storage.mode(m) <- "double")
  rownames(m) <- rn
  m[!duplicated(rn), , drop = FALSE]
}
ari <- function(x, y) {
  t <- table(x, y)
  n <- sum(t)
  s <- sum(choose(t, 2))
  a <- sum(choose(rowSums(t), 2))
  b <- sum(choose(colSums(t), 2))
  e <- a * b / choose(n, 2)
  m <- (a + b) / 2
  if (m == e) return(1)
  (s - e) / (m - e)
}

de_groups <- function(E, tg, lab) { # lab: named vector case sample -> subgroup label
  grp <- ifelse(tg$Category == "Control", "Control", lab[tg$Sample])
  keep <- !is.na(grp)
  E <- E[, tg$Sample[keep], drop = FALSE]
  t2 <- tg[keep, ]
  g <- factor(grp[keep], levels = c("Control", sort(unique(lab))))
  st <- factor(t2$Study)
  sx <- factor(t2$Sex)
  terms <- c("g", if (nlevels(st) > 1) "st", if (nlevels(sx) > 1) "sx")
  mk <- function(tt) model.matrix(as.formula(paste("~", paste(tt, collapse = " + "))))
  X <- mk(terms)
  while (qr(X)$rank < ncol(X) && length(terms) > 1) {
    terms <- terms[-length(terms)]
    X <- mk(terms)
  } # drop sex, then study (as in the differential expression analysis)
  fit <- eBayes(lmFit(E, X), trend = TRUE, robust = TRUE)
  res <- lapply(levels(g)[-1], function(s) {
    tt <- topTable(fit, coef = paste0("g", s), number = Inf, sort.by = "none")
    list(logFC = setNames(tt$logFC, rownames(tt)), adjP = setNames(tt$adj.P.Val, rownames(tt)))
  })
  names(res) <- levels(g)[-1]
  res
}

prof_val <- function(p) {
  v <- p$logFC
  if (PROFILE == "deg") v[is.na(p$adjP) | p$adjP > 0.05] <- 0
  v[is.na(v)] <- 0
  v
}
# 1 = save the profiles (real + random partitions) for 02_random_partition_null.R and stop before the networks
EXPORT <- gv("HDML_TSTRAT_EXPORT", "0") == "1"

#### One disease: relative profiles, clustering, DE of subgroups (real and random partitions) ####
codes <- intersect(
  sub("\\.txt$", "", list.files(paste0(base, "GeneExpressionMatrix"))),
  sub("\\.txt$", "", list.files(paste0(base, "DifferentialExpressions")))
)
codes <- intersect(codes, sub("\\.txt$", "", list.files(paste0(base, "Targets"))))
if (!length(codes)) stop(
  "no diseases found in ", base,
  " (GeneExpressionMatrix + DifferentialExpressions + Targets)"
)
log_cat("diseases with matrix, targets and DE table: %d\n", length(codes))

strat_one <- function(code) {
  set.seed(sum(utf8ToInt(code)) * 7919L)
  tg <- fread(paste0(base, "Targets/", code, ".txt"), sep = "\t", data.table = FALSE)
  tg <- tg[!duplicated(tg$Sample), ]
  E <- read_rn(paste0(base, "GeneExpressionMatrix/", code, ".txt"))
  tg <- tg[tg$Sample %in% colnames(E), ]
  E <- E[stats::complete.cases(E[, tg$Sample, drop = FALSE]), tg$Sample, drop = FALSE]
  tg$dataset <- sub("_[^_]+$", "", basename(dirname(dirname(tg$Path))))
  cas <- tg$Category == "Case"
  ctl <- tg$Category == "Control"
  nc <- sum(cas)
  info <- data.table(
    disease = code, n_cases = nc, n_controls = sum(ctl), n_studies = uniqueN(tg$Study[cas]),
    n_datasets = uniqueN(tg$dataset[cas]),
    k = 1L, silhouette = NA_real_, stability = NA_real_, ari_study = NA_real_, ari_dataset = NA_real_,
    sex_p = NA_real_, sizes = as.character(nc), accepted = FALSE, reason = ""
  )
  if (nc < 2 * MIN_SIZE) {
    info$reason <- "too few cases"
    return(list(info = info))
  }
  ## relative profiles
  strat <- paste(tg$Study, tg$Sex)
  Z <- matrix(NA_real_, nrow(E), nc, dimnames = list(rownames(E), tg$Sample[cas]))
  for (s in unique(strat[cas])) {
    ki <- which(cas & strat == s)
    ci <- which(ctl & strat == s)
    if (length(ci) < 3) ci <- which(ctl & tg$Study == tg$Study[ki[1]])
    if (length(ci) < 3) ci <- which(ctl)
    mu <- rowMeans(E[, ci, drop = FALSE])
    v <- rowSums((E[, ci, drop = FALSE] - mu)^2) / (length(ci) - 1)
    sv <- squeezeVar(v, df = length(ci) - 1)$var.post
    sv[!is.finite(sv) | sv <= 0] <- median(sv[is.finite(sv) & sv > 0])
    z <- (E[, ki, drop = FALSE] - mu) / sqrt(sv)
    # removes the error of the shared control mean (and any study x sex offset) so cases do not cluster by stratum
    if (CENTER && length(ki) >= 3) z <- z - rowMeans(z)
    Z[, tg$Sample[ki]] <- z
  }
  Z[Z > 10] <- 10
  Z[Z < -10] <- -10
  md <- apply(Z, 1, mad)
  Zs <- Z[order(-md)[seq_len(min(NFEAT, nrow(Z)))], , drop = FALSE]
  Dm <- 1 - cor(Zs)
  D <- as.dist(Dm)
  best <- NULL
  for (k in 2:min(KMAX, floor(nc / MIN_SIZE))) {
    p <- pam(D, k, diss = TRUE)
    sz <- tabulate(p$clustering, k)
    if (min(sz) < MIN_SIZE) next
    w <- p$silinfo$avg.width
    if (is.null(best) || w > best$w) best <- list(k = k, w = w, cl = p$clustering, sz = sz)
  }
  if (is.null(best)) {
    info$reason <- sprintf("no partition with all subgroups >= %d", MIN_SIZE)
    return(list(info = info))
  }
  stab <- mean(replicate(NBOOT, {
    s <- sort(sample(nc, round(0.8 * nc)))
    cl <- pam(as.dist(Dm[s, s]), best$k, diss = TRUE, cluster.only = TRUE)
    ari(cl, best$cl[s])
  }))
  st_c <- tg$Study[cas]
  ds_c <- tg$dataset[cas]
  sx_c <- tg$Sex[cas]
  info[, `:=`(
    k = best$k, silhouette = round(best$w, 3), stability = round(stab, 3),
    sizes = paste(best$sz, collapse = "/"),
    ari_study = if (uniqueN(st_c) > 1) round(ari(best$cl, st_c), 3) else NA_real_,
    ari_dataset = if (uniqueN(ds_c) > 1) round(ari(best$cl, ds_c), 3) else NA_real_,
    sex_p = if (uniqueN(sx_c) > 1) signif(fisher.test(table(best$cl, sx_c),
      simulate.p.value = TRUE,
      B = 2000
    )$p.value, 2) else NA_real_
  )]
  why <- c(
    if (best$w < SIL) "low silhouette", if (stab < STAB) "unstable",
    if (!KEEP_BATCH && !is.na(info$ari_study) && info$ari_study >= 0.5) "subgroups = studies"
  )
  if (length(why)) {
    info$reason <- paste(why, collapse = "; ")
    return(list(info = info))
  }
  info$accepted <- TRUE
  info$reason <- "accepted"
  lab <- setNames(paste0("sg", best$cl), tg$Sample[cas])
  real <- de_groups(E, tg, lab)
  # kept compact (non-zero values only)
  rand <- lapply(
    seq_len(NRAND),
    function(r) lapply(de_groups(E, tg, setNames(sample(lab), names(lab))), function(p) {
      v <- prof_val(p)
      i <- which(v != 0)
      list(i = i, x = unname(v[i]))
    })
  )
  mem <- data.table(
    disease = code, sample = names(lab), subgroup = paste0(code, "__", lab), study = st_c,
    dataset = ds_c, sex = sx_c
  )
  list(info = info, members = mem, real = real, rand = rand, genes = rownames(E))
}

t0 <- Sys.time()
RES <- mclapply(codes, function(cd) tryCatch(strat_one(cd),
  error = function(e) list(info = data.table(
    disease = cd, accepted = FALSE,
    reason = paste("ERROR:", conditionMessage(e))
  ))
),
mc.cores = CORES, mc.preschedule = FALSE
)
names(RES) <- codes
INFO <- rbindlist(lapply(RES, `[[`, "info"), fill = TRUE)
fwrite(INFO, paste0(out, "subgroups.txt"), sep = "\t")
MEM <- rbindlist(lapply(RES, `[[`, "members"))
if (nrow(MEM)) fwrite(MEM, paste0(out, "members.txt"), sep = "\t")
log_cat("\n== 1. Stratification (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
log_print(INFO[, .N, by = reason][order(-N)])
acc <- INFO[accepted == TRUE]
log_cat(
  "accepted: %d diseases, %d subgroups (cases in accepted diseases: %d)\n", nrow(acc), sum(acc$k),
  sum(acc$n_cases)
)
if (nrow(acc)) log_print(acc[
  ,
  .(disease, n_cases, n_studies, k, sizes, silhouette, stability, ari_study, ari_dataset, sex_p)
])
if (any(grepl("^ERROR", INFO$reason))) log_print(INFO[grepl("^ERROR", reason), .(disease, reason)])

#### Profiles ####
whole <- lapply(codes, function(cd) {
  d <- read_rn(paste0(base, "DifferentialExpressions/", cd, ".txt"))
  list(logFC = setNames(d[, "logFC"], rownames(d)), adjP = setNames(d[, "adj.P.Val"], rownames(d)))
})
names(whole) <- codes
mk_profiles <- function(which = c("real", "rand"), r = 1L) {
  which <- match.arg(which)
  P <- lapply(codes, function(cd) list(id = cd, disease = cd, sub = FALSE, v = prof_val(whole[[cd]])))
  for (cd in acc$disease) {
    L <- if (which == "real") RES[[cd]]$real else RES[[cd]]$rand[[r]]
    for (s in names(L)) {
      v <- if (which == "real") prof_val(L[[s]]) else {
        g <- RES[[cd]]$genes
        w <- setNames(numeric(length(g)), g)
        w[L[[s]]$i] <- L[[s]]$x
        w
      }
      P[[length(P) + 1]] <- list(id = paste0(cd, "__", s), disease = cd, sub = TRUE, v = v)
    }
  }
  P
}

## subgroup descriptions and DEG table (real partitions)
SP <- rbindlist(lapply(acc$disease, function(cd) rbindlist(lapply(names(RES[[cd]]$real), function(s) {
  p <- RES[[cd]]$real[[s]]
  sig <- which(p$adjP <= 0.05)
  up <- sig[p$logFC[sig] > 0]
  dn <- sig[p$logFC[sig] < 0]
  m <- RES[[cd]]$members[subgroup == paste0(cd, "__", s)]
  data.table(
    subgroup = paste0(cd, "__", s), disease = cd, n = nrow(m),
    studies = paste(names(table(m$study)), table(m$study), sep = ":", collapse = ","),
    female = sum(m$sex == "female"), male = sum(m$sex == "male"), n_up = length(up), n_down = length(dn),
    top_up = paste(head(names(sort(p$logFC[up], decreasing = TRUE)), 8), collapse = ","),
    top_down = paste(head(names(sort(p$logFC[dn])), 8), collapse = ",")
  )
}))))
if (nrow(SP)) {
  fwrite(SP, paste0(out, "subgroup_profiles.txt"), sep = "\t")
  WH <- rbindlist(lapply(
    codes[codes %in% acc$disease],
    function(cd) data.table(disease = cd, n_sDEG_whole = sum(whole[[cd]]$adjP <= 0.05, na.rm = TRUE))
  ))
  log_cat("\nsDEGs per subgroup vs whole disease (accepted diseases):\n")
  log_print(merge(SP[, .(subgroup, disease, n, female, male, n_up, n_down)], WH, by = "disease"))
  DEGT <- rbindlist(lapply(acc$disease, function(cd) rbindlist(lapply(names(RES[[cd]]$real), function(s) {
    p <- RES[[cd]]$real[[s]]
    sig <- which(p$adjP <= 0.05)
    if (!length(sig)) return(NULL)
    data.table(icd10 = paste0(cd, "__", s), gene = names(p$logFC)[sig], logfc = p$logFC[sig])
  }))))
  fwrite(DEGT, paste0(out, "ICD10_transcriptome_strat.txt"), sep = "\t")
}

#### Export for the random-partition null on MN5 (02_random_partition_null.R) ####
if (EXPORT) {
  cmp <- function(v, g) {
    i <- which(v != 0)
    list(i = match(names(v)[i], g), x = unname(v[i]))
  }
  EXP <- list(
    codes = codes, accepted = acc$disease, profile = PROFILE, nperm = NPERM, corr = CORR,
    nrand = NRAND, sets = list(), whole = list(), real = list(), rand = list()
  )
  for (cd in codes) {
    g <- names(whole[[cd]]$logFC)
    EXP$sets[[paste0("W:", cd)]] <- g
    EXP$whole[[cd]] <- c(
      list(id = cd, disease = cd, sub = FALSE, set = paste0("W:", cd)),
      cmp(prof_val(whole[[cd]]), g)
    )
  }
  for (cd in acc$disease) {
    g <- RES[[cd]]$genes
    EXP$sets[[paste0("E:", cd)]] <- g
    for (s in names(RES[[cd]]$real)) EXP$real[[paste0(cd, "__", s)]] <- c(list(
      id = paste0(cd, "__", s),
      disease = cd, sub = TRUE, set = paste0("E:", cd)
    ), cmp(prof_val(RES[[cd]]$real[[s]]), g))
  }
  for (r in seq_len(NRAND)) EXP$rand[[r]] <- unlist(lapply(acc$disease, function(cd) {
    L <- RES[[cd]]$rand[[r]]
    setNames(lapply(names(L), function(s) list(
      id = paste0(cd, "__", s), disease = cd, sub = TRUE,
      set = paste0("E:", cd), i = L[[s]]$i, x = L[[s]]$x
    )), paste0(cd, "__", names(L)))
  }), recursive = FALSE)
  ef <- paste0(out, "tstrat_export.rds")
  saveRDS(EXP, ef)
  log_cat(
    "\nexported %d whole profiles, %d subgroups and %d random partitions to %s (%.1f MB); networks are built by 02_random_partition_null.R\n",
    length(EXP$whole), length(EXP$real), NRAND, ef, file.size(ef) / 1e6
  )
  quit(save = "no")
}

#### Permutation network of profiles ####
net_perm <- function(P, nperm, seed = 20261209L) {
  genes <- sort(unique(unlist(lapply(P, function(p) names(p$v)))))
  np <- length(P)
  X <- matrix(0, length(genes), np, dimnames = list(genes, sapply(P, `[[`, "id")))
  M <- matrix(0, length(genes), np)
  for (j in seq_len(np)) {
    i <- match(names(P[[j]]$v), genes)
    X[i, j] <- P[[j]]$v
    M[i, j] <- 1
  }
  cosf <- function(Y) {
    num <- crossprod(Y)
    S <- crossprod(Y^2, M)
    num / sqrt(S * t(S))
  }
  obs <- cosf(X)
  obs[!is.finite(obs)] <- 0
  idx <- lapply(seq_len(np), function(j) which(M[, j] > 0))
  t1 <- Sys.time()
  for (r in 1:3) {
    Xp <- X
    for (j in seq_len(np)) {
      ii <- idx[[j]]
      Xp[ii, j] <- X[ii[sample.int(length(ii))], j]
    }
    cp <- cosf(Xp)
  }
  log_cat(
    "  %d profiles x %d genes: ~%.1f min estimated for %d permutations on %d cores\n", np,
    length(genes), as.numeric(difftime(Sys.time(), t1, units = "mins")) / 3 * nperm / CORES, nperm, CORES
  )
  ch <- split(seq_len(nperm), cut(seq_len(nperm), min(nperm, CORES * 4L), labels = FALSE))
  R <- mclapply(ch, function(rs) {
    cnt <- matrix(0, np, np)
    s1 <- cnt
    s2 <- cnt
    for (r in rs) {
      set.seed(seed + r)
      Xp <- X
      for (j in seq_len(np)) {
        ii <- idx[[j]]
        Xp[ii, j] <- X[ii[sample.int(length(ii))], j]
      } # whole profiles come first -> same streams in every network
      cp <- cosf(Xp)
      cp[!is.finite(cp)] <- 0
      cnt <- cnt + (cp >= obs)
      s1 <- s1 + cp
      s2 <- s2 + cp^2
    }
    list(cnt = cnt, s1 = s1, s2 = s2)
  }, mc.cores = CORES, mc.preschedule = FALSE)
  if (any(sapply(R, inherits, "try-error"))) stop(
    "permutations failed: ",
    R[sapply(R, inherits, "try-error")][[1]]
  )
  cnt <- Reduce(`+`, lapply(R, `[[`, "cnt"))
  s1 <- Reduce(`+`, lapply(R, `[[`, "s1"))
  s2 <- Reduce(`+`, lapply(R, `[[`, "s2"))
  mu <- s1 / nperm
  sdv <- sqrt(pmax(s2 / nperm - mu^2, 0))
  dis <- sapply(P, `[[`, "disease")
  sub <- sapply(P, `[[`, "sub")
  ut <- which(upper.tri(obs), arr.ind = TRUE)
  ut <- ut[dis[ut[, 1]] != dis[ut[, 2]], , drop = FALSE]
  E <- data.table(
    p1 = colnames(X)[ut[, 1]], p2 = colnames(X)[ut[, 2]], d1 = dis[ut[, 1]], d2 = dis[ut[, 2]],
    sub = sub[ut[, 1]] | sub[ut[, 2]],
    cosine = obs[ut], null_mean = mu[ut], null_sd = sdv[ut], count = cnt[ut]
  )
  E[, `:=`(z = (cosine - null_mean) / null_sd, p = count / nperm)]
  E[, padj := if (CORR == "bh") p.adjust(p, "BH") else pmin(1, p * .N)][, edge := padj <= 0.05 & cosine > 0]
  list(E = E, X = X)
}
dis_net <- function(E) {
  e <- E[edge == TRUE][, `:=`(a = pmin(d1, d2), b = pmax(d1, d2))]
  e[, .(weight = max(cosine), via_whole = any(!sub), via_sub = any(sub), n_profile_pairs = .N), by = .(a, b)]
}

log_cat("\n== 2. Profile networks (%d permutations each)\n", NPERM)
t0 <- Sys.time()
PR <- mk_profiles("real")
NR <- net_perm(PR, NPERM)
log_cat(
  "real: %d profiles (%d subgroups), %d profile edges, %.1f min\n", length(PR),
  sum(sapply(PR, `[[`, "sub")), sum(NR$E$edge), as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
fwrite(NR$E[edge == TRUE], paste0(out, "profile_edges_real.txt"), sep = "\t")
DN <- dis_net(NR$E)
RANDN <- list()
for (r in seq_len(if (nrow(acc)) NRAND else 0L)) {
  t0 <- Sys.time()
  NX <- net_perm(mk_profiles("rand", r), NPERM)
  RANDN[[r]] <- dis_net(NX$E)
  if (r == 1) fwrite(NX$E[edge == TRUE], paste0(out, "profile_edges_random1.txt"), sep = "\t")
  log_cat(
    "random partition %d: %d profile edges, %.1f min\n", r, sum(NX$E$edge),
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  )
}

#### Comparison with the current transcriptome layer ####
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
LT <- paste0("MultiplexAnalysis/layer_list_", ml, ".tsv")
lt <- if (file.exists(LT)) fread(LT, header = FALSE, sep = "\t") else NULL
tl <- if (!is.null(lt)) grep("transcript", lt[[2]], value = TRUE)[1] else NA
whole_keys <- DN[via_whole == TRUE, pk(a, b)]
if (!is.na(tl)) {
  cur <- fread(lt[[1]][lt[[2]] == tl], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  setnames(cur, c("a", "b"))
  ck <- unique(pk(cur$a, cur$b))
  cn_nodes <- unique(c(cur$a, cur$b))
  log_cat(
    "\n== 3. Reproduction of the current layer '%s' (%s)\n  profile codes found among its nodes: %d / %d\n  current edges %d | rebuilt whole-disease edges %d | shared %d | Jaccard %.2f\n",
    tl, lt[[1]][lt[[2]] == tl], sum(codes %in% cn_nodes), length(codes), length(ck), length(whole_keys),
    length(intersect(ck, whole_keys)), length(intersect(ck, whole_keys)) /
      max(1, length(union(ck, whole_keys)))
  )
  if (sum(codes %in% cn_nodes) < 0.8 *
    length(codes)) log_cat(
    "  WARNING: many SHDC codes are not nodes of the layer; examples not found: %s\n",
    paste(head(setdiff(codes, cn_nodes), 10), collapse = ", ")
  )
} else log_cat("\n(no %s or no transcriptome layer in it: reproduction check skipped)\n", LT)

#### Evaluation against the comorbidity networks ####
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
EPI <- lapply(files, read_como)
names(EPI) <- c("Denmark", "Catalonia")[seq_along(files)]
is_clean <- function(k) {
  s <- tstrsplit(k, " ")
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(s[[1]], 1, 1)
  l2 <- substr(s[[2]], 1, 1)
  t1 <- tn(s[[1]])
  t2 <- tn(s[[2]])
  same <- l1 == l2 & !is.na(t1) & !is.na(t2) & t1 == t2
  !same & l1 != "R" & l2 != "R"
}
U <- toupper(codes)
allp <- combn(sort(U), 2)
allk <- paste(allp[1, ], allp[2, ])
SETS <- lapply(EPI, function(e) {
  k <- unique(pk(e$a, e$b))
  k[k %in% allk]
})
if (length(EPI) == 2) {
  cu <- intersect(EPI[[1]]$universe, EPI[[2]]$universe)
  s <- tstrsplit(allk, " ")
  inb <- s[[1]] %in% cu & s[[2]] %in% cu
  SETS$Replicated <- intersect(SETS[[1]], SETS[[2]])
  SETS$`Denmark only` <- setdiff(SETS[[1]][SETS[[1]] %in% allk[inb]], SETS[[2]])
  SETS$`Catalonia only` <- setdiff(SETS[[2]][SETS[[2]] %in% allk[inb]], SETS[[1]])
}
evalnet <- function(keys_all, keys_new, nm, clean) {
  P_ <- if (clean) allk[is_clean(allk)] else allk
  ka <- intersect(toupper(keys_all), P_)
  kn <- intersect(toupper(keys_new), P_)
  kw <- setdiff(ka, kn)
  rbindlist(lapply(names(SETS), function(s) {
    C <- intersect(SETS[[s]], P_)
    notw <- setdiff(P_, kw)
    data.table(
      network = nm, clean = clean, set = s, pairs = length(P_), comorbid = length(C), edges = length(ka),
      density = length(ka) / length(P_),
      recovered = length(intersect(ka, C)), recall = length(intersect(ka, C)) / max(1, length(C)),
      precision = length(intersect(ka, C)) / max(1, length(ka)),
      new_edges = length(kn), new_comorbid = length(intersect(kn, C)),
      new_precision = length(intersect(kn, C)) / max(1, length(kn)),
      base_rate_nonwhole = length(intersect(notw, C)) / max(1, length(notw))
    )
  }))
}
EV <- list()
for (cl in c(FALSE, TRUE)) {
  EV[[length(EV) + 1]] <- evalnet(whole_keys, character(0), "whole (rebuilt)", cl)
  if (!is.na(tl)) EV[[length(EV) + 1]] <- evalnet(ck, character(0), "whole (current layer)", cl)
  EV[[length(EV) + 1]] <- evalnet(DN[, pk(a, b)], DN[via_sub & !via_whole, pk(a, b)], "stratified", cl)
  for (r in seq_along(RANDN)) EV[[length(EV) + 1]] <- evalnet(
    RANDN[[r]][, pk(a, b)],
    RANDN[[r]][via_sub & !via_whole, pk(a, b)], paste0("random partition ", r), cl
  )
}
EV <- rbindlist(EV)[, `:=`(fold_recall_density = recall / density, fold_new = new_precision /
  base_rate_nonwhole)]
fwrite(EV, paste0(out, "evaluation.txt"), sep = "\t")
log_cat(
  "\n== 4. Recovery of comorbidities (universe: all pairs of the %d diseases with transcriptome profiles)\n",
  length(U)
)
for (cl in c(FALSE, TRUE)) {
  log_cat("\n-- %s pairs\n", if (cl) "clean (different ICD-10 block, no R codes)" else "all")
  x <- EV[clean == cl]
  x[, net := ifelse(grepl("^random", network), "random partitions (mean)", network)]
  S <- x[, .(
    edges = mean(edges), recovered = mean(recovered), recall = mean(recall), precision = mean(precision),
    fold_recall_density = mean(fold_recall_density),
    new_edges = mean(new_edges), new_comorbid = mean(new_comorbid), new_precision = mean(new_precision),
    fold_new = mean(fold_new)
  ), by = .(set, net)]
  log_print(S[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
  if (length(RANDN)) {
    cmp <- x[, .(
      real_new_comorbid = new_comorbid[network == "stratified"],
      random_new_comorbid = paste(new_comorbid[grepl("^random", network)], collapse = ","),
      real_fold_new = round(fold_new[network == "stratified"], 2),
      random_fold_new = paste(round(fold_new[grepl("^random", network)], 2), collapse = ",")
    ), by = set]
    log_cat("real subgroups vs random partitions (edges added beyond the whole-disease network):\n")
    log_print(cmp)
  }
}

#### New comorbid edges found through subgroups, with the genes driving them ####
X <- NR$X
NE <- NR$E[edge == TRUE & sub == TRUE][, key := toupper(pk(d1, d2))][!key %in% toupper(whole_keys)]
if (nrow(NE)) {
  NE[, `:=`(Denmark = key %in% SETS$Denmark, Catalonia = key %in% SETS$Catalonia, Replicated = key %in%
    SETS$Replicated, clean = is_clean(key))]
  NE[, shared_genes := mapply(function(p1, p2) {
    x <- X[, p1] * X[, p2]
    g <- names(sort(x[x > 0], decreasing = TRUE))[1:min(10, sum(x > 0))]
    paste(paste0(g, ifelse(X[g, p1] > 0, "+", "-")), collapse = ",")
  }, p1, p2)]
  NE <- NE[order(-(Denmark | Catalonia), -z)]
  fwrite(NE, paste0(out, "new_comorbid_edges.txt"), sep = "\t")
  log_cat(
    "\n== 5. Disease pairs connected only through subgroups: %d profile pairs (%d disease pairs); comorbid: DK %d, CAT %d, replicated %d\n",
    nrow(NE), uniqueN(NE$key), uniqueN(NE[Denmark == TRUE]$key), uniqueN(NE[Catalonia == TRUE]$key),
    uniqueN(NE[Replicated == TRUE]$key)
  )
  log_print(head(NE[
    Denmark | Catalonia,
    .(p1, p2, cosine = round(cosine, 3), z = round(z, 1), Denmark, Catalonia, clean, shared_genes)
  ], 25))
}

#### Networks and layer lists for the layer recovery script ####
write_net <- function(D, suffix) {
  nd <- paste0("MultiplexAnalysis/Networks_", ml, "_", suffix, "/")
  dir.create(nd, showWarnings = FALSE, recursive = TRUE)
  f <- paste0(nd, "transcriptome.txt")
  fwrite(D[, .(node1 = a, node2 = b, weight)], f, sep = "\t")
  if (!is.na(tl)) {
    l2 <- copy(lt)
    l2[[1]][l2[[2]] == tl] <- f
    fwrite(l2, paste0("MultiplexAnalysis/layer_list_", ml, "_", suffix, ".tsv"),
      sep = "\t",
      col.names = FALSE
    )
  }
  f
}
write_net(DN[via_whole == TRUE], "twhole")
write_net(DN, "tstrat")
if (length(RANDN)) write_net(RANDN[[1]], "trand1")
log_cat(
  "\nwritten: %s and MultiplexAnalysis/Networks_%s_{twhole,tstrat,trand1}/transcriptome.txt (+ layer_list_%s_*.tsv)\nnext: HDML_NULL=10000 HDML_CLEAN=1 Rthe interlayer step_layer_recovery.R %s_tstrat <dk>,<cat> layers 30\n",
  out, ml, ml, ml
)
