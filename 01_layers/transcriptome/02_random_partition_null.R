## Null distribution of the stratified transcriptome layer from random partitions (job array).
##
## Usage:
##   Rscript 02_random_partition_null.R <export.rds> <task> <reps_per_task> [cores]
##   Rscript 02_random_partition_null.R <export.rds> combine <dk_file>,<cat_file>
## Task 0 is the real partition; tasks >= 1 are random ones.
## Output: MultiplexAnalysis/TranscriptomeStratNull/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(parallel)
})
options(datatable.optimize = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rthe interlayer step_random_partition_null.R <export.rds> <task|combine> <reps_per_task|dk,cat> [cores]")
task <- args[2]
od <- Sys.getenv("HDML_TSTRAT_NULLDIR", "MultiplexAnalysis/TranscriptomeStratNull/")
dir.create(od, recursive = TRUE, showWarnings = FALSE)
metaf <- paste0(od, "export_meta.rds")
partf <- function(t) paste0(od, sprintf("part_%03d.rds", as.integer(t)))
if (task == "split") { # one small file per array task, so no task has to load the whole export
  k <- as.integer(args[3])
  EXP <- readRDS(args[1])
  meta <- EXP[c("codes", "accepted", "profile", "nperm", "corr", "nrand")]
  saveRDS(meta, metaf)
  saveRDS(c(meta, list(sets = EXP$sets, whole = EXP$whole, real = EXP$real, rand = list())), partf(0))
  nt <- ceiling(length(EXP$rand) / k)
  for (t in seq_len(nt)) {
    reps <- ((t - 1) * k + 1):min(t * k, length(EXP$rand))
    rl <- EXP$rand[reps]
    names(rl) <- reps
    saveRDS(c(meta, list(sets = EXP$sets, whole = EXP$whole, real = list(), rand = rl)), partf(t))
  }
  cat(sprintf("written %s ... %s (%d parts); launch the array with --array=0-%d\n", partf(0), partf(nt), nt +
    1, nt))
  quit(save = "no")
}
if (task == "combine" && file.exists(metaf)) EXP <- readRDS(metaf) else if (task != "combine" &&
  file.exists(partf(task))) EXP <- readRDS(partf(task)) else {
  EXP <- readRDS(args[1])
  if (task != "combine") saveRDS(EXP[c("codes", "accepted", "profile", "nperm", "corr", "nrand")], metaf)
}
NPERM <- as.integer(Sys.getenv("HDML_TSTRAT_NPERM", as.character(EXP$nperm)))
CORR <- EXP$corr
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))

#### Network of one profile set (sparse) ####
if (task != "combine") {
  genes <- sort(unique(unlist(EXP$sets)))
  gidx <- lapply(EXP$sets, function(g) match(g, genes))
  EXP$sets <- NULL
  invisible(gc())
}
net_sparse <- function(P, cores, seed = 20261209L) {
  np <- length(P)
  pres <- lapply(P, function(p) gidx[[p$set]])
  nzr <- lapply(P, function(p) gidx[[p$set]][p$i])
  nzx <- lapply(P, `[[`, "x")
  jj <- rep(seq_len(np), lengths(nzx))
  xx <- unlist(nzx)
  M <- matrix(0, length(genes), np)
  for (j in seq_len(np)) M[pres[[j]], j] <- 1
  build <- function(rows) sparseMatrix(i = unlist(rows), j = jj, x = xx, dims = c(length(genes), np))
  cosf <- function(Y) {
    num <- as.matrix(crossprod(Y))
    S <- as.matrix(crossprod(Y^2, M))
    o <- num / sqrt(S * t(S))
    o[!is.finite(o)] <- 0
    o
  }
  obs <- cosf(build(nzr))
  perm_rows <- function(r) {
    set.seed(seed + r) # whole profiles come first -> identical streams in every network
    lapply(seq_len(np), function(j) {
      n <- length(nzx[[j]])
      if (!n) integer(0) else pres[[j]][sample.int(length(pres[[j]]), n)]
    })
  }
  t1 <- Sys.time()
  invisible(cosf(build(perm_rows(1))))
  dt <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  cat(sprintf(
    "  %d profiles, %d non-zero values: %.2f s per permutation -> ~%.1f min for %d permutations on %d cores\n",
    np, length(xx), dt, dt * NPERM / cores / 60, NPERM, cores
  ))
  ch <- split(seq_len(NPERM), cut(seq_len(NPERM), min(NPERM, cores * 4L), labels = FALSE))
  R <- mclapply(ch, function(rs) {
    cnt <- matrix(0, np, np)
    s1 <- cnt
    s2 <- cnt
    for (r in rs) {
      cp <- cosf(build(perm_rows(r)))
      cnt <- cnt + (cp >= obs)
      s1 <- s1 + cp
      s2 <- s2 + cp^2
      if (r %% 20 == 0) invisible(gc())
    }
    list(cnt = cnt, s1 = s1, s2 = s2)
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- sapply(R, function(x) is.null(x) || inherits(x, "try-error"))
  if (any(bad)) stop(sprintf(
    "%d of %d permutation chunks were lost (worker killed, usually out of memory): nothing saved; use fewer worker cores (4th argument) or more memory",
    sum(bad), length(R)
  ))
  cnt <- Reduce(`+`, lapply(R, `[[`, "cnt"))
  s1 <- Reduce(`+`, lapply(R, `[[`, "s1"))
  s2 <- Reduce(`+`, lapply(R, `[[`, "s2"))
  mu <- s1 / NPERM
  sdv <- sqrt(pmax(s2 / NPERM - mu^2, 0))
  ids <- sapply(P, `[[`, "id")
  dis <- sapply(P, `[[`, "disease")
  sub <- sapply(P, `[[`, "sub")
  ut <- which(upper.tri(obs), arr.ind = TRUE)
  ut <- ut[dis[ut[, 1]] != dis[ut[, 2]], , drop = FALSE]
  E <- data.table(
    p1 = ids[ut[, 1]], p2 = ids[ut[, 2]], d1 = dis[ut[, 1]], d2 = dis[ut[, 2]], sub = sub[ut[, 1]] |
      sub[ut[, 2]],
    cosine = obs[ut], null_mean = mu[ut], null_sd = sdv[ut], count = cnt[ut]
  )
  E[, `:=`(z = (cosine - null_mean) / null_sd, p = count / NPERM)]
  E[, padj := if (CORR == "bh") p.adjust(p, "BH") else pmin(1, p * .N)][, edge := padj <= 0.05 & cosine > 0]
  E
}
dis_net <- function(E) {
  e <- E[edge == TRUE][, `:=`(a = pmin(d1, d2), b = pmax(d1, d2))]
  e[, .(weight = max(cosine), via_whole = any(!sub), via_sub = any(sub), n_profile_pairs = .N), by = .(a, b)]
}

#### Network tasks ####
if (task != "combine") {
  k <- as.integer(args[3])
  task <- as.integer(task)
  cores <- if (length(args) >= 4) as.integer(args[4]) else as.integer(Sys.getenv(
    "SLURM_CPUS_PER_TASK",
    max(1L, detectCores() - 1L)
  ))
  W <- unname(EXP$whole)
  if (task == 0 && file.exists(paste0(od, "net_real.rds"))) {
    cat("real network already done\n")
    quit(save = "no")
  }
  if (task == 0) {
    EXP$rand <- NULL
    invisible(gc()) # keep in memory only what this task needs (forked workers share it)
    cat(sprintf(
      "task 0: real subgroups (%d whole + %d subgroup profiles), %d permutations\n", length(W),
      length(EXP$real), NPERM
    ))
    t0 <- Sys.time()
    E <- net_sparse(c(W, unname(EXP$real)), cores)
    D <- dis_net(E)
    saveRDS(D, paste0(od, "net_real.rds"))
    fwrite(E[edge == TRUE], paste0(od, "profile_edges_real.txt"), sep = "\t")
    cat(sprintf(
      "real: %d profile edges, %d disease edges (%d through whole profiles), %.1f min\n",
      sum(E$edge), nrow(D), sum(D$via_whole), as.numeric(difftime(Sys.time(), t0, units = "mins"))
    ))
  } else {
    if (!is.null(names(EXP$rand))) {
      RL <- EXP$rand
      reps <- as.integer(names(RL))
    } else {
      reps <- ((task - 1) * k + 1):(task * k)
      reps <- reps[reps <= length(EXP$rand)]
      RL <- EXP$rand[reps]
      names(RL) <- reps
    }
    if (!length(reps)) {
      cat("no random partitions for this task\n")
      quit(save = "no")
    }
    EXP$rand <- NULL
    EXP$real <- NULL
    invisible(gc())
    for (r in reps) {
      f <- paste0(od, sprintf("net_rand_%03d.rds", r))
      if (file.exists(f)) {
        cat(sprintf("random %d already done\n", r))
        next
      }
      t0 <- Sys.time()
      D <- dis_net(net_sparse(c(W, unname(RL[[as.character(r)]])), cores))
      saveRDS(D, f)
      cat(sprintf(
        "random %d: %d disease edges, %.1f min\n", r, nrow(D),
        as.numeric(difftime(Sys.time(), t0, units = "mins"))
      ))
    }
  }
  quit(save = "no")
}

#### Combine: real vs random partitions ####
files <- strsplit(args[3], ",")[[1]]
EXC <- toupper(trimws(strsplit(Sys.getenv("HDML_TSTRAT_EXCLUDE", ""), ",")[[1]]))
EXC <- EXC[nzchar(EXC)]
# e.g. HDML_TSTRAT_EXCLUDE=J45,F31,G30,I73
sfx <- if (length(EXC)) paste0("_excl_", paste(EXC, collapse = "-")) else ""
report <- paste0(od, "report_null", sfx, ".txt")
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
EPI <- lapply(files, read_como)
names(EPI) <- c("Denmark", "Catalonia")[seq_along(files)]
U <- toupper(EXP$codes)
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
if (!file.exists(paste0(od, "net_real.rds"))) stop("net_real.rds missing: run task 0 first")
REAL <- readRDS(paste0(od, "net_real.rds"))
rf <- sort(list.files(od, "^net_rand_[0-9]+\\.rds$", full.names = TRUE))
RAND <- lapply(rf, readRDS)
nR <- length(RAND)
# edges added only through subgroups of excluded diseases
drop_exc <- function(D) if (length(EXC)) D[!(via_sub & !via_whole &
  (toupper(a) %in% EXC | toupper(b) %in% EXC))] else D
REAL <- drop_exc(REAL)
RAND <- lapply(RAND, drop_exc)
if (length(EXC)) cat(sprintf(
  "excluded subgroups of: %s (their subgroup-only edges are removed from the real and every random network)\n",
  paste(EXC, collapse = ", ")
), file = report, append = TRUE)
log_cat(
  "42 combine | %s | real + %d random partitions | %d permutations per network | profile=%s\n",
  format(Sys.time()), nR, NPERM, EXP$profile
)
whole_keys <- toupper(REAL[via_whole == TRUE, pk(a, b)])
chk <- sapply(RAND, function(D) setequal(toupper(D[via_whole == TRUE, pk(a, b)]), whole_keys))
log_cat(
  "whole-disease edges identical in the real and in %d/%d random networks (expected: all)\n", sum(chk),
  nR
)
metrics <- function(D, clean) {
  P_ <- if (clean) allk[is_clean(allk)] else allk
  ka <- intersect(toupper(D[, pk(a, b)]), P_)
  kn <- intersect(toupper(D[via_sub & !via_whole, pk(a, b)]), P_)
  notw <- setdiff(P_, intersect(whole_keys, P_))
  rbindlist(lapply(names(SETS), function(s) {
    C <- intersect(SETS[[s]], P_)
    base <- length(intersect(notw, C)) / max(1, length(notw))
    prec_new <- length(intersect(kn, C)) / max(1, length(kn))
    data.table(
      set = s, clean = clean, edges = length(ka), recovered = length(intersect(ka, C)),
      recall_over_density = (length(intersect(ka, C)) / max(1, length(C))) / (length(ka) / length(P_)),
      new_edges = length(kn), new_comorbid = length(intersect(kn, C)), fold_new = prec_new / base
    )
  }))
}
MR <- rbindlist(lapply(c(FALSE, TRUE), function(cl) metrics(REAL, cl)))[, net := "real"]
MX <- rbindlist(lapply(
  seq_len(nR),
  function(r) rbindlist(lapply(c(FALSE, TRUE), function(cl) metrics(RAND[[r]], cl)))[
    ,
    net := paste0("rand", r)
  ]
))
fwrite(rbind(MR, MX), paste0(od, "null_metrics", sfx, ".txt"), sep = "\t")
ms <- c("new_comorbid", "fold_new", "recovered", "recall_over_density", "new_edges")
S <- rbindlist(lapply(ms, function(m) merge(MR[, .(set, clean, real = get(m))], MX[, .(
  rand_mean = mean(get(m), na.rm = TRUE), rand_sd = sd(get(m), na.rm = TRUE),
  rand_min = min(get(m), na.rm = TRUE), rand_max = max(get(m), na.rm = TRUE)
), by = .(set, clean)], by = c("set", "clean"))[, metric := m]))
S <- merge(S, rbindlist(lapply(
  ms,
  function(m) MX[MR[, .(set, clean, rv = get(m))], on = .(set, clean)][,
    .(n_ge = sum(get(m) >= rv, na.rm = TRUE)),
    by = .(set, clean)
  ][, metric := m]
)),
by = c("set", "clean", "metric")
)
S[, `:=`(p_emp = (n_ge + 1) / (nR + 1), z = (real - rand_mean) / rand_sd)]
S <- S[order(clean, match(metric, ms), set)]
fwrite(S, paste0(od, "null_summary", sfx, ".txt"), sep = "\t")
log_cat(
  "\nReal subgroups vs %d random partitions (same diseases and subgroup sizes). p_emp = (random >= real + 1) / (R + 1)\n",
  nR
)
for (cl in c(FALSE, TRUE)) {
  log_cat("\n-- %s pairs\n", if (cl) "clean" else "all")
  log_print(S[clean == cl, .(metric, set,
    real = signif(real, 3), rand_mean = signif(rand_mean, 3),
    rand_sd = signif(rand_sd, 3), rand_max = signif(rand_max, 3), n_ge, p_emp = signif(p_emp, 2),
    z = round(z, 1)
  )])
}
pdf(paste0(od, "null_distributions", sfx, ".pdf"), width = 11, height = 7)
for (cl in c(FALSE, TRUE)) for (m in c("new_comorbid", "fold_new")) {
  op <- par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (s in names(SETS)) {
    v <- MX[set == s & clean == cl][[m]]
    rv <- MR[set == s & clean == cl][[m]]
    v <- v[is.finite(v)]
    if (!length(v)) {
      plot.new()
      next
    }
    hist(v,
      breaks = 20, xlim = range(c(v, rv), na.rm = TRUE), col = "grey80", border = "white",
      main = sprintf("%s (%s)", s, if (cl) "clean" else "all"), xlab = m
    )
    abline(v = rv, col = "firebrick", lwd = 2)
    mtext(sprintf("real %.3g | p = %.2g", rv, S[set == s & clean == cl & metric == m]$p_emp), cex = 0.8)
  }
  par(op)
}
invisible(dev.off())
log_cat("\nwritten: %snull_summary%s.txt, null_metrics%s.txt, null_distributions%s.pdf\n", od, sfx, sfx, sfx)
