## Disease modules of the multiplex with MolTi at several resolutions.
##
## Usage:
##   Rscript 05_modules_molti.R prepare <ml> [variant=all] [res_from] [res_to] [res_step]
##   MOLTI=/path/to/molti-console bash run_molti.sh        (inside the folder written above)
##   Rscript 05_modules_molti.R analyze <ml> <comorbidity_files> [variant] [res_from] [res_to] [n_null=1000]
## variant: all | drop:<layers> | only:<layers>
## MolTi: https://github.com/gilles-didier/MolTi-DREAM
## Output: MultiplexAnalysis/MolTi_<ml>/<variant>/

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
options(width = 230, datatable.print.nrows = 100, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
ml <- args[2]
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
fmt_res <- function(x) as.character(x)

#### Prepare ####
if (mode == "prepare") {
  variant <- if (length(args) >= 3) args[3] else "all"
  r0 <- if (length(args) >= 4) as.numeric(args[4]) else 0.5
  r1 <- if (length(args) >= 5) as.numeric(args[5]) else 10
  rs <- if (length(args) >= 6) as.numeric(args[6]) else 0.5
  lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
  labels <- lt[[2]]
  use <- if (variant == "all") labels else if (grepl("^drop:", variant)) setdiff(
    labels,
    strsplit(sub("^drop:", "", variant), ",")[[1]]
  ) else if (grepl(
    "^only:",
    variant
  )) strsplit(
    sub("^only:", "", variant),
    ","
  )[[1]] else stop("variant: all | drop:<layer> | only:<layer>")
  if (!all(use %in% labels)) stop("unknown layer; available: ", paste(labels, collapse = ", "))
  vdir <- paste0("MultiplexAnalysis/MolTi_", ml, "/", gsub(":", "-", variant), "/")
  dir.create(paste0(vdir, "layers"), showWarnings = FALSE, recursive = TRUE)
  dir.create(paste0(vdir, "partitions"), showWarnings = FALSE)
  for (lay in use) {
    e <- fread(lt[[1]][match(lay, lt[[2]])], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
    colnames(e) <- c("a", "b")
    e <- e[!is.na(b) & a != b]
    e[, `:=`(lo = pmin(a, b), hi = pmax(a, b))]
    e <- unique(e[, .(lo, hi)])
    fwrite(e, paste0(vdir, "layers/", lay, ".txt"), sep = "\t", col.names = FALSE)
    cat(sprintf("layer %-12s %7d edges\n", lay, nrow(e)))
  }
  res <- seq(r0, r1, by = rs)
  sh <- c(
    "#!/bin/bash", "# Runs MolTi (molti-console) on the layers of this folder at each resolution.",
    "# Usage: MOLTI=/path/to/molti-console bash run_molti.sh",
    "cd \"$(dirname \"$0\")\"", "MOLTI=${MOLTI:-molti-console}", "mkdir -p partitions",
    sprintf("for res in %s; do", paste(fmt_res(res), collapse = " ")),
    "  echo \"resolution $res\"", "  $MOLTI -o partitions/$res.csv -p $res layers/*.txt > /dev/null", "done",
    "rm -f partitions/*_effectif.csv"
  )
  writeLines(sh, paste0(vdir, "run_molti.sh"))
  cat(sprintf(
    "\nFolder: %s\n  %d layers, %d resolutions (%s ... %s)\nNext: MOLTI=/path/to/molti-console bash %srun_molti.sh\n",
    vdir, length(use), length(res), fmt_res(res[1]), fmt_res(tail(res, 1)), vdir
  ))
  quit(save = "no")
}
if (mode != "analyze") stop("mode must be prepare | analyze")

#### Analyze ####
suppressPackageStartupMessages(library(igraph))
files <- strsplit(args[3], ",")[[1]]
variant <- if (length(args) >= 4) args[4] else "all"
r_from <- if (length(args) >= 5) as.numeric(args[5]) else -Inf
r_to <- if (length(args) >= 6) as.numeric(args[6]) else Inf
n_null <- if (length(args) >= 7) as.integer(args[7]) else 1000L
focus <- if (length(args) >= 8) args[8] else "U07"
ndd <- strsplit(if (length(args) >= 9) args[9] else "G30,G20,F03,G31,G35,G10,G12,G23,F01,F02,F00", ",")[[1]]
stable <- if (length(args) >= 10) as.numeric(args[10]) else 0.8
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
# 1 = comorbid pairs restricted to clean pairs: not in the same ICD-10 block (same letter and tens) and no R code (as in 31, 38 and 46)
CLEAN <- Sys.getenv("HDML_CLEAN", "0") == "1"
clean_keep <- function(x1, x2) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(x1, 1, 1)
  l2 <- substr(x2, 1, 1)
  !(l1 == l2 & tn(x1) == tn(x2)) & l1 != "R" & l2 != "R"
}
vdir <- paste0("MultiplexAnalysis/MolTi_", ml, "/", gsub(":", "-", variant), "/")
out_dir <- paste0(vdir, "analysis", if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
set.seed(20251123)

#### Partitions ####
pf <- list.files(paste0(vdir, "partitions"), pattern = "^[0-9.]+\\.csv$", full.names = TRUE)
resv <- as.numeric(sub("\\.csv$", "", basename(pf)))
o <- order(resv)
pf <- pf[o]
resv <- resv[o]
k <- resv >= r_from & resv <= r_to
pf <- pf[k]
resv <- resv[k]
if (!length(pf)) stop("no partitions in ", vdir, "partitions")
read_part <- function(f) {
  x <- trimws(readLines(f, warn = FALSE))
  isc <- grepl("^ClusterID", x)
  cl <- cumsum(isc)
  keep <- !isc & nzchar(x) & !grepl("^#", x)
  data.table(node = x[keep], cl = cl[keep])
}
P <- lapply(pf, read_part)
nodes <- sort(unique(unlist(lapply(P, `[[`, "node"))))
nN <- length(nodes)
R <- length(pf)
CL <- matrix(NA_integer_, nN, R, dimnames = list(nodes, fmt_res(resv)))
for (r in seq_len(R)) CL[match(P[[r]]$node, nodes), r] <- P[[r]]$cl
log_cat("%d diseases, %d resolutions (%s)\n", nN, R, paste(fmt_res(resv), collapse = " "))
if (CLEAN) log_cat("HDML_CLEAN=1: comorbid pairs restricted to clean pairs (no same ICD-10 block, no R code); use HDML_OUT_TAG=clean\n")
sizes <- function(cl) {
  t <- table(cl[!is.na(cl)])
  as.integer(t)
}
desc <- rbindlist(lapply(seq_len(R), function(r) {
  s <- sizes(CL[, r])
  data.table(
    resolution = resv[r], n_clusters = length(s), median_size = median(s), max_size = max(s),
    pct_in_largest = round(100 * max(s) / nN, 1), singletons = sum(s == 1), clusters_ge5 = sum(s >= 5)
  )
}))
log_cat("\n################ partitions ################\n")
log_print(desc)
fwrite(desc, paste0(out_dir, "partitions_summary.txt"), sep = "\t")

## pairwise co-clustering counts over resolutions (diseases x diseases)
Fc <- matrix(0, nN, nN, dimnames = list(nodes, nodes))
for (r in seq_len(R)) {
  ok <- !is.na(CL[, r])
  Z <- sparseMatrix(i = which(ok), j = CL[ok, r], x = 1, dims = c(nN, max(CL[, r], na.rm = TRUE)))
  Fc <- Fc + as.matrix(tcrossprod(Z))
}
Ff <- Fc / R
msize <- rowSums(Fc) / R # co-clustering frequency; mean size of the cluster of each disease
chap <- substr(nodes, 1, 1)
names(chap) <- nodes

#### Epidemiological networks ####
tags <- sub("\\.[^.]*$", "", basename(files))
EPI <- list()
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  a <- toupper(as.character(cm[[1]]))
  b <- toupper(as.character(cm[[2]]))
  ok <- a %in% nodes & b %in% nodes & a != b & (!CLEAN | clean_keep(a, b))
  e <- unique(data.table(a = pmin(a[ok], b[ok]), b = pmax(a[ok], b[ok])))
  univ <- sort(unique(c(toupper(as.character(cm[[1]])), toupper(as.character(cm[[2]])))))
  univ <- univ[univ %in% nodes]
  EPI[[tags[k]]] <- list(e = e, u = match(e$a, nodes), v = match(e$b, nodes), univ = match(univ, nodes))
  log_cat("%s: %d comorbid pairs among %d diseases of the partitions\n", tags[k], nrow(e), length(univ))
}

#### C-modules defined first (their null is computed in the same rewiring loop as A) ####
adj <- Ff >= stable
diag(adj) <- FALSE
gm <- graph_from_adjacency_matrix(adj * 1, mode = "undirected")
comp <- components(gm)
msz <- table(comp$membership)
big <- as.integer(names(msz)[msz >= 3])
modid <- rep(NA_integer_, nN)
for (j in seq_along(big)) modid[comp$membership == big[j]] <- j
nmod <- length(big)
log_cat("\nstable modules (co-clustering in >= %.0f%% of resolutions, size >= 3): %d\n", 100 * stable, nmod)

#### A + C: epidemiology vs partitions, null by rewiring the epidemiological network and by permuting labels ####
within_res <- function(u, v, CLm) colSums(CLm[u, , drop = FALSE] == CLm[v, , drop = FALSE], na.rm = TRUE)
resA <- list()
resC <- list()
for (tg in tags) {
  ep <- EPI[[tg]]
  if (nrow(ep$e) < 10) next
  obsA <- within_res(ep$u, ep$v, CL)
  obsC <- if (nmod) {
    w <- modid[ep$u] == modid[ep$v]
    tabulate(modid[ep$u][which(w)], nmod)
  } else integer(0)
  ## baseline: pairs inside the same cluster among the diseases of the epidemiological network
  U <- ep$univ
  npairs <- choose(length(U), 2)
  npw <- vapply(seq_len(R), function(r) {
    s <- sizes(CL[U, r])
    sum(choose(s, 2))
  }, numeric(1))
  g <- graph_from_data_frame(data.frame(a = nodes[ep$u], b = nodes[ep$v]),
    directed = FALSE,
    vertices = data.frame(name = nodes[U])
  )
  vmap <- match(V(g)$name, nodes)
  nA <- matrix(NA_real_, n_null, R)
  nC <- matrix(NA_real_, n_null, max(nmod, 1))
  nB <- matrix(NA_real_, n_null, R)
  cat(sprintf("%s: %d null samples ", tg, n_null))
  t0 <- Sys.time()
  for (b in seq_len(n_null)) {
    g2 <- rewire(g, with = keeping_degseq(loops = FALSE, niter = ecount(g) * 10))
    el <- as_edgelist(g2, names = FALSE)
    u2 <- vmap[el[, 1]]
    v2 <- vmap[el[, 2]]
    nA[b, ] <- within_res(u2, v2, CL)
    if (nmod) {
      w <- modid[u2] == modid[v2]
      nC[b, seq_len(nmod)] <- tabulate(modid[u2][which(w)], nmod)
    }
    pm <- sample(U)
    CLp <- CL
    CLp[U, ] <- CL[pm, ]
    nB[b, ] <- within_res(ep$u, ep$v, CLp)
    if (b %% 250 == 0) cat(b, "")
  }
  cat(sprintf("(%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  pvv <- function(o, nl) (1 + sum(nl >= o)) / (1 + length(nl))
  E <- nrow(ep$e)
  resA[[tg]] <- data.table(
    network = tg, resolution = resv, n_comorbid = E, within_obs = obsA, within_rewired = colMeans(nA),
    fold_rewired = obsA / colMeans(nA),
    p_rewired = vapply(seq_len(R), function(r) pvv(obsA[r], nA[, r]), numeric(1)),
    within_labelperm = colMeans(nB), fold_labelperm = obsA / colMeans(nB),
    p_labelperm = vapply(seq_len(R), function(r) pvv(obsA[r], nB[, r]), numeric(1)),
    RR_within_vs_between = (obsA / npw) / ((E - obsA) / (npairs - npw))
  )
  if (nmod) resC[[tg]] <- data.table(
    network = tg, module = seq_len(nmod), n_nodes = tabulate(modid[!is.na(modid)], nmod),
    comorbid_inside = obsC,
    expected_rewired = colMeans(nC[, seq_len(nmod), drop = FALSE]),
    p_rewired = vapply(seq_len(nmod), function(j) pvv(obsC[j], nC[, j]), numeric(1))
  )
}
A <- rbindlist(resA)
if (nrow(A)) {
  A[, `:=`(q_rewired = p.adjust(p_rewired, "BH")), by = network]
  num <- c("within_rewired", "fold_rewired", "within_labelperm", "fold_labelperm", "RR_within_vs_between")
  A[, (num) := lapply(.SD, signif, 3), .SDcols = num]
  fwrite(A, paste0(out_dir, "A_epidemiology_vs_clusters.txt"), sep = "\t")
  log_cat("\n################ A. comorbid pairs inside the same MolTi cluster, by resolution ################\n")
  log_cat("fold_* = observed / expected within-cluster comorbid pairs (null: rewired epidemiology, or permuted cluster labels); RR = risk within vs between clusters.\n")
  for (tg in tags) {
    log_cat("#### %s\n", tg)
    log_print(A[network == tg, !"network"])
  }
}

#### B. focus disease and NDD ####
log_cat(
  "\n################ B. %s and the neurodegenerative diseases across resolutions ################\n",
  focus
)
nd <- intersect(ndd, nodes)
fi <- match(focus, nodes)
if (is.na(fi)) log_cat("%s is not in the partitions\n", focus) else {
  lmz <- log(msize)
  ndi <- match(nd, nodes)
  pool <- function(i, n = 100) {
    d <- abs(lmz - lmz[i])
    d[c(i, fi, ndi)] <- Inf
    n <- min(n, sum(is.finite(d)))
    order(d)[seq_len(n)]
  } # controls exclude the focus and all NDD
  tb <- rbindlist(lapply(nd, function(x) {
    xi <- match(x, nodes)
    f <- Ff[fi, xi]
    pl <- pool(xi)
    nl <- Ff[fi, pl]
    data.table(
      disease = x, co_clustering_freq = f, percentile_all = round(100 * mean(Ff[fi, -fi] < f), 1),
      mean_size_x = round(msize[xi], 1),
      matched_mean = mean(nl), matched_sd = sd(nl), z_matched = (f - mean(nl)) / max(sd(nl), 1e-9),
      p_matched = (1 + sum(nl >= f)) / (1 + length(nl)),
      n_res_together = round(f * R), cluster_at_last_res = CL[xi, R],
      size_last = sum(CL[, R] == CL[xi, R], na.rm = TRUE)
    )
  }))
  setorder(tb, -co_clustering_freq)
  log_cat(
    "co-clustering frequency of %s with each NDD (matched control: 100 diseases with similar mean cluster size):\n",
    focus
  )
  log_print(tb)
  fwrite(tb, paste0(out_dir, "B_focus_vs_ndd.txt"), sep = "\t")
  draw <- function(idx, nrep = 10000) {
    pl <- lapply(idx, pool)
    replicate(nrep, vapply(pl, function(p) sample(p, 1), 1L))
  }
  xi <- match(nd, nodes)
  DR <- draw(xi)
  obs_g <- mean(Ff[fi, xi])
  nul_g <- apply(DR, 2, function(y) mean(Ff[fi, y]))
  obs_c <- mean(Ff[xi, xi][upper.tri(Ff[xi, xi])])
  nul_c <- apply(DR, 2, function(y) {
    y <- unique(y)
    if (length(y) < 3) return(NA_real_)
    m <- Ff[y, y]
    mean(m[upper.tri(m)])
  })
  grp <- data.table(
    test = c(
      sprintf("%s vs NDD set (mean co-clustering frequency)", focus),
      "cohesion of the NDD set (mean pairwise frequency)"
    ),
    observed = c(obs_g, obs_c), matched_null_mean = c(mean(nul_g), mean(nul_c, na.rm = TRUE)),
    matched_null_q95 = c(quantile(nul_g, .95), quantile(nul_c, .95, na.rm = TRUE)),
    p = c((1 + sum(nul_g >= obs_g)) / (1 + length(nul_g)), (1 + sum(nul_c >= obs_c, na.rm = TRUE)) /
      (1 + sum(!is.na(nul_c))))
  )
  log_cat("\ngroup tests (random sets: one size-matched disease per NDD, 10000 draws):\n")
  log_print(grp)
  fwrite(grp, paste0(out_dir, "B_group_tests.txt"), sep = "\t")
  ## partners of the focus
  fr <- data.table(
    disease = nodes, freq = Ff[fi, ], mean_size = round(msize, 1), ndd = nodes %in% nd,
    chapter = chap
  )[disease != focus][order(-freq)]
  for (tg in tags) {
    cn <- unique(c(EPI[[tg]]$e$b[EPI[[tg]]$e$a %in% nd], EPI[[tg]]$e$a[EPI[[tg]]$e$b %in% nd]))
    fr[, (paste0("comorbid_with_NDD_", tg)) := disease %in% cn]
  }
  fwrite(fr, paste0(out_dir, "B_focus_partners.txt"), sep = "\t")
  log_cat("\ndiseases that co-cluster most often with %s (top 30):\n", focus)
  log_print(head(fr, 30))
}

#### C. stable modules ####
log_cat(
  "\n################ C. stable modules (pairs co-clustering in >= %.0f%% of resolutions) ################\n",
  100 * stable
)
if (nmod) {
  mod <- rbindlist(lapply(seq_len(nmod), function(j) {
    m <- nodes[which(modid == j)]
    ct <- sort(table(chap[m]), decreasing = TRUE)
    data.table(
      module = j, n_nodes = length(m),
      top_chapters = paste(paste0(names(ct), ":", ct)[seq_len(min(3, length(ct)))], collapse = " "),
      has_focus = focus %in% m,
      ndd_members = paste(intersect(m, nd), collapse = ","), n_ndd = length(intersect(m, nd)),
      members = paste(head(m, 40), collapse = ",")
    )
  }))
  CC <- if (length(resC)) rbindlist(resC) else NULL
  if (!is.null(CC)) {
    CC[, q_rewired := p.adjust(p_rewired, "BH"), by = network]
    CC[, fold := signif(comorbid_inside / expected_rewired, 3)]
    CC[, expected_rewired := signif(expected_rewired, 3)]
    wide <- dcast(CC, module ~ network, value.var = c("comorbid_inside", "fold", "q_rewired"))
    mod <- merge(mod, wide, by = "module")
  }
  setorder(mod, -n_nodes)
  fwrite(mod, paste0(out_dir, "C_stable_modules.txt"), sep = "\t")
  log_cat("modules with %s or NDD members, and the 10 largest:\n", focus)
  show <- mod[has_focus | n_ndd > 0 | module %in% head(mod$module, 10)]
  show[, members := substr(members, 1, 120)]
  log_print(show)
} else log_cat("no module of >= 3 diseases at this threshold; try a lower `stable`\n")
save(CL, Ff, msize, desc, file = paste0(out_dir, "molti_objects.Rdata"))
log_cat("\nOutputs in %s\n", out_dir)
