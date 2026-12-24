## How do the modules change when a layer is removed?
##
## Adjusted Rand index against the full partition, comorbid pairs inside modules and retention of the
## stable modules.
##
## Usage: Rscript 06_layer_removal.R <ml> <comorbidity_files> [res_from=1.5] [n_perm=200] [focus] [ndd] [stable=0.8] [variants]
## Options: HDML_CLEAN, HDML_N_REWIRE, HDML_OUT_TAG
## Output: MultiplexAnalysis/MolTi_<ml>/variant_comparison[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
  library(Matrix)
})
options(width = 230, datatable.print.nrows = 300, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
r_from <- if (length(args) >= 3 && nzchar(args[3])) as.numeric(args[3]) else 1.5
n_perm <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 200L
# degree-preserving rewirings of the comorbidity network (null corrected for the degree of the diseases); 0 = skip
n_rew <- as.integer(Sys.getenv("HDML_N_REWIRE", "200"))
focus <- if (length(args) >= 5 && nzchar(args[5])) args[5] else "U07"
ndd <- strsplit(if (length(args) >= 6 &&
  nzchar(args[6])) args[6] else "G30,G20,F03,G31,G35,G10,G12,G23,F01,F02,F00", ",")[[1]]
stable <- if (length(args) >= 7 && nzchar(args[7])) as.numeric(args[7]) else 0.8
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
# 1 = comorbid pairs restricted to clean pairs: not in the same ICD-10 block (same letter and tens) and no R code (as in 31, 38 and 46)
CLEAN <- Sys.getenv("HDML_CLEAN", "0") == "1"
clean_keep <- function(x1, x2) {
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  l1 <- substr(x1, 1, 1)
  l2 <- substr(x2, 1, 1)
  !(l1 == l2 & tn(x1) == tn(x2)) & l1 != "R" & l2 != "R"
}
root <- paste0("MultiplexAnalysis/MolTi_", ml, "/")
out_dir <- paste0(root, "variant_comparison", if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
set.seed(20251124)

#### Partitions of every variant ####
vars <- if (length(args) >= 8 && nzchar(args[8]) && args[8] != "auto") strsplit(args[8], ";")[[1]] else {
  d <- list.dirs(root, recursive = FALSE, full.names = FALSE)
  d <- d[!grepl("^variant_comparison", d)]
  d[sapply(d, function(v) length(list.files(paste0(root, v, "/partitions"),
    pattern = "^[0-9.]+\\.csv$"
  )) > 0)]
}
if (!"all" %in% vars) stop("the variant 'all' (full multiplex) is needed as reference")
vars <- c("all", setdiff(sort(vars), "all"))
read_part <- function(f) {
  x <- trimws(readLines(f, warn = FALSE))
  isc <- grepl("^ClusterID", x)
  cl <- cumsum(isc)
  keep <- !isc & nzchar(x) & !grepl("^#", x)
  data.table(node = x[keep], cl = cl[keep])
}
res_of <- function(v) {
  f <- list.files(paste0(root, v, "/partitions"), pattern = "^[0-9.]+\\.csv$")
  sort(as.numeric(sub("\\.csv$", "", f)))
}
fres <- function(x) sub("\\.0+$", "", formatC(x, format = "f", digits = 2, drop0trailing = TRUE))
resv <- Reduce(intersect, lapply(vars, res_of))
if (!length(resv)) stop("no common resolutions")
PART <- list()
NODES <- list()
for (v in vars) {
  P <- lapply(resv, function(r) read_part(paste0(root, v, "/partitions/", fres(r), ".csv")))
  PART[[v]] <- P
  NODES[[v]] <- sort(unique(unlist(lapply(P, `[[`, "node"))))
}
nodes <- Reduce(intersect, NODES)
nN <- length(nodes)
R <- length(resv)
CL <- lapply(vars, function(v) {
  m <- matrix(NA_integer_, nN, R)
  for (r in seq_len(R)) m[, r] <- PART[[v]][[r]]$cl[match(nodes, PART[[v]][[r]]$node)]
  m
})
names(CL) <- vars
log_cat("variants: %s\n", paste(vars, collapse = ", "))
if (CLEAN) log_cat("HDML_CLEAN=1: comorbid pairs restricted to clean pairs (no same ICD-10 block, no R code)\n")
log_cat(
  "%d common resolutions (%s ... %s); %d diseases present in every variant", R, fres(resv[1]),
  fres(tail(resv, 1)), nN
)
log_cat(" (per variant: %s)\n", paste(sprintf("%s=%d", vars, sapply(NODES, length)), collapse = ", "))
sel <- resv >= r_from
log_cat("resolutions >= %s used for A and B: %d\n", fres(r_from), sum(sel))

#### A. ARI vs all ####
ari <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  tab <- table(a[ok], b[ok])
  n <- sum(tab)
  sc <- function(x) sum(choose(x, 2))
  s_ij <- sc(tab)
  s_a <- sc(rowSums(tab))
  s_b <- sc(colSums(tab))
  e <- s_a * s_b / choose(n, 2)
  den <- (s_a + s_b) / 2 - e
  if (den == 0) NA_real_ else (s_ij - e) / den
}
A <- rbindlist(lapply(setdiff(vars, "all"), function(v) data.table(
  variant = v, resolution = resv,
  ARI_vs_all = sapply(seq_len(R), function(r) ari(CL$all[, r], CL[[v]][, r])),
  n_clusters = sapply(seq_len(R), function(r) length(unique(CL[[v]][, r]))),
  n_clusters_all = sapply(seq_len(R), function(r) length(unique(CL$all[, r])))
)))
fwrite(A, paste0(out_dir, "A_ari.txt"), sep = "\t")
Asum <- A[resolution >= r_from,
  .(mean_ARI = round(mean(ARI_vs_all, na.rm = TRUE), 3), min_ARI = round(min(ARI_vs_all, na.rm = TRUE), 3)),
  by = variant
]
Awide <- dcast(A[resolution %in% resv[resv %in% c(1, 2, 3, 5, 7, 10)]], variant ~ resolution,
  value.var = "ARI_vs_all"
)
Awide[, (names(Awide)[-1]) := lapply(.SD, round, 2), .SDcols = names(Awide)[-1]]
log_cat("\n################ A. similarity of each variant to the full multiplex (adjusted Rand index) ################\n")
log_cat("1 = identical partition, ~0 = unrelated. The lower the ARI, the more that layer shapes the clusters.\n")
log_print(merge(Asum, Awide, by = "variant")[order(mean_ARI)])

#### B. comorbidity inside the clusters, per variant ####
tags <- sub("\\.[^.]*$", "", basename(files))
EPI <- list()
for (k in seq_along(files)) {
  cm <- fread(files[k], header = "auto")
  a <- toupper(as.character(cm[[1]]))
  b <- toupper(as.character(cm[[2]]))
  allv <- unique(c(a, b))
  ok <- a %in% nodes & b %in% nodes & a != b & (!CLEAN | clean_keep(a, b))
  e <- unique(data.table(a = pmin(a[ok], b[ok]), b = pmax(a[ok], b[ok])))
  EPI[[tags[k]]] <- list(
    u = match(e$a, nodes), v = match(e$b, nodes),
    U = match(intersect(allv, nodes), nodes)
  )
}
within_res <- function(u, v, M) colSums(M[u, , drop = FALSE] == M[v, , drop = FALSE], na.rm = TRUE)
B <- list()
for (tg in tags) {
  ep <- EPI[[tg]]
  if (length(ep$u) < 10) next
  U <- ep$U
  log_cat(
    "\n%s: %d comorbid pairs among %d common diseases; %d label permutations and %d degree-preserving rewirings per variant ... ",
    tg, length(ep$u), length(U), n_perm, n_rew
  )
  t0 <- Sys.time()
  RW <- NULL
  if (n_rew > 0) {
    g <- graph_from_data_frame(data.frame(a = nodes[ep$u], b = nodes[ep$v]),
      directed = FALSE,
      vertices = data.frame(name = nodes[U])
    )
    vmap <- match(V(g)$name, nodes)
    RW <- lapply(seq_len(n_rew), function(b) {
      g2 <- rewire(g, with = keeping_degseq(loops = FALSE, niter = ecount(g) * 10))
      el <- as_edgelist(g2, names = FALSE)
      cbind(vmap[el[, 1]], vmap[el[, 2]])
    })
  }
  for (v in vars) {
    M <- CL[[v]]
    obs <- within_res(ep$u, ep$v, M)
    nl <- matrix(NA_real_, n_perm, R)
    for (b in seq_len(n_perm)) {
      Mp <- M
      Mp[U, ] <- M[sample(U), ]
      nl[b, ] <- within_res(ep$u, ep$v, Mp)
    }
    rw_mean <- rep(NA_real_, R)
    rw_p <- rep(NA_real_, R)
    if (n_rew > 0) {
      nr <- matrix(vapply(RW, function(e) within_res(e[, 1], e[, 2], M), numeric(R)), nrow = R)
      rw_mean <- rowMeans(nr)
      rw_p <- vapply(seq_len(R), function(r) (1 + sum(nr[r, ] >= obs[r])) / (1 + n_rew), numeric(1))
    }
    B[[length(B) + 1]] <- data.table(
      network = tg, variant = v, resolution = resv, within_obs = obs, within_perm = colMeans(nl), fold = obs /
        colMeans(nl),
      p = sapply(seq_len(R), function(r) (1 + sum(nl[, r] >= obs[r])) / (1 + n_perm)),
      within_rewired = rw_mean, fold_rewired = obs / rw_mean, p_rewired = rw_p
    )
  }
  log_cat("(%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
B <- rbindlist(B)
fwrite(B, paste0(out_dir, "B_epidemiology_by_variant.txt"), sep = "\t")
Bs <- B[resolution >= r_from, .(
  mean_fold = round(mean(fold, na.rm = TRUE), 2),
  frac_p05 = round(mean(p <= 0.05), 2), mean_fold_rewired = round(mean(fold_rewired, na.rm = TRUE), 2),
  frac_p05_rewired = round(mean(p_rewired <= 0.05), 2)
), by = .(network, variant)]
Bw <- dcast(Bs, variant ~ network,
  value.var = c("mean_fold", "frac_p05", "mean_fold_rewired", "frac_p05_rewired")
)
Bw <- Bw[match(vars, variant)]
fwrite(Bw, paste0(out_dir, "B_summary.txt"), sep = "\t")
log_cat(
  "\n################ B. comorbid pairs inside the same cluster (mean over resolutions >= %s) ################\n",
  fres(r_from)
)
log_cat("Same disease universe for every variant. A fold close to 'all' means the removed layer was not needed to group comorbid diseases;\n")
log_cat("a lower fold means that layer carries comorbidity information. 'drop-symptom,drugs' = omics-only multiplex.\n")
log_cat("mean_fold / frac_p05: null = permuted cluster labels (does NOT control for the degree of the diseases in the comorbidity network).\n")
log_cat(
  "mean_fold_rewired / frac_p05_rewired: null = comorbidity network rewired preserving the degree of every disease (%d rewirings) = the fold to report.\n",
  n_rew
)
log_print(Bw)
if (n_rew > 0) {
  Rt <- Bs[, .(variant, network, excess = mean_fold_rewired - 1)]
  Rt[, retained := round(excess / excess[variant == "all"], 2), by = network]
  log_cat("\nshare of the excess fold of the full multiplex that each variant keeps (degree-preserving null; excess = fold - 1):\n")
  log_print(dcast(Rt, variant ~ network, value.var = "retained")[match(vars, variant)])
}

#### C. stable modules of "all" and their retention ####
coclust <- function(M) {
  Fc <- matrix(0, nN, nN)
  for (r in seq_len(R)) {
    ok <- !is.na(M[, r])
    Z <- sparseMatrix(i = which(ok), j = M[ok, r], x = 1, dims = c(nN, max(M[, r], na.rm = TRUE)))
    Fc <- Fc + as.matrix(tcrossprod(Z))
  }
  Fc / R
}
FF <- lapply(CL, coclust)
mods <- function(Ff) {
  adj <- Ff >= stable
  diag(adj) <- FALSE
  comp <- components(graph_from_adjacency_matrix(adj * 1, mode = "undirected"))
  msz <- table(comp$membership)
  big <- as.integer(names(msz)[msz >= 3])
  mm <- rep(NA_integer_, nN)
  for (j in seq_along(big)) mm[comp$membership == big[j]] <- j
  mm
}
MOD <- mods(FF$all)
nmod <- max(MOD, na.rm = TRUE)
log_cat(
  "\n################ C. stable modules of the full multiplex (%d) and how many of their pairs stay stable without each layer ################\n",
  nmod
)
log_cat(
  "retention = fraction of the module's pairs that co-cluster in >= %.0f%% of the resolutions in the variant (1 = module intact).\n",
  100 * stable
)
VM <- lapply(FF, mods)
C <- rbindlist(lapply(seq_len(nmod), function(j) {
  m <- which(MOD == j)
  pr <- which(upper.tri(matrix(0, length(m), length(m))), arr.ind = TRUE)
  ret <- sapply(vars, function(v) mean(FF[[v]][m, m][upper.tri(FF[[v]][m, m])] >= stable))
  row <- as.list(round(ret, 2))
  names(row) <- vars
  chp <- sort(table(substr(nodes[m], 1, 1)), decreasing = TRUE)
  chp <- paste(paste0(names(chp), ":", chp)[1:min(3, length(chp))], collapse = " ")
  ndd_m <- intersect(nodes[m], ndd)
  weakest <- setdiff(vars, "all")[which.min(ret[setdiff(vars, "all")])]
  data.table(
    module = j, n_nodes = length(m), top_chapters = chp, has_focus = focus %in% nodes[m],
    ndd_members = paste(ndd_m, collapse = ","),
    weakest_variant = weakest, retention_min = round(min(ret[setdiff(vars, "all")]), 2),
    as.data.table(row)[, setdiff(vars, "all"), with = FALSE],
    members = paste(head(nodes[m], 12), collapse = ",")
  )
}))
fwrite(C, paste0(out_dir, "C_module_retention.txt"), sep = "\t")
log_cat("modules with NDD members or the focus, and the 15 largest:\n")
shown <- unique(c(which(C$has_focus | nzchar(C$ndd_members)), order(-C$n_nodes)[seq_len(min(15, nrow(C)))]))
log_print(C[sort(shown), !"members"])
log_cat(
  "\nnumber of modules in each variant (size >= 3): %s\n",
  paste(sprintf("%s=%d", vars, sapply(VM, function(m) length(unique(na.omit(m))))), collapse = ", ")
)
dep <- data.table(
  variant = setdiff(vars, "all"),
  modules_below_50pct = sapply(setdiff(vars, "all"), function(v) sum(C[[v]] < 0.5)), n_modules = nmod
)
log_cat("\nmodules of the full multiplex whose retention falls below 50%% when each layer (or set) is removed (each variant counted independently):\n")
log_print(dep[order(-modules_below_50pct)])
log_cat("(module numbers refer to the stable modules computed on the diseases present in ALL variants; they do not match C_stable_modules.txt of the modules script)\n")

#### D. NDD and focus ####
nd <- match(intersect(ndd, nodes), nodes)
fo <- focus %in% nodes
fi <- match(focus, nodes)
D <- rbindlist(lapply(vars, function(v) {
  Ff <- FF[[v]]
  pw <- if (length(nd) > 1) mean(Ff[nd, nd][upper.tri(Ff[nd, nd])]) else NA_real_
  ctrl <- replicate(2000, {
    s <- sample(nN, length(nd))
    mean(Ff[s, s][upper.tri(Ff[s, s])])
  })
  data.table(
    variant = v, ndd_cohesion = round(pw, 3), random_mean = round(mean(ctrl), 3),
    p = round((1 + sum(ctrl >= pw)) / 2001, 4),
    focus_with_ndd = if (fo) round(mean(Ff[fi, nd]), 3) else NA_real_,
    focus_max_with_ndd = if (fo) round(max(Ff[fi, nd]), 3) else NA_real_
  )
}))
fwrite(D, paste0(out_dir, "D_ndd_focus.txt"), sep = "\t")
log_cat(
  "\n################ D. NDD cohesion and %s co-clustering with the NDD, over all resolutions ################\n",
  focus
)
log_print(D)
log_cat("\nOutputs in %s\n", out_dir)
