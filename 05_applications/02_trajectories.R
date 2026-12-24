## Support of the layers for directed disease trajectories (Jensen et al., 2014).
##
## Layers are undirected; direction comes only from the registries. Steps and whole trajectories,
## diseases that concentrate the flow and intermediates between a source and target diseases.
##
## Usage: Rscript 02_trajectories.R <ml> <directed_tables> <trajectories.tsv> [cores]
## Options: HDML_NULL, HDML_CLEAN, HDML_SRC (U07), HDML_TGT, HDML_MIN_CASES, HDML_OUT_TAG
## Output: MultiplexAnalysis/DirectedTrajectories_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
  library(parallel)
})
options(width = 230, datatable.print.nrows = 300, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
dir_files <- strsplit(args[2], ",")[[1]]
JF <- args[3]
CORES <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else max(1L, detectCores() - 1L)
NNULL <- as.integer(Sys.getenv("HDML_NULL", "1000"))
CLEAN <- Sys.getenv("HDML_CLEAN", "1") == "1"
THIN <- as.numeric(Sys.getenv("HDML_THIN", "2"))
SRC <- toupper(Sys.getenv("HDML_SRC", "U07"))
TGT <- toupper(strsplit(Sys.getenv("HDML_TGT", "G30,G20,F03"), ",")[[1]])
MIN_CASES <- as.integer(Sys.getenv("HDML_MIN_CASES", "100"))
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
NAMES_F <- Sys.getenv("HDML_NAMES", "DiseaseName_ICD10_dictionary.txt")
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0(
  "MultiplexAnalysis/DirectedTrajectories_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG),
  "/"
)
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
sig <- function(d) d[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)]
t0 <- Sys.time()

#### Directed epidemiological tables (as in the timing and direction script) ####
cn <- function(d, opts) {
  k <- match(opts, tolower(names(d)))
  k <- k[!is.na(k)]
  if (length(k)) names(d)[k[1]] else NA_character_
}
read_dir <- function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "a", "disease1"))
  cb <- cn(d, c("disease_b", "b", "disease2"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce2 <- cn(d, c("cases_event", "caseswith"))
    s <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce2)) TRUE else d[[ce2]] >= MIN_CASES)
  } else if (!is.na(cn(d, "adjustedrr2.5"))) s <- as.numeric(d[[cn(
    d,
    "adjustedrr2.5"
  )]]) > 1.01 else s <- rep(TRUE, nrow(d))
  s[is.na(s)] <- FALSE
  data.table(a = toupper(as.character(d[[ca]])), b = toupper(as.character(d[[cb]])), sig = s)
}
DIRT <- lapply(dir_files, read_dir)
names(DIRT) <- c("Denmark", "Catalonia")[seq_along(DIRT)]
ARR <- lapply(DIRT, function(t) unique(paste(t$a[t$sig], t$b[t$sig], sep = ">")))
UNI <- lapply(DIRT, function(t) unique(c(t$a, t$b)))
if (length(ARR) == 2) {
  ARR[["Replicated"]] <- intersect(ARR[[1]], ARR[[2]])
}
ARR[["any"]] <- unique(unlist(ARR[c("Denmark", "Catalonia")[seq_along(DIRT)]]))
log_cat(
  "arrows (significant ordered pairs a -> b): %s\n",
  paste(sprintf("%s %d", names(ARR), lengths(ARR)), collapse = " | ")
)
log_cat("note: the Jensen trajectories and the Danish table come from the same Danish registry, so they are not independent of each other; the independent check is the Catalan arrow (steps_catalonia_arrow vs steps_no_catalonia_arrow). Empirical p floor = 1/(HDML_NULL + 1).\n")
arrow <- function(set, x, y) paste(x, y, sep = ">") %in% ARR[[set]]

#### Jensen trajectories ####
J <- fread(JF, sep = "\t", colClasses = "character")
for (cc in c("n_12", "n_123", "n_1234")) J[[cc]] <- as.numeric(J[[cc]])
J <- J[nzchar(d1) & nzchar(d2) & nzchar(d3) & nzchar(d4)]
J[, cluster := fifelse(cluster %in% c("", "None", NA, "cluster"), "other", cluster)]
for (cc in c("d1", "d2", "d3", "d4")) J[[cc]] <- toupper(J[[cc]])
jn <- unique(rbind(
  J[, .(d = d1, nm = name1)], J[, .(d = d2, nm = name2)], J[, .(d = d3, nm = name3)],
  J[, .(d = d4, nm = name4)]
))
JNAME <- setNames(jn$nm, jn$d)
log_cat(
  "Jensen trajectories: %d (clusters: %s), %d diseases\n", nrow(J),
  paste(sprintf("%s %d", names(table(J$cluster)), table(J$cluster)), collapse = ", "), length(JNAME)
)
ST <- rbind(
  J[, .(traj_id, cluster, x = d1, y = d2, pos = 1L, n = n_12)],
  J[, .(traj_id, cluster, x = d2, y = d3, pos = 2L, n = n_123)],
  J[, .(traj_id, cluster, x = d3, y = d4, pos = 3L, n = n_1234)]
)
STU <- ST[, .(
  pos_set = paste(sort(unique(pos)), collapse = ","), has1 = any(pos == 1), has2 = any(pos == 2),
  has3 = any(pos == 3), n = max(n, na.rm = TRUE), n_traj = uniqueN(traj_id),
  clusters = paste(sort(unique(cluster)), collapse = "+")
), by = .(x, y)]
NA2 <- J[, .(traj_id, cluster, a = d1, b = d3, dist = 2L)]
NA2 <- rbind(
  NA2, J[, .(traj_id, cluster, a = d2, b = d4, dist = 2L)],
  J[, .(traj_id, cluster, a = d1, b = d4, dist = 3L)]
)

#### Layers (as in 38) ####
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
ann_file <- function(l) {
  m <- c(
    gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
    microbiome = "ICD10_microbiome.txt", methylome = "ICD10_methylome.txt",
    transcriptome = "ICD10_transcriptome.txt", symptom = "ICD10_mksymptom.txt",
    drugs = if (grepl("chemblall", ml)) "ICD10_drugchembl2.txt" else if (grepl(
      "chembl",
      ml
    )) "ICD10_drugchembl.txt" else "ICD10_drug.txt"
  )
  if (l %in% names(m)) paste0(DATA, m[[l]]) else ""
}
ETAB <- list()
NODES <- list()
for (i in seq_along(layers)) {
  l <- layers[i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(e) <- c("a", "b")
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
  ETAB[[l]] <- unique(data.table(a = pmin(e$a, e$b), b = pmax(e$a, e$b)))
  nd <- unique(c(e$a, e$b))
  f <- ann_file(l)
  if (nzchar(f) && file.exists(f)) {
    t <- fread(f)
    nmz <- tolower(names(t))
    wc <- intersect(c("occurrence", "tfidf"), nmz)[1]
    keep <- if (!is.na(wc)) suppressWarnings(as.numeric(t[[which(nmz == wc)]])) > 0 else rep(TRUE, nrow(t))
    keep[is.na(keep)] <- FALSE
    nd <- unique(c(nd, toupper(as.character(t[[1]])[keep])))
  }
  NODES[[l]] <- nd
}
log_cat("layers: %s\n", paste(sprintf("%s (%d edges)", layers, sapply(ETAB, nrow)), collapse = ", "))
D <- sort(unique(c(unlist(lapply(ETAB, function(e) c(e$a, e$b))), unlist(NODES), names(JNAME), SRC, TGT)))
nD <- length(D)
ik <- function(a, b) {
  i <- match(a, D)
  j <- match(b, D)
  (pmin(i, j) - 1) * nD + pmax(i, j)
}
nmap <- NULL
if (file.exists(NAMES_F)) {
  dn <- fread(NAMES_F)
  i1 <- match(c("icd10", "icd"), tolower(names(dn)))
  i2 <- match(c("disease", "name"), tolower(names(dn)))
  i1 <- i1[!is.na(i1)][1]
  i2 <- i2[!is.na(i2)][1]
  if (!is.na(i1) && !is.na(i2)) {
    dn <- unique(dn[, .(icd = toupper(dn[[i1]]), nm = dn[[i2]])], by = "icd")
    nmap <- setNames(dn$nm, dn$icd)
  }
}
dname <- function(x) {
  o <- if (!is.null(nmap)) nmap[x] else rep(NA_character_, length(x))
  o[is.na(o)] <- JNAME[x][is.na(o)]
  unname(o)
}
keep_clean <- function(a, b) {
  if (!CLEAN) return(rep(TRUE, length(a)))
  tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
  !(substr(a, 1, 1) == substr(b, 1, 1) & tn(a) == tn(b)) & substr(a, 1, 1) != "R" & substr(b, 1, 1) != "R"
}

#### Pair universe Q (all pairs among trajectory diseases) and groups ####
Jd <- sort(unique(c(STU$x, STU$y)))
cm <- t(combn(Jd, 2))
Q <- data.table(a = cm[, 1], b = cm[, 2])
Q <- Q[keep_clean(a, b)]
Q[, key := ik(a, b)]
STU[, ok := keep_clean(x, y)]
STU[, key := ik(x, y)]
NA2[, ok := keep_clean(a, b)]
NA2[, key := ik(a, b)]
log_cat(
  "pairs among the %d trajectory diseases: %d (%s); unique steps: %d (%d after the clean filter); trajectories excluded from part B because a step is removed by the filter are counted below\n",
  length(Jd), nrow(Q), if (CLEAN) "clean" else "all", nrow(STU), sum(STU$ok)
)
sk <- function(sel) unique(STU$key[STU$ok & sel])
Dsig <- unique(c(ik(sub(">.*", "", ARR$Denmark), sub(".*>", "", ARR$Denmark))))
step_cat <- STU$ok & arrow("Catalonia", STU$x, STU$y)
catU <- if ("Catalonia" %in% names(UNI)) UNI$Catalonia else character(0)
step_in_cat <- STU$ok & STU$x %in% catU & STU$y %in% catU
GR <- list(step1 = sk(STU$has1), step2 = sk(STU$has2), step3 = sk(STU$has3), steps = sk(TRUE))
nadj <- unique(NA2$key[NA2$ok])
GR$nonadj2 <- setdiff(unique(NA2$key[NA2$ok & NA2$dist == 2]), GR$steps)
GR$nonadj3 <- setdiff(unique(NA2$key[NA2$ok & NA2$dist == 3]), c(GR$steps, GR$nonadj2))
GR$danish_other <- setdiff(Dsig, c(GR$steps, GR$nonadj2, GR$nonadj3))
GR$none <- setdiff(Q$key, c(GR$steps, GR$nonadj2, GR$nonadj3, GR$danish_other))
if (length(ARR) >= 2 && "Catalonia" %in% names(ARR)) {
  GR$steps_catalonia_arrow <- sk(step_cat)
  GR$steps_no_catalonia_arrow <- setdiff(sk(step_in_cat & !step_cat), sk(step_cat))
  if ("Replicated" %in% names(ARR)) GR$steps_replicated_arrow <- sk(STU$ok &
    arrow("Replicated", STU$x, STU$y))
}
for (cl in setdiff(
  unique(unlist(strsplit(STU$clusters, "\\+"))),
  "other"
)) GR[[paste0("cluster_", cl)]] <- sk(grepl(cl, STU$clusters, fixed = TRUE))
GR$cluster_other_only <- sk(STU$clusters == "other")
Gm <- sapply(GR, function(k) as.numeric(Q$key %in% k))
if (!is.matrix(Gm)) Gm <- matrix(Gm, ncol = length(GR), dimnames = list(NULL, names(GR)))
keepQ <- which(rowSums(Gm[, setdiff(colnames(Gm), "none"), drop = FALSE]) > 0 & Gm[, "none"] == 0)
Qs <- Q[keepQ]
Gs <- Gm[keepQ, , drop = FALSE]
log_cat("groups (pairs): %s\n", paste(sprintf("%s %d", colnames(Gm), colSums(Gm)), collapse = " | "))
tst <- sapply(layers, function(l) Qs$a %in% NODES[[l]] & Qs$b %in% NODES[[l]])
if (!is.matrix(tst)) tst <- matrix(tst, ncol = length(layers))
colnames(tst) <- layers
Gb <- Gm[, "none"] == 1
Qn <- Q[Gb]
tst_n <- sapply(layers, function(l) Qn$a %in% NODES[[l]] & Qn$b %in% NODES[[l]])
if (!is.matrix(tst_n)) tst_n <- matrix(tst_n, ncol = length(layers))

#### Observed hits and the rewiring engine (parallel over layers; relays need only the neighbours of S and T) ####
iS <- match(SRC, D)
iT <- match(TGT, D)
obs_hit <- lapply(layers, function(l) Qs$key %in% ik(ETAB[[l]]$a, ETAB[[l]]$b))
names(obs_hit) <- layers
obs_hit_n <- lapply(layers, function(l) Qn$key %in% ik(ETAB[[l]]$a, ETAB[[l]]$b))
names(obs_hit_n) <- layers
nbr_obs <- lapply(layers, function(l) {
  E <- ETAB[[l]]
  nb <- function(x) {
    v <- c(E$b[E$a == x], E$a[E$b == x])
    match(unique(v), D)
  }
  c(list(S = nb(SRC)), setNames(lapply(TGT, nb), TGT))
})
names(nbr_obs) <- layers
one_layer <- function(li) {
  l <- layers[li]
  set.seed(20261211 + li)
  g <- graph_from_data_frame(ETAB[[l]], directed = FALSE)
  ne <- ecount(g)
  vD <- match(V(g)$name, D)
  g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = 10 * ne))
  H <- matrix(FALSE, nrow(Qs), NNULL)
  Hn <- matrix(FALSE, nrow(Qn), NNULL)
  NB <- vector("list", NNULL)
  vi <- function(x) match(x, V(g)$name)
  for (r in seq_len(NNULL)) {
    g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = max(1, round(THIN * ne))))
    el <- as_edgelist(g, names = FALSE)
    a <- vD[el[, 1]]
    b <- vD[el[, 2]]
    keys <- (pmin(a, b) - 1) * nD + pmax(a, b)
    H[, r] <- Qs$key %in% keys
    Hn[, r] <- Qn$key %in% keys
    nb <- function(x) {
      i <- vi(x)
      if (is.na(i)) integer(0) else vD[as.integer(neighbors(g, i))]
    }
    NB[[r]] <- c(list(S = nb(SRC)), setNames(lapply(TGT, nb), TGT))
  }
  list(H = H, Hn = Hn, NB = NB)
}
log_cat("rewiring %d layers x %d replicates (%d cores) ...\n", length(layers), NNULL, CORES)
RES <- mclapply(seq_along(layers), one_layer, mc.cores = CORES, mc.preschedule = FALSE)
names(RES) <- layers
bad <- sapply(RES, function(x) inherits(x, "try-error") || is.null(x))
if (any(bad)) stop("rewiring failed for: ", paste(layers[bad], collapse = ", "), "\n", RES[bad][[1]])
log_cat("null done (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
pe <- function(o, v) (1 + sum(v >= o)) / (1 + length(v))

#### PART A: groups x layers (+ any layer) ####
HA <- Reduce(`|`, lapply(RES, `[[`, "H"))
oA <- Reduce(`|`, obs_hit)
tA <- rowSums(tst) > 0
# miRNA is dense (it recovers more than half of all pairs by itself) and dominates the union
NM <- setdiff(layers, "miRNA")
HA2 <- Reduce(`|`, lapply(RES[NM], `[[`, "H"))
oA2 <- Reduce(`|`, obs_hit[NM])
tA2 <- rowSums(tst[, NM, drop = FALSE]) > 0
HAn <- Reduce(`|`, lapply(RES, `[[`, "Hn"))
oAn <- Reduce(`|`, obs_hit_n)
tAn <- rowSums(tst_n) > 0
res_gl <- function(g, lab, H, o, tt, Gcol, Gcol_n = NULL) {
  nt <- sum(Gcol * tt)
  if (nt == 0) return(NULL)
  obs <- sum(Gcol * o)
  nl <- as.numeric(crossprod(Gcol, H))
  data.table(
    group = g, layer = lab, n_pairs = sum(Gcol), n_testable = nt, obs_recovered = obs,
    frac_obs = obs / nt, null_recovered = mean(nl), fold = obs / mean(nl), z = (obs - mean(nl)) / sd(nl),
    p = pe(obs, nl)
  )
}
SBL <- list()
for (g in setdiff(colnames(Gs), "none")) {
  for (l in layers) SBL[[length(SBL) + 1]] <- res_gl(g, l, RES[[l]]$H, obs_hit[[l]], tst[, l], Gs[, g])
  SBL[[length(SBL) + 1]] <- res_gl(g, "any layer", HA, oA, tA, Gs[, g])
  SBL[[length(SBL) + 1]] <- res_gl(g, "any layer (no miRNA)", HA2, oA2, tA2, Gs[, g])
}
BG <- sapply(layers, function(l) {
  nt <- sum(tst_n[, l])
  data.table(
    group = "none (background)", layer = l, n_pairs = nrow(Qn), n_testable = nt,
    obs_recovered = sum(obs_hit_n[[l]]), frac_obs = sum(obs_hit_n[[l]]) / nt,
    null_recovered = mean(colSums(RES[[l]]$Hn)), fold = sum(obs_hit_n[[l]]) / mean(colSums(RES[[l]]$Hn)),
    z = NA_real_, p = NA_real_
  )
}, simplify = FALSE)
SBL <- rbindlist(c(SBL, BG), fill = TRUE)
SBL[, q := p.adjust(p, "BH")]
fwrite(SBL, paste0(out_dir, "steps_by_layer.txt"), sep = "\t")
log_cat("\n################ A. fraction of pairs recovered by each layer, fold over the degree-preserving rewired layer (any layer = union of layers) ################\n")
log_cat("steps = consecutive diagnoses of the Jensen trajectories; nonadj = pairs 2 or 3 positions apart; danish_other = Danish comorbid pairs among the same diseases in no trajectory.\n")
main_g <- intersect(c(
  "step1", "step2", "step3", "steps", "nonadj2", "nonadj3", "danish_other",
  "none (background)"
), unique(SBL$group))
log_print(sig(dcast(SBL[group %in% main_g], group ~ layer, value.var = "fold")[match(main_g, group)]))
log_cat("\nsignificant folds (BH q <= 0.05, fold > 1):\n")
log_print(sig(SBL[q <= 0.05 & fold > 1][
  order(group, -fold),
  .(group, layer, n_testable, obs_recovered, frac_obs, null_recovered, fold, z, q)
]))
other_g <- setdiff(unique(SBL$group), c(main_g, "none (background)"))
if (length(other_g)) {
  log_cat("\nsteps split by Catalan arrow and by trajectory cluster (fold):\n")
  log_print(sig(dcast(SBL[group %in% other_g], group ~ layer, value.var = "fold")))
}

#### PART B: whole trajectories ####
Jk <- J[, .(traj_id, cluster, x1 = d1, y1 = d2, x2 = d2, y2 = d3, x3 = d3, y3 = d4)]
qi <- function(a, b) match(ik(a, b), Qs$key)
Jk[, `:=`(i1 = qi(x1, y1), i2 = qi(x2, y2), i3 = qi(x3, y3))]
okT <- !is.na(Jk$i1) & !is.na(Jk$i2) & !is.na(Jk$i3)
log_cat(
  "\ntrajectories analysed in part B: %d of %d (the rest have a step removed by the clean filter or outside the pair set)\n",
  sum(okT), nrow(Jk)
)
Jt <- Jk[okT]
steps_sup <- function(H) {
  m <- H[Jt$i1, , drop = FALSE] + H[Jt$i2, , drop = FALSE] + H[Jt$i3, , drop = FALSE]
  m
}
sup_stats <- function(m) c(
  mean_steps = mean(m), all3 = mean(m == 3), at_least2 = mean(m >= 2),
  none = mean(m == 0)
)
TL <- list()
for (lab in c("any layer", "any layer (no miRNA)", layers)) {
  Hn_ <- if (lab == "any layer") HA else if (lab == "any layer (no miRNA)") HA2 else RES[[lab]]$H
  ob_ <- if (lab == "any layer") oA else if (lab == "any layer (no miRNA)") oA2 else obs_hit[[lab]]
  mo <- (ob_[Jt$i1] + ob_[Jt$i2] + ob_[Jt$i3])
  so <- sup_stats(matrix(mo, ncol = 1))
  mn <- steps_sup(Hn_)
  sn <- apply(mn, 2, sup_stats)
  TL[[length(TL) + 1]] <- data.table(
    layer = lab, metric = names(so), observed = so, null_mean = rowMeans(sn), null_sd = apply(sn, 1, sd),
    fold = so / rowMeans(sn), z = (so - rowMeans(sn)) / apply(sn, 1, sd),
    p = sapply(seq_along(so), function(k) pe(so[k], sn[k, ]))
  )
}
TL <- rbindlist(TL)
fwrite(TL, paste0(out_dir, "trajectory_level.txt"), sep = "\t")
log_cat("\n################ B. whole trajectories: steps supported by the layer(s) (observed vs rewired layers) ################\n")
log_print(sig(TL[metric %in% c("mean_steps", "all3", "at_least2")]))
sup_layers <- function(i) sapply(
  i,
  function(k) paste(layers[sapply(layers, function(l) obs_hit[[l]][k])], collapse = ",")
)
Jt[, `:=`(layers_step1 = sup_layers(i1), layers_step2 = sup_layers(i2), layers_step3 = sup_layers(i3))]
Jt[, n_supported := (nzchar(layers_step1)) + (nzchar(layers_step2)) + (nzchar(layers_step3))]
Jt[, path := paste(x1, y1, y2, y3, sep = " > ")]
Jt[, path_names := paste(dname(x1), dname(y1), dname(y2), dname(y3), sep = " > ")]
Jt <- merge(Jt, J[, .(traj_id, n_12, n_123, n_1234, age_start)], by = "traj_id", all.x = TRUE)
fwrite(Jt[
  order(-n_supported, -n_1234),
  .(
    traj_id, cluster, path, path_names, n_supported, layers_step1, layers_step2, layers_step3, n_12, n_123,
    n_1234, age_start
  )
], paste0(out_dir, "trajectories_support.txt"), sep = "\t")
log_cat(
  "\ntrajectories with all three steps supported by some layer: %d of %d; trajectories_support.txt lists them with the layers of each step (steps 1, 2, 3).\n",
  sum(Jt$n_supported == 3), nrow(Jt)
)
if (sum(Jt$n_supported == 3) > 0) log_print(head(Jt[n_supported == 3][order(-n_1234)][
  ,
  .(path, cluster, layers_step1, layers_step2, layers_step3, n_1234)
], 15))

#### PART C: flow ####
SU <- STU[ok == TRUE]
SU[, cnt := n]
fin <- SU[, .(flow_in = sum(cnt)), by = .(d = y)]
fout <- SU[, .(flow_out = sum(cnt)), by = .(d = x)]
pos_tab <- rbind(
  J[, .(d = d1, p = 1L)], J[, .(d = d2, p = 2L)], J[, .(d = d3, p = 3L)],
  J[, .(d = d4, p = 4L)]
)[, .(
  n_pos1 = sum(p == 1), n_pos2 = sum(p == 2), n_pos3 = sum(p == 3),
  n_pos4 = sum(p == 4), n_traj = .N
), by = d]
NF <- Reduce(function(a, b) merge(a, b, by = "d", all = TRUE), list(pos_tab, fin, fout))
NF[is.na(flow_in), flow_in := 0]
NF[is.na(flow_out), flow_out := 0]
NF[, through := pmin(flow_in, flow_out)]
SQ <- unique(SU[, .(x, y)])
SQ[, qrow := qi(x, y)]
SQ <- SQ[!is.na(qrow)]
nodes <- NF$d
inc <- matrix(0, nrow(SQ), length(nodes))
inc[cbind(seq_len(nrow(SQ)), match(SQ$x, nodes))] <- 1
inc[cbind(seq_len(nrow(SQ)), match(SQ$y, nodes))] <- 1
nodeS <- as.numeric(crossprod(inc, oA[SQ$qrow]))
nodeN <- crossprod(inc, HA[SQ$qrow, , drop = FALSE])
NF[, `:=`(
  n_partners = colSums(inc), supported_partners = nodeS, null_mean = rowMeans(nodeN),
  null_sd = apply(nodeN, 1, sd)
)]
NF[, z_support := (supported_partners - null_mean) / pmax(null_sd, 1e-9)]
NF[, p_support := sapply(seq_len(.N), function(k) pe(supported_partners[k], nodeN[k, ]))]
NF <- copy(NF)
for (l in layers) {
  sl <- as.numeric(crossprod(inc, obs_hit[[l]][SQ$qrow]))
  set(NF, j = paste0("n_", l), value = sl)
}
NF <- copy(NF)
NF[, name := dname(d)]
setorder(NF, -through)
fwrite(NF, paste0(out_dir, "node_flow.txt"), sep = "\t")
mid <- NF[flow_in > 0 & flow_out > 0 & n_partners >= 3]
if (nrow(mid) >= 10) {
  ct <- suppressWarnings(cor.test(mid$through, mid$z_support, method = "spearman"))
  top <- mid$through >= quantile(mid$through, 0.9)
  wt <- suppressWarnings(wilcox.test(mid$z_support[top], mid$z_support[!top]))
  log_cat("\n################ C. flow concentration ################\n")
  log_cat(
    "intermediate diseases (in and out flow, >= 3 trajectory partners): %d; Spearman(through-flow, z of molecularly supported partners) = %.3f (p = %.3g); top-decile through-flow vs rest: median z %.2f vs %.2f (Wilcoxon p = %.3g)\n",
    nrow(mid), ct$estimate, ct$p.value, median(mid$z_support[top]), median(mid$z_support[!top]), wt$p.value
  )
  log_cat("top diseases by through-flow (patients in the steps; partners = trajectory neighbours; z = supported partners vs rewired layers):\n")
  log_print(sig(head(NF[, .(
    d, name, through, flow_in, flow_out, n_partners, supported_partners, null_mean,
    z_support, p_support
  )], 20)))
}

#### PART D: relays S -> X -> T with the direction of X relative to T from the registries ####
log_cat("\n################ D. relays between %s and %s ################\n", SRC, paste(TGT, collapse = ","))
if (is.na(iS) || !(SRC %in% unlist(NODES))) log_cat("%s is not in any layer: relays skipped\n", SRC) else {
  flag <- function(set, t) {
    x <- D
    list(xT = arrow(set, x, rep(t, nD)), Tx = arrow(set, rep(t, nD), x))
  }
  FL <- lapply(
    c(
      "Denmark", "Catalonia", "Replicated",
      "any"
    )[c("Denmark", "Catalonia", "Replicated", "any") %in% names(ARR)],
    function(s) setNames(lapply(TGT, function(t) flag(s, t)), TGT)
  )
  names(FL) <- c(
    "Denmark", "Catalonia", "Replicated",
    "any"
  )[c("Denmark", "Catalonia", "Replicated", "any") %in% names(ARR)]
  ## X excluded from the relays of T: S and T themselves, the diseases in HDML_RELAY_EXCLUDE (default: dementias/AD codes, trivially close to AD and F03),
  ## and, when HDML_CLEAN=1, X in the same ICD-10 block as T or with an R code
  EXC <- toupper(strsplit(Sys.getenv("HDML_RELAY_EXCLUDE", "F00,F01,F02,F03,G30,G31"), ",")[[1]])
  EXC <- EXC[nzchar(EXC)]
  EXT <- setNames(lapply(
    seq_along(TGT),
    function(i) unique(c(
      iS, iT[i], match(EXC, D)[!is.na(match(EXC, D))],
      if (CLEAN) which(!keep_clean(D, rep(TGT[i], nD)))
    ))
  ), TGT)
  log_cat(
    "relay exclusions: %s%s\n", paste(EXC, collapse = ","),
    if (CLEAN) " + same ICD-10 block as the target + R codes" else ""
  )
  ## per layer pair: relays (S-X in L1 and X-T in L2), and also the X-T neighbours of T in L2 (n_XT, xTall_*) to compare relays with non-relays
  cnt <- function(NS, NT, t, ti) {
    ex <- EXT[[t]]
    NTx <- setdiff(NT, ex)
    X <- setdiff(intersect(NS, NT), ex)
    c(n_relays = length(X), n_XT = length(NTx), unlist(lapply(names(FL), function(s) {
      f <- FL[[s]][[t]]
      c(
        setNames(sum(f$xT[X]), paste0("xT_", s)), setNames(sum(f$Tx[X] & !f$xT[X]), paste0("Tx_only_", s)),
        setNames(sum(f$xT[NTx]), paste0("xTall_", s))
      )
    })))
  }
  ## relay minus non-relay: fraction of relays that precede T minus the same fraction among the X linked to T in L2 that are not relays (isolates the contribution of the S-X link)
  derive <- function(m) {
    m <- rbind(m)
    out <- matrix(NA_real_, nrow(m), length(FL))
    for (j in seq_along(FL)) {
      s <- names(FL)[j]
      a <- m[, paste0("xT_", s)] / m[, "n_relays"]
      b <- (m[, paste0("xTall_", s)] - m[, paste0("xT_", s)]) / (m[, "n_XT"] - m[, "n_relays"])
      out[, j] <- a - b
    }
    colnames(out) <- paste0("diff_", names(FL))
    out
  }
  LP <- expand.grid(L1 = layers, L2 = layers, stringsAsFactors = FALSE)
  RO <- list()
  RN <- list()
  for (ti in seq_along(TGT)) {
    t <- TGT[ti]
    if (!(t %in% unlist(NODES))) {
      log_cat("target %s not in any layer: skipped\n", t)
      next
    }
    for (k in seq_len(nrow(LP))) {
      l1 <- LP$L1[k]
      l2 <- LP$L2[k]
      ob <- cnt(nbr_obs[[l1]]$S, nbr_obs[[l2]][[t]], t, iT[ti])
      if (ob["n_relays"] == 0) next
      nl <- t(sapply(seq_len(NNULL), function(r) cnt(RES[[l1]]$NB[[r]]$S, RES[[l2]]$NB[[r]][[t]], t, iT[ti])))
      dob <- derive(rbind(ob))
      dnl <- derive(nl)
      pdf <- sapply(colnames(dob), function(j) {
        v <- dnl[, j]
        v <- v[!is.na(v)]
        if (is.na(dob[1, j]) || !length(v)) NA_real_ else (1 + sum(v >= dob[1, j])) / (1 + length(v))
      })
      RO[[length(RO) + 1]] <- data.table(
        target = t, L1 = l1, L2 = l2, metric = names(ob),
        observed = as.numeric(ob), null_mean = colMeans(nl), fold = as.numeric(ob) / colMeans(nl),
        p_ge = sapply(seq_along(ob), function(j) pe(ob[j], nl[, j]))
      )
      RO[[length(RO) + 1]] <- data.table(
        target = t, L1 = l1, L2 = l2, metric = colnames(dob),
        observed = as.numeric(dob[1, ]), null_mean = colMeans(dnl, na.rm = TRUE), fold = NA_real_,
        p_ge = as.numeric(pdf)
      )
    }
    ## any pair of layers: union of relays
    cu <- function(NSL, NTL) {
      X <- unique(unlist(lapply(seq_len(nrow(LP)), function(k) intersect(NSL[[LP$L1[k]]], NTL[[LP$L2[k]]]))))
      X <- setdiff(X, EXT[[t]])
      c(n_relays = length(X), unlist(lapply(
        names(FL),
        function(s) c(
          setNames(sum(FL[[s]][[t]]$xT[X]), paste0("xT_", s)),
          setNames(sum(FL[[s]][[t]]$Tx[X] & !FL[[s]][[t]]$xT[X]), paste0("Tx_only_", s))
        )
      )))
    }
    ob <- cu(lapply(nbr_obs, `[[`, "S"), lapply(nbr_obs, `[[`, t))
    nl <- t(sapply(
      seq_len(NNULL),
      function(r) cu(lapply(RES, function(R) R$NB[[r]]$S), lapply(RES, function(R) R$NB[[r]][[t]]))
    ))
    RO[[length(RO) + 1]] <- data.table(
      target = t, L1 = "any", L2 = "any", metric = names(ob),
      observed = as.numeric(ob), null_mean = colMeans(nl), fold = as.numeric(ob) / colMeans(nl),
      p_ge = sapply(seq_along(ob), function(j) pe(ob[j], nl[, j]))
    )
  }
  RO <- rbindlist(RO)
  if (nrow(RO)) {
    RO[, q := p.adjust(p_ge, "BH")]
    fwrite(RO, paste0(out_dir, "relays_summary.txt"), sep = "\t")
    log_cat("relays: S-X in layer L1 and X-T in layer L2; xT_<set> = relays X that precede T in the registry (arrow X -> T in that set); Tx_only = T precedes X but not the reverse.\n")
    log_cat("union over all layer pairs (observed vs relays from the rewired layers):\n")
    log_print(sig(dcast(RO[L1 == "any"], target ~ metric, value.var = "observed")))
    log_print(sig(RO[
      L1 == "any" & grepl("^xT_", metric),
      .(target, metric, observed, null_mean, fold, p_ge)
    ]))
    log_cat(
      "\nrelay minus non-relay (diff_<set> = fraction of relays that precede T minus the same fraction among the X linked to T in L2 that are not linked to %s in L1; positive = the %s-X link adds epidemiological support), layer pairs with p <= 0.05:\n",
      SRC, SRC
    )
    log_print(sig(head(RO[grepl("^diff_", metric) & p_ge <= 0.05 & metric %in%
      c("diff_Replicated", "diff_any")][order(p_ge)], 25)[
      ,
      .(target, L1, L2, metric, observed, null_mean, p_ge)
    ]))
    log_cat("\nlayer pairs with relays enriched in X -> T arrows (Replicated or any; p <= 0.05, observed >= 2):\n")
    log_print(sig(head(RO[L1 != "any" & metric %in% c("xT_Replicated", "xT_any") & p_ge <= 0.05 &
      observed >= 2][order(p_ge)], 25)[, .(target, L1, L2, metric, observed, null_mean, fold, p_ge, q)]))
  }
  CAND <- list()
  for (ti in seq_along(TGT)) {
    t <- TGT[ti]
    for (k in seq_len(nrow(LP))) {
      l1 <- LP$L1[k]
      l2 <- LP$L2[k]
      X <- setdiff(intersect(nbr_obs[[l1]]$S, nbr_obs[[l2]][[t]]), EXT[[t]])
      if (!length(X)) next
      CAND[[length(CAND) + 1]] <- data.table(
        target = t, x = D[X], L1_source_x = l1, L2_x_target = l2, xT_Denmark = FL$Denmark[[t]]$xT[X],
        xT_Catalonia = if (!is.null(FL$Catalonia)) FL$Catalonia[[t]]$xT[X] else NA,
        xT_Replicated = if (!is.null(FL$Replicated)) FL$Replicated[[t]]$xT[X] else NA,
        Tx_Denmark = FL$Denmark[[t]]$Tx[X],
        Tx_Catalonia = if (!is.null(FL$Catalonia)) FL$Catalonia[[t]]$Tx[X] else NA
      )
    }
  }
  if (length(CAND)) {
    CAND <- rbindlist(CAND)
    CAND[, name := dname(x)]
    direct <- sapply(TGT, function(t) paste(layers[sapply(layers, function(l) iT[match(t, TGT)] %in%
      nbr_obs[[l]]$S)], collapse = ","))
    CAND[, direct_source_target_layers := direct[target]]
    fwrite(CAND[order(target, -xT_Replicated, -xT_Catalonia, -xT_Denmark)],
      paste0(out_dir, "relays_candidates.txt"),
      sep = "\t"
    )
    log_cat(
      "\nrelays_candidates.txt: %d (target, X, L1, L2) rows; direct %s-target edges by layer: %s\n",
      nrow(CAND), SRC, paste(sprintf("%s: %s", names(direct), ifelse(nzchar(direct), direct, "none")),
        collapse = "; "
      )
    )
    top <- CAND[xT_Replicated == TRUE][,
      .(layers = paste(unique(paste0(L1_source_x, ">", L2_x_target)), collapse = " "), name = name[1]),
      by = .(target, x)
    ][order(target)]
    if (nrow(top)) {
      log_cat("relays X that precede the target in BOTH registries (Replicated arrow X -> T), with the layer pairs:\n")
      log_print(head(top, 40))
    }
  }
}

#### Figure (PDF only) ####
suppressPackageStartupMessages(library(ggplot2))
tryCatch(
  {
    P <- SBL[group %in% c(main_g, other_g) & layer != "none"]
    P[, star := ifelse(!is.na(q) & q <= 0.001, "***",
      ifelse(!is.na(q) & q <= 0.01, "**", ifelse(!is.na(q) & q <= 0.05, "*", ""))
    )]
    P[, group := factor(group, rev(unique(c(main_g, other_g))))]
    P[, layer := factor(layer, c("any layer", "any layer (no miRNA)", layers))]
    P[, fold_c := pmin(pmax(fold, 0.25), 4)]
    p <- ggplot(P, aes(layer, group, fill = log2(fold_c))) +
      geom_tile(colour = "white") +
      geom_text(aes(label = star), size = 3) +
      scale_fill_gradient2(
        low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "log2 fold",
        na.value = "grey90"
      ) +
      labs(
        title = "Trajectory pairs recovered by each layer vs degree-preserving rewired layer",
        subtitle = "fold = observed / mean of the rewired layer; * BH q <= 0.05", x = NULL, y = NULL
      ) +
      theme_minimal(base_size = 9) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
    ggsave(paste0(out_dir, "steps_heatmap.pdf"), p, width = 9, height = 6.5, device = "pdf")
  },
  error = function(e) log_cat("  [plot skipped: %s]\n", conditionMessage(e))
)
log_cat("\nOutputs in %s (%.1f min)\n", out_dir, as.numeric(difftime(Sys.time(), t0, units = "mins")))
