## Layers against age-stratified comorbidity networks.
##
## A. Fold over rewired layers in every age group, with all pairs and with equal numbers of pairs.
## B. Are pairs that persist across age groups better supported?
## C. Directed design against co-occurrence.
##
## Usage: Rscript 07_age_groups.R <ml> <age_data_dir> [dk_file,cat_file]
## age_data_dir holds edges.rds (directed) and/or edges_cooc.rds (co-occurrence).
## Options: HDML_AGE_POP, HDML_AGE_WIN, HDML_AGE_DROP, HDML_AGE_TOPK, HDML_NULL, HDML_CORES
## Output: MultiplexAnalysis/AgeLayers_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(igraph)
  library(parallel)
})
options(width = 220, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 07_age_groups.R <ml> <age_data_dir> [dk_file,cat_file]")
ml <- args[1]
AD <- sub("/$", "", args[2])
epi_files <- if (length(args) >= 3 && nzchar(args[3])) strsplit(args[3], ",")[[1]] else NULL
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
POP <- Sys.getenv("HDML_AGE_POP", "Combined")
WIN <- Sys.getenv("HDML_AGE_WIN", "")
DROP <- strsplit(Sys.getenv("HDML_AGE_DROP", "90+"), ",")[[1]]
NNULL <- as.integer(Sys.getenv("HDML_NULL", "1000"))
THIN <- as.numeric(Sys.getenv("HDML_NULL_THIN", "2"))
CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, detectCores() - 1)))
CLEAN <- Sys.getenv("HDML_CLEAN", "1") == "1"
TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0("MultiplexAnalysis/AgeLayers_", ml, if (nzchar(TAG)) paste0("_", TAG), "/")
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
t0 <- Sys.time()
set.seed(1)

#### Age networks ####
rdx <- function(stem) {
  for (e in c(".rds", ".txt", ".tsv")) {
    f <- file.path(AD, paste0(stem, e))
    if (file.exists(f)) return(as.data.table(if (e == ".rds") readRDS(f) else fread(f)))
  }
  NULL
}
# a single table of directed age-stratified links (e.g. multilayer_modules/edges_0_5.csv.gz)
if (file.exists(AD) && !dir.exists(AD)) {
  ED <- fread(AD)
  nm <- tolower(names(ED))
  setnames(ED, names(ED), nm)
  if (!"rr" %in% nm) {
    rc <- intersect(c("rr_shrunk", "adjustedrr", "or"), nm)[1]
    if (is.na(rc)) stop("no RR column in ", AD)
    setnames(ED, rc, "RR")
  } else setnames(ED, "rr", "RR")
  if (!"n_events" %in% nm) {
    nc <- intersect(c("cases_event", "n", "count"), nm)[1]
    if (!is.na(nc)) setnames(ED, nc, "n_events") else ED[, n_events := NA_real_]
  }
  if (!"window" %in% nm) ED[, window := "file"]
  if (!"population" %in% nm) ED[, population := "Combined"]
  EC <- NULL
  log_cat("age networks from %s: populations %s\n", AD, paste(unique(ED$population), collapse = ", "))
} else {
  ED <- rdx("edges")
  EC <- rdx("edges_cooc")
}
if (is.null(ED) && is.null(EC)) stop("No edges.rds / edges_cooc.rds in ", AD)
age_ord <- function(x) {
  x <- unique(x)
  x[order(suppressWarnings(as.numeric(sub("[^0-9].*$", "", x))))]
}
NETS <- list()
if (!POP %in% unique(c(ED$population, EC$population))) {
  alt <- intersect(c("total", "Total", "Combined", "all"), unique(c(ED$population, EC$population)))[1]
  if (!is.na(alt)) {
    log_cat("population %s not found; using %s\n", POP, alt)
    POP <- alt
  }
}
if (!is.null(ED)) {
  if (!nzchar(WIN)) WIN <- tail(sort(unique(ED$window)), 1)
  d <- ED[population == POP & window == WIN]
  log_cat("directed network: population %s, window %s, %d directed pairs\n", POP, WIN, nrow(d))
  d <- d[, .(
    a = toupper(pmin(disease_a, disease_b)), b = toupper(pmax(disease_a, disease_b)), RR,
    n = n_events, age_band
  )][order(-RR)][!duplicated(paste(a, b, age_band))]
  NETS[["Directed"]] <- d
}
if (!is.null(EC)) {
  d <- EC[population == POP]
  log_cat("co-occurrence network: population %s, %d pairs\n", POP, nrow(d))
  d <- d[, .(
    a = toupper(pmin(disease_a, disease_b)), b = toupper(pmax(disease_a, disease_b)), RR,
    n = NA_real_, age_band
  )][order(-RR)][!duplicated(paste(a, b, age_band))]
  NETS[["Co-occurrence"]] <- d
}
tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
for (k in names(NETS)) {
  d <- NETS[[k]][a != b & !age_band %in% DROP]
  if (CLEAN) d <- d[!(substr(a, 1, 1) == substr(b, 1, 1) & tn(a) == tn(b)) & substr(a, 1, 1) != "R" &
    substr(b, 1, 1) != "R"]
  NETS[[k]] <- d
}
AGES <- age_ord(unlist(lapply(NETS, function(d) d$age_band)))
log_cat("strata: %s (left out: %s)\n", paste(AGES, collapse = ", "), paste(DROP, collapse = ", "))

#### Layers (as the layer recovery script) ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
layers <- lt[[2]]
ann_file <- function(l) {
  m <- c(
    gene = "ICD10_gene.txt", miRNA = "ICD10_miRNA.txt", metabolome = "ICD10_metabolome.txt",
    microbiome = "ICD10_microbiome.txt",
    methylome = "ICD10_methylome.txt", transcriptome = "ICD10_transcriptome.txt",
    symptom = "ICD10_mksymptom.txt",
    drugs = if (grepl("chemblall", ml)) "ICD10_drugchembl2.txt" else if (grepl(
      "chembl",
      ml
    )) "ICD10_drugchembl.txt" else "ICD10_drug.txt"
  )
  if (l %in% names(m)) paste0(DATA, m[[l]]) else ""
}
LE <- list()
NODES <- list()
for (i in seq_along(layers)) {
  l <- layers[i]
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  setnames(e, c("a", "b"))
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
  LE[[l]] <- unique(e[, .(a = pmin(a, b), b = pmax(a, b))])
  nd <- unique(c(e$a, e$b))
  f <- ann_file(l)
  if (nzchar(f) && file.exists(f)) {
    t <- fread(f)
    nmz <- tolower(names(t))
    keep <- if ("occurrence" %in% nmz) as.numeric(t[[which(nmz == "occurrence")]]) > 0 else rep(TRUE, nrow(t))
    nd <- unique(c(nd, toupper(as.character(t[[1]])[keep])))
  }
  NODES[[l]] <- nd
}
log_cat("layers: %s\n", paste(sprintf("%s (%d edges)", layers, sapply(LE, nrow)), collapse = ", "))

#### Integer pair index over all codes ####
CODES <- sort(unique(c(
  unlist(lapply(LE, function(e) c(e$a, e$b))),
  unlist(lapply(NETS, function(d) c(d$a, d$b))), unlist(NODES)
)))
nC <- length(CODES)
pidx <- function(a, b) {
  i <- match(a, CODES)
  j <- match(b, CODES)
  lo <- pmin(i, j)
  hi <- pmax(i, j)
  (lo - 1) * nC + hi
}
okclean <- local({
  v <- rep(TRUE, nC * nC)
  if (CLEAN) {
    L1 <- substr(CODES, 1, 1)
    T1 <- tn(CODES)
    g <- CJ(i = seq_len(nC), j = seq_len(nC))
    bad <- (L1[g$i] == L1[g$j] & !is.na(T1[g$i]) & !is.na(T1[g$j]) & T1[g$i] == T1[g$j]) | L1[g$i] == "R" |
      L1[g$j] == "R"
    v[(g$i - 1) * nC + g$j] <- !bad
    rm(g)
  }
  v
})
## stratum sets: comorbid pairs (logical lookup over pair index) and diagnoses present
TOPK <- as.integer(Sys.getenv("HDML_AGE_TOPK", "0"))
if (!TOPK) TOPK <- min(unlist(lapply(NETS, function(d) d[, .N, by = age_band]$N)))
SET <- list()
INFO <- list()
for (k in names(NETS)) for (ag in AGES) {
  d <- NETS[[k]][age_band == ag]
  if (!nrow(d)) next
  for (v in c("all", "equal")) {
    dd <- if (v == "all") d else d[order(-RR)][seq_len(min(.N, TOPK))]
    id <- paste(k, ag, v, sep = "|")
    look <- logical(nC * nC)
    look[pidx(dd$a, dd$b)] <- TRUE
    SET[[id]] <- list(look = look, nodes = unique(c(d$a, d$b)), n = nrow(dd))
  }
}
log_cat("equal-size variant: the %d strongest pairs (RR) of each stratum\n", TOPK)

#### A. observed and rewired overlaps ####
count_all <- function(key, l) sapply(names(SET), function(id) {
  s <- SET[[id]]
  sum(s$look[key])
})
## testability: both diagnoses annotated in the layer and present in the stratum; restricting the layer edges to those pairs is the same
## for observed and rewired copies (degrees are kept), so overlap = edges of the layer that are comorbid pairs of the stratum
one_layer <- function(l) {
  e <- LE[[l]]
  key <- pidx(e$a, e$b)
  key <- key[okclean[key]]
  obs <- count_all(key, l)
  g <- graph_from_data_frame(e, directed = FALSE)
  ne <- ecount(g)
  NUL <- matrix(0, NNULL, length(SET))
  g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = 10 * ne))
  for (r in seq_len(NNULL)) {
    g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = max(1, round(THIN * ne))))
    el <- as_edgelist(g, names = TRUE)
    kk <- pidx(el[, 1], el[, 2])
    kk <- kk[okclean[kk]]
    NUL[r, ] <- count_all(kk, l)
  }
  tst <- sapply(names(SET), function(id) {
    nd <- intersect(SET[[id]]$nodes, NODES[[l]])
    length(nd)
  })
  data.table(
    layer = l, id = names(SET), obs = obs, null_mean = colMeans(NUL), null_sd = apply(NUL, 2, sd),
    null_lo = apply(NUL, 2, quantile, 0.025), null_hi = apply(NUL, 2, quantile, 0.975),
    p = (1 + colSums(NUL >= rep(obs, each = NNULL))) / (1 + NNULL), n_diag_testable = tst
  )
}
log_cat(
  "rewiring: %d copies per layer (burn-in 10 x edges swaps, %.0f x edges between copies), %d cores...\n",
  NNULL, THIN, CORES
)
A <- rbindlist(mclapply(layers, one_layer, mc.cores = CORES, mc.preschedule = FALSE))
A[, c("network", "age_band", "variant") := tstrsplit(id, "|", fixed = TRUE)]
A[, id := NULL]
A[, n_pairs := sapply(paste(network, age_band, variant, sep = "|"), function(x) SET[[x]]$n)]
A[, `:=`(fold = obs / null_mean, z = (obs - null_mean) / null_sd)]
A[, q := p.adjust(p, "BH"), by = .(network, variant)]
A[, age_band := factor(age_band, AGES)]
setorder(A, network, variant, layer, age_band)
fwrite(A, paste0(out_dir, "A_fold_by_age.txt"), sep = "\t")
log_cat(
  "\n################ A. fold over the rewired layer by age stratum (all pairs; * BH q <= 0.05) (%.1f min) ################\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
for (k in names(NETS)) {
  log_cat("\n%s\n", k)
  log_print(dcast(A[network == k & variant == "all"][
    ,
    fr := sprintf("%.2f%s", fold, ifelse(q <= 0.05, "*", ""))
  ], layer ~ age_band, value.var = "fr"))
}
## trend of log fold with age (weighted; var(log fold) ~ 1/obs + (sd/mean)^2)
mid <- function(x) {
  v <- as.numeric(sub("[^0-9].*$", "", as.character(x)))
  v + 5
}
TR <- A[obs > 0 & null_mean > 0,
  {
    w <- 1 / (1 / obs + (null_sd / null_mean)^2)
    m <- lm(log(fold) ~ I(mid(age_band) / 10), weights = w)
    s <- summary(m)$coefficients
    if (nrow(s) < 2) list(
      slope_per_decade = NA_real_, se = NA_real_, p = NA_real_,
      n_strata = .N
    ) else list(slope_per_decade = s[2, 1], se = s[2, 2], p = s[2, 4], n_strata = .N)
  },
  by = .(network, variant, layer)
]
TR[, q := p.adjust(p, "BH"), by = .(network, variant)]
fwrite(TR, paste0(out_dir, "A_trend.txt"), sep = "\t")
log_cat("\ntrend of log fold per decade of age (positive = the layer supports comorbidity more at older ages):\n")
log_print(TR[, .(network, variant, layer,
  change_per_decade = sprintf("%+.1f%%", 100 * (exp(slope_per_decade) - 1)), p = signif(p, 2),
  q = signif(q, 2)
)])

#### B. reproducibility across ages ####
ann_pairs <- function(l, K) {
  s <- tstrsplit(K, " ")
  s[[1]] %in% NODES[[l]] & s[[2]] %in% NODES[[l]]
}
ldeg <- lapply(LE, function(e) table(c(e$a, e$b)))
g0 <- function(tab, x) {
  v <- as.numeric(tab[x])
  v[is.na(v)] <- 0
  v
}
q5 <- function(x) {
  if (uniqueN(x[!is.na(x)]) < 2) return(rep(1L, length(x)))
  br <- unique(quantile(x, seq(0, 1, 0.2), na.rm = TRUE))
  as.integer(cut(x, br, include.lowest = TRUE))
}
REP <- NULL
if (!is.null(epi_files)) {
  rd <- function(f) {
    d <- fread(f, header = "auto")
    unique(paste(toupper(pmin(d[[1]], d[[2]])), toupper(pmax(d[[1]], d[[2]]))))
  }
  KD <- rd(epi_files[1])
  KC <- rd(epi_files[2])
  REP <- intersect(KD, KC)
  log_cat(
    "\nDanish-Catalan replicated pairs (from %s): %d\n", paste(basename(epi_files), collapse = ", "),
    length(REP)
  )
}
BR <- list()
for (k in names(NETS)) {
  S <- NETS[[k]][, .(
    n_strata = uniqueN(age_band), max_rr = max(RR),
    max_n = if (all(is.na(n))) NA_real_ else max(n, na.rm = TRUE)
  ), by = .(a, b)]
  S[, key := paste(a, b)]
  S[, pi := pidx(a, b)]
  log_cat(
    "\n%s: %d clean comorbid pairs in >= 1 stratum; strata per pair: %s\n", k, nrow(S),
    paste(sprintf("%s:%d", names(table(pmin(S$n_strata, 7))), table(pmin(S$n_strata, 7))), collapse = " ")
  )
  for (l in layers) {
    D <- S[ann_pairs(l, key)]
    if (nrow(D) < 50) next
    ek <- pidx(LE[[l]]$a, LE[[l]]$b)
    D[, y := pi %in% ek]
    D[, `:=`(da = g0(ldeg[[l]], a), db = g0(ldeg[[l]], b))]
    if (sum(D$y) < 5) next
    nterm <- if (all(is.na(D$max_n))) "" else " + log1p(max_n)"
    f1 <- paste0("y ~ n_strata + log(max_rr)", nterm, " + log1p(da) + log1p(db)")
    m <- tryCatch(suppressWarnings(glm(as.formula(f1), data = D, family = binomial())),
      error = function(e) NULL
    )
    if (!is.null(m)) {
      b <- coef(m)["n_strata"]
      se <- sqrt(diag(vcov(m)))["n_strata"]
      BR[[length(BR) + 1]] <- data.table(
        network = k, layer = l, model = "per additional stratum (adjusted)",
        OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
        n = nrow(D)
      )
    }
    E2 <- D[n_strata == 1 | n_strata >= 5]
    st <- paste(
      q5(log(E2$max_rr)), if (all(is.na(E2$max_n))) 1L else q5(E2$max_n),
      q5(log1p(E2$da) + log1p(E2$db))
    )
    t <- table(factor(E2$n_strata >= 5, c(TRUE, FALSE)), factor(E2$y, c(TRUE, FALSE)), st)
    keep <- apply(t, 3, function(x) sum(x) > 1 && all(rowSums(x) > 0))
    t <- t[, , keep, drop = FALSE]
    r <- if (dim(t)[3] >= 2) tryCatch(mantelhaen.test(t), error = function(e) NULL) else NULL
    if (!is.null(r) && is.finite(r$conf.int[2])) BR[[length(BR) + 1]] <- data.table(
      network = k, layer = l,
      model = ">= 5 strata vs 1 (Mantel-Haenszel)", OR = unname(r$estimate), lo = r$conf.int[1],
      hi = r$conf.int[2], p = r$p.value, n = nrow(E2)
    )
    if (!is.null(REP)) {
      D[, replicated := key %in% REP]
      m2 <- tryCatch(suppressWarnings(glm(as.formula(paste0(f1, " + replicated")),
        data = D,
        family = binomial()
      )), error = function(e) NULL)
      if (!is.null(m2)) for (tm in c("n_strata", "replicatedTRUE")) if (tm %in% names(coef(m2))) {
        b <- coef(m2)[tm]
        se <- sqrt(diag(vcov(m2)))[tm]
        BR[[length(BR) + 1]] <- data.table(
          network = k, layer = l,
          model = if (tm == "n_strata") "per additional stratum (+ replication)" else "replicated in Denmark (+ strata)",
          OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
          n = nrow(D)
        )
      }
    }
  }
}
B <- rbindlist(BR)
if (nrow(B)) {
  B[, q := p.adjust(p, "BH"), by = .(network, model)]
  fwrite(B, paste0(out_dir, "B_age_stability.txt"), sep = "\t")
  log_cat("\n################ B. reproducibility across ages: odds ratio of a layer edge ################\n")
  log_print(dcast(
    B[, .(network, layer, model,
      txt = sprintf("%.2f (%.2f-%.2f)%s", OR, lo, hi, ifelse(q <= 0.05, "*", ""))
    )], network + layer ~ model,
    value.var = "txt"
  ))
}

#### C. directed vs co-occurrence ####
if (all(c("Directed", "Co-occurrence") %in% names(NETS))) {
  CR <- list()
  X <- merge(NETS$Directed[, .(a, b, age_band, dirn = TRUE)],
    NETS[["Co-occurrence"]][, .(a, b, age_band, cooc = TRUE)],
    by = c("a", "b", "age_band"), all = TRUE
  )
  X[is.na(dirn), dirn := FALSE]
  X[is.na(cooc), cooc := FALSE]
  X[, cls := fifelse(dirn & cooc, "both", fifelse(dirn, "directed only", "co-occurrence only"))]
  log_cat(
    "\n################ C. pairs per stratum: %s ################\n",
    paste(sprintf("%s %d", names(table(X$cls)), table(X$cls)), collapse = ", ")
  )
  for (l in layers) {
    D <- X[ann_pairs(l, paste(a, b))]
    if (nrow(D) < 50) next
    ek <- pidx(LE[[l]]$a, LE[[l]]$b)
    D[, y := pidx(a, b) %in% ek]
    D[, `:=`(da = g0(ldeg[[l]], a), db = g0(ldeg[[l]], b), cls = relevel(factor(cls), "directed only"))]
    m <- tryCatch(suppressWarnings(glm(y ~ cls + log1p(da) + log1p(db) + age_band,
      data = D,
      family = binomial()
    )), error = function(e) NULL)
    if (is.null(m)) next
    for (tm in c("clsco-occurrence only", "clsboth")) if (tm %in% names(coef(m))) {
      b <- coef(m)[tm]
      se <- sqrt(diag(vcov(m)))[tm]
      CR[[length(CR) + 1]] <- data.table(
        layer = l, contrast = paste(sub("^cls", "", tm), "vs directed only"),
        OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
        n = nrow(D)
      )
    }
  }
  C <- rbindlist(CR)
  if (nrow(C)) {
    C[, q := p.adjust(p, "BH"), by = contrast]
    fwrite(C, paste0(out_dir, "C_directed_vs_cooc.txt"), sep = "\t")
    log_print(C[, .(layer, contrast, OR = sprintf("%.2f (%.2f-%.2f)", OR, lo, hi), q = signif(q, 2))])
  }
}

#### Figure (vector PDF) ####
COL <- c(
  symptom = "#F6C28B", miRNA = "#A9D4EE", gene = "#9FD8B7", transcriptome = "#F4E79A",
  drugs = "#9DB4E0", microbiome = "#EFA9A0", metabolome = "#DDB3D6", methylome = "#CFCFCF"
)
DARK <- c(
  symptom = "#D9893A", miRNA = "#4F95C2", gene = "#3F9B6A", transcriptome = "#BFA92E",
  drugs = "#4C6FB5", microbiome = "#C9645A", metabolome = "#A86A9E", methylome = "#8A8A8A"
)
LAB <- c(
  symptom = "Symptoms", miRNA = "miRNAs", gene = "Genes", transcriptome = "Transcriptome",
  drugs = "Drugs", microbiome = "Microbiome", metabolome = "Metabolome", methylome = "Methylome"
)
G <- A[variant == "all" & null_mean > 0][, `:=`(
  lab = factor(ifelse(layer %in% names(LAB), LAB[layer], layer), LAB[names(LAB) %in% layer]), sig = q <= 0.05,
  flo = obs / null_hi, fhi = obs / pmax(null_lo, 0.5)
)]
p <- ggplot(G, aes(age_band, fold, group = layer, colour = layer)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(aes(fill = layer, shape = sig), size = 2, stroke = 0.5) +
  scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 1), guide = "none") +
  scale_colour_manual(values = DARK, labels = LAB, name = NULL) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_y_log10() +
  facet_wrap(~network, nrow = 1) +
  scale_x_discrete(labels = function(x) gsub("_", "-", x)) +
  labs(
    x = "Age group (years)", y = "Fold over rewired layer (log scale)",
    caption = "Filled symbols: BH q <= 0.05"
  ) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "bottom", axis.text = element_text(colour = "black", size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey93", colour = NA), strip.text = element_text(face = "bold")
  )
ggsave(paste0(out_dir, "age_layers.pdf"), p, width = 7.2, height = 3.8, device = "pdf")
log_cat("\nOutputs in %s (%.1f min)\n", out_dir, as.numeric(difftime(Sys.time(), t0, units = "mins")))
