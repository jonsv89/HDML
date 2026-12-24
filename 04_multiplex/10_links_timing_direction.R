## Do the kinds of evidence differ in when comorbidities appear and in their direction?
##
## Enrichment of comorbidity per type of evidence, early (0-1 year) against late pairs in Catalonia,
## and whether the source side of a link precedes its target in the registries.
##
## Usage: Rscript 10_links_timing_direction.R ctd <comorbidity_files> [n_perm=200] [directed_tables]
## Options: HDML_INTERLAYERS, HDML_EARLY_LATE, HDML_MIN_CASES, HDML_OUT_TAG
## Output: MultiplexAnalysis/MechanismClasses_<ml>[_<tag>]/

suppressPackageStartupMessages(library(data.table))
options(width = 230, datatable.print.nrows = 300, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
n_perm <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 200L
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
dir_files <- if (length(args) >= 4 && nzchar(args[4])) strsplit(args[4], ",")[[1]] else
  c(
    "Epidemiology/RR_net_both_0_1.txt", "Epidemiology/RR_net_both_0_5.txt",
    "Epidemiology/41467_2019_8475_MOESM6_ESM.txt"
  )
dir_files <- dir_files[file.exists(dir_files)]
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
IL_DIR <- Sys.getenv("HDML_INTERLAYERS", "HDMLN/Interlayers/")
if (!grepl("/$", IL_DIR)) IL_DIR <- paste0(IL_DIR, "/")
EARLY_LATE <- strsplit(Sys.getenv(
  "HDML_EARLY_LATE",
  "EHR/comorbidity_cat_0_1.txt,EHR/comorbidity_cat_0_5.txt"
), ",")[[1]]
MIN_CASES <- as.integer(Sys.getenv("HDML_MIN_CASES", "100"))
out_dir <- paste0("MultiplexAnalysis/MechanismClasses_", ml, if (nzchar(OUT_TAG)) paste0("_", OUT_TAG), "/")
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
set.seed(20261206)

#### Intralayers ####
lt <- fread(paste0("MultiplexAnalysis/layer_list_", ml, ".tsv"), header = FALSE, sep = "\t")
INTRA <- list()
for (i in seq_len(nrow(lt))) {
  e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
  colnames(e) <- c("a", "b")
  e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""]
  e <- data.table(a = toupper(e$a), b = toupper(e$b))[a != b]
  INTRA[[lt[[2]][i]]] <- unique(e)
}
lay <- names(INTRA)
is_sym <- grepl("symptom", lay, ignore.case = TRUE)
is_drug <- grepl("drug", lay, ignore.case = TRUE)
MOL_LAYERS <- lay[!is_sym & !is_drug]
SYM_LAYER <- lay[is_sym]
DRUG_LAYER <- lay[is_drug]
INTRA_NODES <- unique(unlist(lapply(INTRA, function(e) c(e$a, e$b))))
log_cat(
  "intralayers (%s): %s\n  molecular: %s | symptom: %s | drugs: %s\n", ml,
  paste(sprintf("%s=%d", lay, sapply(INTRA, nrow)), collapse = ", "),
  paste(MOL_LAYERS, collapse = ","), paste(SYM_LAYER, collapse = ","), paste(DRUG_LAYER, collapse = ",")
)

#### Interlayers (positive = over-represented links only); side of each column from the header (icd10_<layer>) or the file name ####
ilf <- list.files(IL_DIR, pattern = "\\.txt$")
INTER <- list()
SIDES <- list()
SRC <- c()
FAM <- c()
for (f in ilf) {
  nm <- sub("\\.txt$", "", f)
  e <- fread(paste0(IL_DIR, f), header = TRUE, sep = "\t")
  sides <- tolower(sub("^icd10_", "", names(e)[1:2], ignore.case = TRUE))
  if (length(unique(sides)) < 2 || all(sides %in% c("x", "y", "a", "b", "v1", "v2"))) {
    tk <- strsplit(nm, "_")[[1]]
    sides <- c(tk[1], paste(tk[-1], collapse = "_"))
  }
  w <- if (ncol(e) >= 3) suppressWarnings(as.numeric(e[[3]])) else rep(1, nrow(e))
  e <- data.table(a = toupper(e[[1]]), b = toupper(e[[2]]), w = w)[!is.na(w) & w > 0 & !is.na(a) & !is.na(b) &
    a != b]
  INTER[[nm]] <- unique(e[, .(a, b)])
  SIDES[[nm]] <- sides
  d1 <- grepl("drug", sides[1])
  d2 <- grepl("drug", sides[2])
  m1 <- grepl("mirna", sides[1])
  m2 <- grepl("mirna", sides[2])
  # side whose disease "acts" on the other
  SRC[nm] <- if (d1 && !d2) 1L else if (d2 && !d1) 2L else if (m1 && !m2) 1L else if (m2 &&
    !m1) 2L else NA_integer_
  FAM[nm] <- if (d1 || d2) "drug-mediated link" else "cross-layer molecular link"
}
log_cat("interlayers (positive links, self-links removed):\n")
for (nm in names(INTER))
  log_cat(
    "  %-22s %-28s %7d links; source side: %s; %s%s\n", nm, paste(SIDES[[nm]], collapse = " -> "),
    nrow(INTER[[nm]]),
    if (is.na(SRC[nm])) "none (orientation as stored)" else SIDES[[nm]][SRC[nm]], FAM[nm],
    if (grepl("symptom", nm)) "  [built with the OLD symptom layer]" else ""
  )

#### Comorbidity tables (edge lists or raw RR tables) ####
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
  raw <- TRUE
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce <- cn(d, c("cases_event", "caseswith"))
    keep <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce)) TRUE else d[[ce]] >= MIN_CASES)
  } else if (!is.na(cn(d, "or")) && !is.na(cn(d, "fdr"))) {
    ce <- cn(d, c("caseswith", "cases_event"))
    keep <- d[[cn(d, "or")]] > 1 & d[[cn(d, "fdr")]] <= 0.05 & (if (is.na(ce)) TRUE else d[[ce]] >= MIN_CASES)
  } else if (!is.na(cn(d, "adjustedrr2.5"))) {
    keep <- d[[cn(d, "adjustedrr2.5")]] > 1.01
  } else raw <- FALSE
  keep[is.na(keep)] <- FALSE
  list(a = a[keep], b = b[keep], universe = unique(c(a, b)), raw = raw)
}
tags <- sub("\\.[^.]*$", "", basename(files))
EPI <- lapply(files, read_como)
names(EPI) <- tags
EL <- if (all(file.exists(EARLY_LATE)) && length(EARLY_LATE) == 2) lapply(EARLY_LATE, read_como) else NULL

#### Directional tables ####
read_dir <- function(f) {
  d <- fread(f, header = "auto")
  ca <- cn(d, c("disease_a", "a", "disease1"))
  cb <- cn(d, c("disease_b", "b", "disease2"))
  if (is.na(ca)) ca <- names(d)[1]
  if (is.na(cb)) cb <- names(d)[2]
  ce <- cn(d, c("log_rr_shrunk", "log_rr"))
  eff <- if (!is.na(ce)) as.numeric(d[[ce]]) else {
    cr <- cn(d, c("rr_shrunk", "adjustedrr", "rr", "adjustedrr2.5"))
    if (is.na(cr)) rep(NA_real_, nrow(d)) else log(as.numeric(d[[cr]]))
  }
  ct <- cn(d, "theta")
  th <- if (!is.na(ct)) as.numeric(d[[ct]]) else rep(NA_real_, nrow(d))
  if (!is.na(cn(d, "lfsr")) && !is.na(cn(d, "ci_low_rr_shrunk"))) {
    ce2 <- cn(d, c("cases_event", "caseswith"))
    s <- d[[cn(d, "lfsr")]] < 0.05 & d[[cn(d, "ci_low_rr_shrunk")]] >= 1.01 &
      (if (is.na(ce2)) TRUE else d[[ce2]] >= MIN_CASES)
  } else if (!is.na(cn(d, "adjustedrr2.5"))) s <- as.numeric(d[[cn(
    d,
    "adjustedrr2.5"
  )]]) > 1.01 else s <- rep(TRUE, nrow(d))
  s[is.na(s)] <- FALSE
  list(
    t = data.table(
      a = toupper(as.character(d[[ca]])), b = toupper(as.character(d[[cb]])), eff = eff,
      theta = th, sig = s
    ),
    cols = sprintf(
      "disease cols %s/%s; effect %s; theta %s", ca, cb,
      if (!is.na(ce)) ce else "log(RR column)", if (!is.na(ct)) ct else "absent"
    )
  )
}
DIR <- lapply(dir_files, read_dir)
names(DIR) <- sub("\\.[^.]*$", "", basename(dir_files))

#### Disease index and keys ####
all_dis <- sort(unique(c(
  INTRA_NODES, unlist(lapply(INTER, function(e) c(e$a, e$b))), unlist(lapply(EPI, `[[`, "universe")),
  unlist(lapply(DIR, function(z) c(z$t$a, z$t$b)))
)))
nD <- length(all_dis)
ukey <- function(a, b) {
  i <- match(a, all_dis)
  j <- match(b, all_dis)
  ok <- !is.na(i) & !is.na(j) & i != j
  ifelse(ok, (pmin(i, j) - 1) * nD + pmax(i, j), NA_real_)
}
okey <- function(a, b) {
  i <- match(a, all_dis)
  j <- match(b, all_dis)
  ifelse(!is.na(i) & !is.na(j) & i != j, (i - 1) * nD + j, NA_real_)
}
dec_i <- function(k) (k - 1) %/% nD + 1
dec_j <- function(k) (k - 1) %% nD + 1
uk_set <- function(e) unique(na.omit(ukey(e$a, e$b)))

#### Evidence sets (unordered pair keys) ####
EV <- list()
EVF <- c()
for (l in lay) {
  EV[[paste0("layer: ", l)]] <- uk_set(INTRA[[l]])
  EVF[paste0("layer: ", l)] <- if (l %in% MOL_LAYERS) "shared molecular" else if (l %in%
    SYM_LAYER) "shared symptoms" else "shared drugs"
}
for (nm in names(INTER)) {
  EV[[paste0("link: ", nm)]] <- uk_set(INTER[[nm]])
  EVF[paste0("link: ", nm)] <- FAM[nm]
}
U_MOL <- unique(unlist(EV[paste0("layer: ", MOL_LAYERS)]))
U_XMOL <- unique(unlist(EV[paste0("link: ", names(INTER)[FAM == "cross-layer molecular link"])]))
U_DRL <- unique(unlist(EV[paste0("link: ", names(INTER)[FAM == "drug-mediated link"])]))
U_DRG <- unique(unlist(EV[paste0("layer: ", DRUG_LAYER)]))
U_SYM <- unique(unlist(EV[paste0("layer: ", SYM_LAYER)]))
EV[["ANY shared molecular layer"]] <- U_MOL
EVF["ANY shared molecular layer"] <- "class"
EV[["ANY cross-layer molecular link"]] <- U_XMOL
EVF["ANY cross-layer molecular link"] <- "class"
EV[["ANY drug-mediated link"]] <- U_DRL
EVF["ANY drug-mediated link"] <- "class"
EV[["drug-mediated link, no molecular evidence"]] <- setdiff(U_DRL, c(U_MOL, U_XMOL))
EVF["drug-mediated link, no molecular evidence"] <- "class"
EV[["symptoms only (no molecular, no drug)"]] <- setdiff(U_SYM, c(U_MOL, U_XMOL, U_DRL, U_DRG))
EVF["symptoms only (no molecular, no drug)"] <- "class"
class_of <- function(P) {
  cl <- rep("6 none", length(P))
  cl[P %in% U_SYM] <- "5 symptoms only"
  cl[P %in% U_DRG] <- "4 shared drugs"
  cl[P %in% U_DRL] <- "3 drug-mediated link"
  cl[P %in% U_XMOL] <- "2 cross-layer molecular link"
  cl[P %in% U_MOL] <- "1 shared molecular layer"
  cl
}
DEG <- lapply(EV, function(k) tabulate(c(dec_i(k), dec_j(k)), nD))

pairs_of <- function(U) {
  ix <- sort(match(intersect(U, INTRA_NODES), all_dis))
  m <- which(upper.tri(matrix(0L, length(ix), length(ix))), arr.ind = TRUE)
  (ix[m[, 1]] - 1) * nD + ix[m[, 2]]
}
adj_or <- function(y, x, k) {
  if (sum(x) < 5 || sum(y) < 5) return(c(NA, NA, NA))
  i <- dec_i(k)
  j <- dec_j(k)
  x <- as.integer(x)
  f <- tryCatch(suppressWarnings(glm(y ~ x + log1p(DEG_cur[i]) + log1p(DEG_cur[j]), family = binomial())),
    error = function(e) NULL
  )
  if (is.null(f)) return(c(NA, NA, NA))
  s <- summary(f)$coefficients
  if (!"x" %in% rownames(s)) return(c(NA, NA, NA))
  c(exp(s["x", 1]), exp(s["x", 1] - 1.96 * s["x", 2]), exp(s["x", 1] + 1.96 * s["x", 2]))
}

#### 1. enrichment per evidence type and network ####
log_cat("\n################ 1. enrichment of comorbidity per evidence type (OR adjusted for the degree of both diseases in that evidence) ################\n")
ENR <- list()
for (tg in tags) {
  E <- EPI[[tg]]
  P <- pairs_of(E$universe)
  y <- as.integer(P %in% uk_set(data.table(a = E$a, b = E$b)))
  log_cat(
    "#### %s: %d diseases, %d pairs, %d comorbid (%.2f%%)%s\n", tg,
    length(intersect(E$universe, INTRA_NODES)), length(P), sum(y), 100 * mean(y),
    if (E$raw) " [raw table filtered]" else ""
  )
  for (ev in names(EV)) {
    x <- P %in% EV[[ev]]
    DEG_cur <- DEG[[ev]]
    r1 <- mean(y[x])
    r0 <- mean(y[!x])
    o <- adj_or(y, x, P)
    nullf <- NA_real_
    p <- NA_real_
    if (startsWith(ev, "link: ")) {
      z <- INTER[[sub("^link: ", "", ev)]]
      nl <- numeric(n_perm)
      for (r in seq_len(n_perm)) {
        xs <- P %in% unique(na.omit(ukey(z$a, sample(z$b))))
        nl[r] <- mean(y[xs]) / mean(y[!xs])
      }
      nullf <- mean(nl, na.rm = TRUE)
      p <- (1 + sum(nl >= r1 / r0, na.rm = TRUE)) / (1 + sum(!is.na(nl)))
    }
    ENR[[length(ENR) + 1]] <- data.table(
      network = tg, evidence = ev, family = EVF[ev], n_pairs_with = sum(x), comorbid_with = sum(y[x]),
      rate_with = r1, rate_without = r0, fold = r1 / r0, OR_adj = o[1], OR_lo = o[2], OR_hi = o[3],
      null_fold = nullf, p_null = p
    )
  }
}
ENR <- rbindlist(ENR)
fwrite(ENR, paste0(out_dir, "enrichment.txt"), sep = "\t")
for (tg in tags) {
  log_cat("\n#### %s\n", tg)
  log_print(sig(ENR[network == tg, -1]))
}

#### 2. early (0-1) vs late-only (0-5 not 0-1) ####
EL_T <- NULL
if (!is.null(EL)) {
  log_cat(
    "\n################ 2. timing: pairs comorbid already in %s (early) vs only in %s (late only) ################\n",
    EARLY_LATE[1], EARLY_LATE[2]
  )
  U <- intersect(EL[[1]]$universe, EL[[2]]$universe)
  P <- pairs_of(U)
  e1 <- P %in% uk_set(data.table(a = EL[[1]]$a, b = EL[[1]]$b))
  e2 <- P %in% uk_set(data.table(a = EL[[2]]$a, b = EL[[2]]$b))
  grp <- ifelse(e1, "early", ifelse(e2, "late_only", "none"))
  log_print(table(grp))
  log_cat("(pairs early but absent from the later window: %d; they are kept as early)\n", sum(e1 & !e2))
  com <- grp != "none"
  out <- list()
  for (ev in names(EV)) {
    x <- P %in% EV[[ev]]
    DEG_cur <- DEG[[ev]]
    pe <- mean(x[grp == "early"])
    pl <- mean(x[grp == "late_only"])
    pn <- mean(x[grp == "none"])
    ft <- tryCatch(fisher.test(table(
      factor(x[com], c(FALSE, TRUE)),
      factor(grp[com] == "early", c(FALSE, TRUE))
    )), error = function(e) NULL)
    o <- adj_or(as.integer(grp[com] == "early"), x[com], P[com])
    out[[length(out) + 1]] <- data.table(
      evidence = ev, family = EVF[ev], prev_early = pe, prev_late_only = pl, prev_not_comorbid = pn,
      ratio_early_late = pe / pl, OR_early_vs_late_adj = o[1], OR_lo = o[2], OR_hi = o[3],
      p_fisher = if (is.null(ft)) NA else ft$p.value
    )
  }
  EL_T <- rbindlist(out)
  fwrite(EL_T, paste0(out_dir, "early_late.txt"), sep = "\t")
  log_print(sig(EL_T))
  cl <- class_of(P)
  ct <- as.data.table(table(class = cl, group = grp))[, share := N / sum(N), by = group]
  log_cat("\nexclusive classes by timing group (share of each group):\n")
  log_print(dcast(ct, class ~ group, value.var = "share"))
} else log_cat("\n(2. timing skipped: %s not found)\n", paste(EARLY_LATE, collapse = " / "))

#### 3. direction ####
DIRT <- list()
if (length(DIR)) {
  log_cat("\n################ 3. direction: links source disease -> target disease vs the temporal direction of the comorbidity ################\n")
  log_cat("d_logRR = log RR(source -> target) - log RR(target -> source), on comorbid pairs with both directions in the table;\n")
  log_cat("theta_dev = theta(source -> target) - 0.5 (theta: share of co-occurrences in which the first disease comes first; positive = source first).\n")
  log_cat(
    "Null: targets of the links shuffled, sources kept (n = %d). p_gt: statistic higher than null; p_lt: lower.\n",
    n_perm
  )
  for (dn in names(DIR)) {
    Dt <- DIR[[dn]]$t
    log_cat("\n#### %s: %d rows, %d significant; %s\n", dn, nrow(Dt), sum(Dt$sig), DIR[[dn]]$cols)
    Dt[, ok := okey(a, b)]
    Dt <- Dt[!is.na(ok), .(eff = mean(eff, na.rm = TRUE), theta = mean(theta, na.rm = TRUE), sig = any(sig)),
      by = ok
    ]
    Dt[, rk := (dec_j(ok) - 1) * nD + dec_i(ok)]
    effv <- setNames(Dt$eff, Dt$ok)
    thv <- setNames(Dt$theta, Dt$ok)
    sigu <- unique(c(Dt$ok[Dt$sig], Dt$rk[Dt$sig]))
    n_both <- sum(Dt$rk %in% Dt$ok)
    log_cat("ordered pairs with the reverse direction also present: %d\n", n_both)
    stat <- function(s, t) {
      st <- okey(s, t)
      ts <- okey(t, s)
      keep <- !is.na(st) & !(st %in% ts[!is.na(ts)])
      st <- unique(st[keep])
      st <- st[st %in% sigu]
      rv <- (dec_j(st) - 1) * nD + dec_i(st)
      e1 <- effv[as.character(st)]
      e2 <- effv[as.character(rv)]
      d <- e1 - e2
      t1 <- thv[as.character(st)]
      t2 <- 1 - thv[as.character(rv)]
      th <- ifelse(is.na(t1), t2, t1) - 0.5
      c(
        n = length(st), n_d = sum(!is.na(d)), d = mean(d, na.rm = TRUE),
        frac_d_pos = mean(d > 0, na.rm = TRUE), n_th = sum(!is.na(th)), th = mean(th, na.rm = TRUE)
      )
    }
    for (nm in names(INTER)) {
      z <- INTER[[nm]]
      sr <- SRC[nm]
      s <- if (!is.na(sr) && sr == 2L) z$b else z$a
      t <- if (!is.na(sr) && sr == 2L) z$a else z$b
      ob <- stat(s, t)
      nl <- t(replicate(n_perm, stat(s, sample(t))))
      pg <- function(o, v) (1 + sum(v >= o, na.rm = TRUE)) / (1 + sum(!is.na(v)))
      pl <- function(o, v) (1 + sum(v <= o, na.rm = TRUE)) / (1 + sum(!is.na(v)))
      DIRT[[length(DIRT) + 1]] <- data.table(
        table = dn, link = nm,
        direction = paste(if (!is.na(sr) && sr == 2L) rev(SIDES[[nm]]) else SIDES[[nm]],
          collapse = " -> "
        ),
        hypothesis = if (is.na(sr)) "none" else "source first", n_one_way_comorbid = ob["n"], n_d = ob["n_d"],
        d_logRR = ob["d"], null_d = mean(nl[, "d"], na.rm = TRUE),
        p_gt_d = pg(ob["d"], nl[, "d"]), p_lt_d = pl(ob["d"], nl[, "d"]), frac_d_pos = ob["frac_d_pos"],
        n_theta = ob["n_th"], theta_dev = ob["th"],
        null_theta_dev = mean(nl[, "th"], na.rm = TRUE), p_gt_theta = pg(ob["th"], nl[, "th"]),
        p_lt_theta = pl(ob["th"], nl[, "th"])
      )
    }
  }
  DIRT <- rbindlist(DIRT)
  fwrite(DIRT, paste0(out_dir, "direction.txt"), sep = "\t")
  log_print(sig(DIRT))
} else log_cat("\n(3. direction skipped: no directional table found; pass them as the 4th argument)\n")

#### 4. exclusive classes of the replicated comorbidities ####
dk <- tags[grepl("den|dk", tags, ignore.case = TRUE)]
ca <- tags[grepl("cat", tags, ignore.case = TRUE)]
if (length(dk) && length(ca)) {
  d1 <- dk[1]
  c1 <- ca[length(ca)]
  log_cat(
    "\n################ 4. exclusive classes: replicated comorbidities (%s AND %s) vs pairs comorbid in neither ################\n",
    d1, c1
  )
  U <- intersect(EPI[[d1]]$universe, EPI[[c1]]$universe)
  P <- pairs_of(U)
  y1 <- P %in% uk_set(data.table(a = EPI[[d1]]$a, b = EPI[[d1]]$b))
  y2 <- P %in% uk_set(data.table(a = EPI[[c1]]$a, b = EPI[[c1]]$b))
  grp <- ifelse(y1 & y2, "replicated", ifelse(y1, "Denmark only", ifelse(y2, "Catalonia only", "neither")))
  ct <- as.data.table(table(class = class_of(P), group = grp))[, share := N / sum(N), by = group]
  W <- dcast(ct, class ~ group, value.var = "share")
  W2 <- dcast(ct, class ~ group, value.var = "N")
  setnames(W2, -1, paste0("n_", names(W2)[-1]))
  CL <- merge(W, W2, by = "class")
  if ("neither" %in% names(CL) && "replicated" %in% names(CL)) CL[, fold_replicated_vs_neither := replicated /
    neither]
  fwrite(CL, paste0(out_dir, "classes.txt"), sep = "\t")
  log_print(sig(CL))
} else log_cat("\n(4. classes skipped: need one Danish and one Catalan network among the comorbidity files)\n")

log_cat("\nReading guide. 1: a kind of evidence is informative if OR_adj > 1 and, for links, fold > null_fold with small p_null, in Denmark AND Catalonia.\n")
log_cat("2: ratio_early_late > 1 / OR_early_vs_late_adj > 1 means the evidence marks pairs that become comorbid early (prediction for symptoms only);\n")
log_cat("   < 1 marks late comorbidity (prediction for drug-mediated links).\n")
log_cat("3: for drug-mediated links, d_logRR and theta_dev above their null (p_gt small) mean that the disease whose drugs act on the other tends to come first.\n")
log_cat("4: share of each exclusive class among replicated comorbidities vs pairs comorbid in neither network.\n")
log_cat("Outputs in %s\n", out_dir)
