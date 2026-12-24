## Classes of disease pairs by epidemiological, molecular and genetic support.
##
## Full support, missing biology, HDML without genetics, unexplained replicated, shared biology
## without comorbidity and single-cohort without support.
##
## Usage: Rscript 08_pair_classes.R <pairs.txt> [age_networks_file]
## Options: HDML_MOL_LAYERS, HDML_GEN_LAYER, HDML_NAMES, HDML_TOP
## Output: <pairs dir>/Discordance/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
options(width = 220, datatable.print.class = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 08_pair_classes.R <pairs.txt> [Catalan age edges .csv.gz]")
P <- fread(args[1])
AGEF <- if (length(args) > 1) args[2] else ""
out_dir <- file.path(dirname(args[1]), "Discordance")
dir.create(out_dir, showWarnings = FALSE)
report <- file.path(out_dir, "summary.txt")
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
TOP <- as.integer(Sys.getenv("HDML_TOP", "15"))
gens <- sub("^e_", "", grep("^e_", names(P), value = TRUE))
GEN <- Sys.getenv("HDML_GEN_LAYER", if ("replicated" %in% gens) "replicated" else gens[1])
lays <- sub("^le_", "", grep("^le_", names(P), value = TRUE))
MOL <- intersect(strsplit(
  Sys.getenv("HDML_MOL_LAYERS", "gene,transcriptome,metabolome,methylome,microbiome"),
  ","
)[[1]], lays)
log_cat(
  "genetic layer: %s; molecular layers: %s; also reported: %s\n", GEN, paste(MOL, collapse = ", "),
  paste(setdiff(lays, MOL), collapse = ", ")
)

#### Axes ####
P[, gen_t := get(paste0("t_", GEN))]
P[, gen := get(paste0("e_", GEN))]
P[, mol_t := Reduce(`|`, lapply(MOL, function(l) get(paste0("lt_", l))))]
P[, mol := Reduce(`|`, lapply(MOL, function(l) get(paste0("le_", l)) & get(paste0("lt_", l))))]
P[, mol_n := Reduce(`+`, lapply(MOL, function(l) as.integer(get(paste0("le_", l)) & get(paste0("lt_", l)))))]
for (l in setdiff(lays, MOL)) set(P, j = paste0("x_", l), value = P[[paste0("le_", l)]] &
  P[[paste0("lt_", l)]])
P[, epi := factor(
  fifelse(
    n_cohorts >= 2, "replicated",
    fifelse(n_cohorts == 1, "single cohort", "not comorbid")
  ),
  c("replicated", "single cohort", "not comorbid")
)]
rgc <- paste0("rg_", if (GEN == "replicated") gens[gens != "replicated"][1] else GEN)
sec <- sub("^rg_", "se_", rgc)
P[, `:=`(rg = get(rgc), rg_se = get(sec))]
D <- P[gen_t == TRUE & mol_t == TRUE]
D[, class := fcase(epi == "replicated" & mol & gen, "Full support",
  epi == "replicated" & !mol & gen, "Missing biology",
  epi == "replicated" & mol & !gen, "HDML without genetics",
  epi == "replicated" & !mol & !gen, "Unexplained replicated",
  epi == "not comorbid" & mol & gen, "Shared biology, not comorbid",
  epi == "single cohort" & !mol & !gen, "Single-cohort, no support",
  default = "Other"
)]
log_cat("pairs testable in the genetic layer and >= 1 molecular layer: %d of %d\n\n", nrow(D), nrow(P))

#### Share with genetics by epidemiology x HDML ####
T1 <- D[, .(pairs = .N, genetic = sum(gen), share_genetic = round(mean(gen), 4)),
  by = .(epi, HDML = fifelse(mol, "HDML edge", "no HDML edge"))
][order(epi, HDML)]
log_cat("################ share of pairs with positive genetic correlation, by epidemiology and HDML support ################\n")
log_print(T1)
m <- tryCatch(
  glm(gen ~ I(n_cohorts >= 2) * mol + log1p(get(paste0("da_", GEN))) +
    log1p(get(paste0("db_", GEN))) + log(rg_se), data = D[is.finite(rg_se)], family = binomial),
  error = function(e) NULL
)
if (!is.null(m)) {
  cf <- summary(m)$coefficients
  rn <- rownames(cf)
  f <- function(r) if (r %in% rn) sprintf(
    "%.2f (%.2f-%.2f), p = %.2g", exp(cf[r, 1]),
    exp(cf[r, 1] - 1.96 * cf[r, 2]), exp(cf[r, 1] + 1.96 * cf[r, 2]), cf[r, 4]
  ) else "NA"
  log_cat(
    "\nodds ratio of genetic correlation (adjusted for genetic-layer degrees and precision):\n  replicated, among pairs without HDML edge: %s\n  HDML edge, among non-replicated pairs: %s\n  interaction: %s\n",
    f("I(n_cohorts >= 2)TRUE"), f("molTRUE"), f("I(n_cohorts >= 2)TRUE:molTRUE")
  )
}
if ("art_ab" %in% names(D)) {
  Dn <- D[lit_ok == TRUE & art_ab == 0]
  log_cat(
    "never co-mentioned pairs: %d; share with genetics, replicated without HDML edge %.3f (%d) vs not comorbid without HDML edge %.3f (%d)\n",
    nrow(Dn),
    mean(Dn[epi == "replicated" & !mol]$gen), nrow(Dn[epi == "replicated" & !mol]),
    mean(Dn[epi == "not comorbid" & !mol]$gen), nrow(Dn[epi == "not comorbid" & !mol])
  )
}

#### Typical age at diagnosis (Catalan age networks) and power (Austria) ####
HAS_AGE <- nzchar(AGEF) && file.exists(AGEF)
if (HAS_AGE) {
  A <- fread(AGEF)
  setnames(A, tolower(names(A)))
  if ("population" %in% names(A)) A <- A[population %in% c("total", "Combined")]
  ce <- intersect(c("cases_event", "caseswith", "n_events"), names(A))[1]
  mid <- function(b) {
    b <- gsub("\\+", "-100", b)
    s <- tstrsplit(b, "-", fixed = TRUE)
    (as.numeric(s[[1]]) + pmin(as.numeric(s[[2]]), 100)) / 2
  }
  A[, age := mid(age_band)]
  if (is.na(ce)) {
    A[, w_ := 1]
    cat("  (age table has no case-count column: typical age is the unweighted mean of the age bands in which the diagnosis is the first of a comorbid pair)\n")
  } else A[, w_ := as.numeric(get(ce))]
  AG <- A[, .(age_dx = weighted.mean(age, w_), n = sum(w_)), by = .(code = toupper(disease_a))]
  D[AG, on = c(a = "code"), age_a := i.age_dx]
  D[AG, on = c(b = "code"), age_b := i.age_dx]
  D[, age_gap := abs(age_a - age_b)]
  log_cat(
    "\ntypical age at diagnosis (index diagnoses in %s, weighted by cases when available): %d diagnoses\n",
    basename(AGEF), nrow(AG)
  )
}
HAS_ART <- "art_ab" %in% names(D)
HAS_ATE <- "at_exp" %in% names(D) # evaluated outside j: D has a column named D
S <- D[, .(
  pairs = .N, median_coment = if (HAS_ART) as.numeric(median(art_ab[lit_ok == TRUE])) else NA_real_,
  median_age_gap = if (HAS_AGE) median(age_gap, na.rm = TRUE) else NA_real_,
  median_expected_AT = if (HAS_ATE) median(at_exp, na.rm = TRUE) else NA_real_,
  median_rg = median(rg, na.rm = TRUE)
), by = class][order(class)]
log_cat("\n################ classes ################\n")
log_print(S)
cmp <- function(v, lab) {
  x <- D[class == "Shared biology, not comorbid"][[v]]
  y <- D[class == "Full support"][[v]]
  if (sum(is.finite(x)) > 5 &&
    sum(is.finite(y)) > 5) log_cat(
    "  %s: shared biology not comorbid median %.2f vs full support %.2f, Wilcoxon p = %.2g\n",
    lab, median(x, na.rm = TRUE), median(y, na.rm = TRUE), wilcox.test(x, y)$p.value
  )
}
log_cat("\n'Shared biology, not comorbid' vs 'Full support':\n")
if (HAS_AGE) cmp("age_gap", "difference in typical age at diagnosis (years)")
if ("at_exp" %in% names(D)) cmp("at_exp", "expected co-occurring patients in Austria (power)")
if ("art_ab" %in% names(D)) {
  D[, lit := fifelse(lit_ok, art_ab, NA_real_)]
  cmp("lit", "co-mentioning articles")
}

#### Top pairs per class (case studies) ####
NM <- Sys.getenv("HDML_NAMES", "")
nmv <- NULL
if (nzchar(NM) && file.exists(NM)) {
  n <- fread(NM)
  nmv <- setNames(as.character(n[[2]]), toupper(n[[1]]))
}
nm <- function(x) if (is.null(nmv)) x else ifelse(is.na(nmv[x]), x, paste0(x, " ", substr(nmv[x], 1, 30)))
D[, rg_z := rg / rg_se]
extra <- paste0("x_", setdiff(lays, MOL))
D[, other_layers := apply(.SD, 1, function(v) paste(sub("^x_", "", extra)[as.logical(v)], collapse = ",")),
  .SDcols = extra
]
TP <- rbindlist(lapply(c(
  "Missing biology", "Shared biology, not comorbid", "Full support",
  "Unexplained replicated", "HDML without genetics"
), function(cl) {
  x <- D[class == cl]
  if (!nrow(x)) return(NULL)
  x <- if (cl %in% c("Unexplained replicated")) x[order(-n_cohorts, if ("art_ab" %in% names(x)) -
    art_ab else 0)] else x[order(-rg_z)]
  x[1:min(TOP, .N), .(class,
    a = nm(a), b = nm(b), combo, rg = round(rg, 2), rg_z = round(rg_z, 1), mol_layers = mol_n, other_layers,
    coment = if ("art_ab" %in% names(x)) art_ab else NA,
    age_a = if (HAS_AGE) round(age_a) else NA, age_b = if (HAS_AGE) round(age_b) else NA
  )]
}))
fwrite(TP, file.path(out_dir, "top_pairs.txt"), sep = "\t")
## ---------------- independent confirmation: other genetic sources not used for the class (e.g. UKB when the layer is FinnGen)
OTH <- setdiff(gens, c(GEN, "replicated"))
if (length(OTH) && GEN != "replicated") for (o in OTH) {
  Do <- D[get(paste0("t_", o)) == TRUE]
  if (!nrow(Do)) next
  Do[, `:=`(conf = get(paste0("e_", o)), rgo = get(paste0("rg_", o)))]
  Co <- Do[, .(
    testable_in_other = .N, confirmed = sum(conf), share = round(mean(conf), 3),
    median_rg_other = round(median(rgo, na.rm = TRUE), 2)
  ), by = class][order(-testable_in_other)]
  log_cat(
    "\n################ independent confirmation in %s (positive, same q threshold) of the pairs of each class defined with %s ################\n",
    o, GEN
  )
  log_print(Co)
  fwrite(Co, file.path(out_dir, paste0("confirmation_", o, ".txt")), sep = "\t")
}
log_cat("\n################ top pairs (by genetic correlation z; unexplained replicated by number of cohorts) ################\n")
for (cl in unique(TP$class)) {
  log_cat("\n%s\n", cl)
  log_print(TP[class == cl, -1])
}
fwrite(
  D[, .(a, b, combo, n_cohorts, epi, mol, mol_n, gen, rg, rg_se, class, other_layers,
    art_ab = if ("art_ab" %in% names(D)) art_ab else NA, age_a = if (HAS_AGE) age_a else NA,
    age_b = if (HAS_AGE) age_b else NA
  )],
  file.path(out_dir, "classes.txt"),
  sep = "\t"
)

#### Figure ####
pal <- c("replicated" = "#8FB8DE", "single cohort" = "#F4A582", "not comorbid" = "#BFBFBF")
wil <- function(x, n, z = 1.96) {
  ph <- x / n
  d <- 1 + z^2 / n
  c(
    (ph + z^2 / (2 * n) - z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2))) / d,
    (ph + z^2 / (2 * n) + z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2))) / d
  )
}
T1[, `:=`(lo = wil(genetic, pairs)[1:.N], hi = wil(genetic, pairs)[(.N + 1):(2 * .N)])]
T1[, epi := factor(epi, c("replicated", "single cohort", "not comorbid"))]
th <- theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
p1 <- ggplot(T1, aes(HDML, share_genetic, fill = epi)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.2, linewidth = 0.3) +
  geom_text(aes(y = hi, label = paste0("n=", pairs)),
    position = position_dodge(0.8), vjust = -0.4,
    size = 2
  ) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    x = NULL, y = "Pairs with positive genetic correlation",
    title = "a  Genetic support by replication and HDML edge",
    subtitle = paste0("Genetic layer: ", GEN, "; 95% Wilson intervals")
  ) +
  th +
  theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey92"))
CL <- c("Full support", "Missing biology", "Shared biology, not comorbid", "Unexplained replicated")
cpal <- c(
  "Full support" = "#8FB8DE", "Missing biology" = "#B2DF8A",
  "Shared biology, not comorbid" = "#F4A582", "Unexplained replicated" = "#C2A5CF"
)
Dc <- D[class %in% CL]
Dc[, class := factor(class, rev(CL))]
Lg <- rbindlist(list(
  if (HAS_ATE) Dc[
    is.finite(at_exp),
    .(class, v = log10(at_exp + 1), m = "Expected co-occurring\npatients in Austria (log10)")
  ],
  if (HAS_ART) Dc[
    lit_ok == TRUE & is.finite(art_ab),
    .(class, v = log10(art_ab + 1), m = "Co-mentioning articles\n(log10 + 1)")
  ],
  if (HAS_AGE) Dc[
    is.finite(age_gap),
    .(class, v = age_gap, m = "Difference in typical age\nat diagnosis (years)")
  ]
))
pl <- list(p1)
if (nrow(Lg)) {
  p2 <- ggplot(Lg, aes(class, v, fill = class)) +
    geom_boxplot(outlier.size = 0.2, width = 0.6, linewidth = 0.3) +
    coord_flip() +
    facet_wrap(~m, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = cpal, guide = "none") +
    labs(x = NULL, y = NULL, title = "b  Power, study intensity and age by discordance class") +
    th +
    theme(strip.background = element_blank(), strip.text = element_text(size = 6.5))
  pl[[2]] <- p2
}
pdf(file.path(out_dir, "discordance.pdf"),
  width = 7.2,
  height = if (length(pl) > 1 && requireNamespace("gridExtra", quietly = TRUE)) 6.2 else 3.8
)
if (length(pl) > 1 && requireNamespace("gridExtra", quietly = TRUE)) gridExtra::grid.arrange(
  grobs = pl,
  ncol = 1, heights = c(1.1, 1)
) else for (p in pl) print(p)
invisible(dev.off())
log_cat("\nOutputs in %s/ (classes.txt, summary.txt, top_pairs.txt, discordance.pdf)\n", out_dir)
