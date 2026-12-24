## Modules of the genes shared by replicated comorbidities (runs on the output of the previous step).
##
## A. The group comparison after removing pairs that are related by coding.
## B. Reactome enrichment and protein-interaction modules of the comorbidity genes.
## C. Interactions between the genes the two diseases do not share, against degree-matched random sets.
##
## Usage: Rscript 09_gene_modules.R [res_dir] [ppi] [gmt] [n_null=500] [n_per_group=1500]
## Output: A_group_comparison_filtered.txt, B_modules.txt, B_module_pairs.txt, C_ppi_groups.txt, ...

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(igraph)
})
options(width = 230, datatable.print.nrows = 200, datatable.print.class = FALSE, datatable.optimize = 1L)
args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "MultiplexAnalysis/RobustComorbidity/"
if (!grepl("/$", res_dir)) res_dir <- paste0(res_dir, "/")
ppi_f <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "ppi_biogrid_human.tsv"
gmt_f <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "ReactomePathways.gmt"
n_null <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 500L
n_grp <- if (length(args) >= 5 && nzchar(args[5])) as.integer(args[5]) else 1500L
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
NAMES_F <- Sys.getenv("HDML_NAMES", "DiseaseName_ICD10_dictionary.txt")
QCUT <- as.numeric(Sys.getenv("HDML_Q", "0.05"))
report <- paste0(res_dir, "cases_report.txt")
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
set.seed(20261207)
t0 <- Sys.time()

EV <- fread(paste0(res_dir, "pair_evidence.txt"))
VT <- fread(paste0(res_dir, "variable_enrichment.txt"))
g0 <- fread(paste0(DATA, "ICD10_gene.txt"))
GA <- unique(data.table(
  dis = toupper(as.character(g0[[1]])),
  g = toupper(trimws(as.character(g0[[2]])))
))[!is.na(g) & g != ""]
U <- sort(unique(c(EV$a, EV$b)))
GA <- GA[dis %in% U]
GS <- split(GA$g, GA$dis)
gsize <- function(d) {
  s <- lengths(GS[d])
  s[is.na(s)] <- 0L
  as.integer(s)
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
nm_of <- function(x) if (is.null(nmap)) rep("", length(x)) else unname(nmap[x])
log_cat(
  "%d diseases, %d pairs; groups: %s\n", length(U), nrow(EV),
  paste(sprintf("%s=%d", names(table(EV$group)), table(EV$group)), collapse = ", ")
)

#### A. group comparison after removing coding-related pairs ####
let <- function(x) substr(x, 1, 1)
tens <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
EV[, `:=`(
  same_block = let(a) == let(b) & tens(a) == tens(b), sign_code = let(a) == "R" | let(b) == "R",
  same_letter = let(a) == let(b)
)]
EV[, `:=`(sA = gsize(a), sB = gsize(b))]
FILT <- list(
  "all pairs" = rep(TRUE, nrow(EV)), "no same block" = !EV$same_block,
  "no same block, no R codes" = !EV$same_block & !EV$sign_code,
  "different letter only" = !EV$same_letter & !EV$sign_code
)
log_cat(
  "\n################ A. shared genes above the curveball (q <= %.2f), after removing pairs related by coding ################\n",
  QCUT
)
AG <- list()
for (fn in names(FILT)) {
  d <- EV[
    FILT[[fn]] & !is.na(shared_gene_q),
    .(
      sup = as.integer(shared_gene_supported),
      g = factor(group, c("neither", "Catalonia only", "Denmark only", "replicated")), la = log1p(sA),
      lb = log1p(sB)
    )
  ]
  sh <- d[, .(n = .N, n_supported = sum(sup)), by = g][, share := n_supported / n][order(g)]
  log_cat("\n#### %s\n", fn)
  log_print(sig(sh))
  orx <- function(ref, term) {
    dd <- copy(d)
    dd[, g := relevel(g, ref)]
    f <- tryCatch(glm(sup ~ g + la + lb, data = dd, family = binomial()), error = function(e) NULL)
    if (is.null(f)) return(rep(NA, 4))
    s <- summary(f)$coefficients
    if (!term %in% rownames(s)) return(rep(NA, 4))
    c(exp(s[term, 1] + c(0, -1.96, 1.96) * s[term, 2]), s[term, 4])
  }
  for (cc in list(
    c("neither", "replicated"), c("neither", "Catalonia only"), c("neither", "Denmark only"),
    c("Catalonia only", "replicated"), c("Denmark only", "replicated")
  )) {
    o <- orx(cc[1], paste0("g", cc[2]))
    AG[[length(AG) + 1]] <- data.table(
      filter = fn, comparison = paste(cc[2], "vs", cc[1]), OR_adj = o[1],
      lo = o[2], hi = o[3], p = o[4]
    )
  }
}
AG <- rbindlist(AG)
fwrite(AG, paste0(res_dir, "A_group_comparison_filtered.txt"), sep = "\t")
log_cat("\n")
log_print(sig(AG))

#### B. comorbidity genes: pathways and PPI modules ####
CG <- VT[layer == "gene" & group == "replicated" & q <= QCUT]$variable
CGc <- VT[layer == "gene" & group == "Catalonia only" & q <= QCUT]$variable
CGd <- VT[layer == "gene" & group == "Denmark only" & q <= QCUT]$variable
BG <- VT[layer == "gene" & group == "replicated" & n_diseases >= 2]$variable
log_cat(
  "\n################ B. comorbidity genes: %d (replicated), %d (Catalonia only), %d (Denmark only); overlap replicated-Catalonia only: %d; background %d genes in >= 2 diseases ################\n",
  length(CG), length(CGc), length(CGd), length(intersect(CG, CGc)), length(BG)
)
PW <- NULL
if (file.exists(gmt_f)) {
  ln <- strsplit(readLines(gmt_f), "\t")
  PW <- rbindlist(lapply(ln, function(x) if (length(x) > 2) data.table(g = toupper(x[-(1:2)]), pw = x[1])))
  PW <- unique(PW[g %in% BG])
  keep <- PW[, .N, by = pw][N >= 5 & N <= 500]$pw
  PW <- PW[pw %in% keep]
} else log_cat("GMT %s not found: pathways skipped\n", gmt_f)
enrich <- function(genes, label) {
  if (is.null(PW) || !length(genes)) return(NULL)
  bgn <- length(unique(PW$g))
  hit <- intersect(genes, unique(PW$g))
  r <- PW[, .(n_pw = .N, k = sum(g %in% hit), genes = paste(sort(intersect(g, hit)), collapse = ",")),
    by = pw
  ]
  r[, p := phyper(k - 1, n_pw, bgn - n_pw, length(hit), lower.tail = FALSE)][
    ,
    `:=`(q = p.adjust(p, "BH"), set = label, fold = (k / length(hit)) / (n_pw / bgn))
  ]
  r[k >= 2][order(p)]
}
EP <- rbind(enrich(CG, "replicated"), enrich(CGc, "Catalonia only"))
if (!is.null(EP)) {
  fwrite(EP, paste0(res_dir, "B_pathways_comorbidity_genes.txt"), sep = "\t")
  log_cat("\ntop pathways of the replicated comorbidity genes:\n")
  log_print(sig(EP[set == "replicated"][
    1:min(25, .N),
    .(pw, n_pw, k, fold, q, genes = substr(genes, 1, 90))
  ]))
  log_cat("\ntop pathways of the Catalonia-only comorbidity genes (contrast):\n")
  log_print(sig(EP[set == "Catalonia only"][
    1:min(10, .N),
    .(pw, n_pw, k, fold, q, genes = substr(genes, 1, 90))
  ]))
}

pp <- NULL
if (file.exists(ppi_f)) {
  pp <- fread(ppi_f, header = "auto")[, 1:2]
  colnames(pp) <- c("a", "b")
  pp[, `:=`(a = toupper(as.character(a)), b = toupper(as.character(b)))]
  pp <- unique(pp[a != b])
} else log_cat("PPI %s not found: modules and C skipped\n", ppi_f)
if (!is.null(pp) && length(CG)) {
  sub <- pp[a %in% CG & b %in% CG]
  gr <- graph_from_data_frame(sub, directed = FALSE, vertices = data.frame(name = CG))
  gr <- simplify(gr)
  cl <- cluster_louvain(gr)
  mem <- membership(cl)
  MOD <- data.table(gene = names(mem), module = as.integer(mem))
  big <- MOD[, .N, by = module][N >= 3]$module
  MOD[!module %in% big, module := 0L] # 0 = singletons / tiny components
  log_cat(
    "\nPPI subnetwork of the comorbidity genes: %d edges; %d modules with >= 3 genes; %d genes outside them\n",
    ecount(gr), length(big), MOD[module == 0, .N]
  )
  ## replicated pairs and the comorbidity genes they share
  R <- EV[group == "replicated"]
  R[, shared_cg := mapply(function(x, y) paste(sort(intersect(intersect(GS[[x]], GS[[y]]), CG)),
    collapse = ","
  ), a, b)]
  MP <- R[nzchar(shared_cg), .(a, b, same_block, sign_code, shared_gene_obs, shared_gene_exp, shared_gene_q,
    gene = strsplit(shared_cg, ",")
  )][, .(gene = unlist(gene)),
    by = .(a, b, same_block, sign_code, shared_gene_obs, shared_gene_exp, shared_gene_q)
  ]
  MP <- merge(MP, MOD, by = "gene")
  MODS <- MOD[, .(n_genes = .N, genes = paste(sort(gene), collapse = ",")), by = module][order(module)]
  MODS <- merge(MODS, MP[!(same_block | sign_code), .(n_pairs_clean = uniqueN(paste(a, b))), by = module],
    by = "module", all.x = TRUE
  )
  if (!is.null(PW)) MODS[, top_pathways := sapply(module, function(m) {
    e <- enrich(MOD[module == m]$gene, "m")
    if (is.null(e) || !nrow(e)) "" else paste(e[q <= 0.05][1:min(3, .N)]$pw, collapse = " | ")
  })]
  fwrite(MODS, paste0(res_dir, "B_modules.txt"), sep = "\t")
  log_print(sig(MODS[, .(module, n_genes, n_pairs_clean,
    genes = substr(genes, 1, 80),
    top_pathways = if ("top_pathways" %in% names(MODS)) substr(top_pathways, 1, 90) else ""
  )]))
  MPP <- MP[, .(module_genes = paste(sort(unique(gene)), collapse = ","), n_module_genes = uniqueN(gene)),
    by = .(module, a, b, same_block, sign_code, shared_gene_obs, shared_gene_exp, shared_gene_q)
  ]
  MPP[, `:=`(name_a = nm_of(a), name_b = nm_of(b))]
  setorder(MPP, module, -n_module_genes)
  fwrite(MPP, paste0(res_dir, "B_module_pairs.txt"), sep = "\t")
  log_cat("\nreplicated pairs (not same block, no R code) sharing >= 2 genes of a module, top 6 per module:\n")
  log_print(MPP[!(same_block | sign_code) & n_module_genes >= 2 & module > 0, head(.SD, 6), by = module][
    ,
    .(module, a,
      name_a = substr(name_a, 1, 28), b, name_b = substr(name_b, 1, 28), n_module_genes,
      module_genes = substr(module_genes, 1, 70)
    )
  ])
}

#### C. PPI links between A-only and B-only genes vs degree-matched random sets ####
if (!is.null(pp)) {
  pg <- sort(unique(c(pp$a, pp$b)))
  M <- sparseMatrix(
    i = c(match(pp$a, pg), match(pp$b, pg)), j = c(match(pp$b, pg), match(pp$a, pg)), x = 1,
    dims = rep(length(pg), 2)
  )
  M@x[] <- 1
  deg <- as.integer(rowSums(M))
  qb <- unique(quantile(deg, seq(0, 1, length.out = 21)))
  bin <- cut(deg, qb, include.lowest = TRUE, labels = FALSE)
  MEMB <- split(seq_along(pg), bin)
  ppi_test <- function(x, y) {
    A <- match(setdiff(GS[[x]], GS[[y]]), pg)
    B <- match(setdiff(GS[[y]], GS[[x]]), pg)
    A <- A[!is.na(A)]
    B <- B[!is.na(B)]
    if (!length(A) || !length(B)) return(c(
      nA = length(A), nB = length(B), obs = NA, exp = NA, z = NA,
      p = NA
    ))
    nbA <- as.numeric(M[, A, drop = FALSE] %*% rep(1, length(A))) # links of every PPI gene to A-only genes
    obs <- sum(nbA[B])
    nul <- numeric(n_null)
    tb <- table(bin[B])
    for (bb in names(tb)) {
      k <- tb[[bb]]
      s <- matrix(sample(MEMB[[bb]], k * n_null, replace = TRUE), nrow = k)
      nul <- nul + colSums(matrix(nbA[s], nrow = k))
    }
    c(
      nA = length(A), nB = length(B), obs = obs, exp = mean(nul), z = (obs - mean(nul)) / sd(nul),
      p = (1 + sum(nul >= obs)) / (1 + n_null)
    )
  }
  log_cat(
    "\n################ C. PPI links A-only -> B-only genes vs degree-matched random sets (%d samples) ################\n",
    n_null
  )
  ## C1. group samples
  S <- EV[!is.na(shared_gene_q) & !same_block & !sign_code][, .SD[sample(.N, min(.N, n_grp))], by = group]
  PT <- t(mapply(ppi_test, S$a, S$b))
  S <- cbind(S[, .(a, b, group)], as.data.table(PT))
  S <- S[!is.na(z)]
  S[, `:=`(sA = gsize(a), sB = gsize(b))]
  fwrite(S, paste0(res_dir, "C_ppi_groups.txt"), sep = "\t")
  log_print(sig(S[, .(n = .N, mean_z = mean(z), median_z = median(z), share_p05 = mean(p <= 0.05)),
    by = group
  ][order(group)]))
  f <- lm(z ~ factor(group, c("neither", "Catalonia only", "Denmark only", "replicated")) + log1p(sA) +
    log1p(sB), data = S)
  log_cat("difference in z vs 'neither', adjusted for annotation size:\n")
  log_print(signif(summary(f)$coefficients[2:4, ], 3))
  ## C2. candidates: replicated pairs with supported shared genes, not same block, no R code
  CAND <- EV[group == "replicated" & !same_block & !sign_code & shared_gene_supported == TRUE]
  if (nrow(CAND)) {
    PT <- t(mapply(ppi_test, CAND$a, CAND$b))
    CAND <- cbind(CAND[, .(a, b, shared_gene_obs, shared_gene_exp, shared_gene_q)], as.data.table(PT))
    setnames(CAND, c("obs", "exp", "z", "p"), c("ppi_obs", "ppi_exp", "ppi_z", "ppi_p"))
    CAND[, `:=`(name_a = nm_of(a), name_b = nm_of(b))]
    if (exists("MPP")) CAND <- merge(CAND,
      MPP[module > 0, .(modules = paste(sprintf("M%d:%s", module, module_genes), collapse = " ; ")),
        by = .(a, b)
      ],
      by = c("a", "b"), all.x = TRUE
    )
    setorder(CAND, shared_gene_q)
    fwrite(CAND, paste0(res_dir, "C_ppi_candidates.txt"), sep = "\t")
    log_cat(
      "\ncandidate pairs (replicated, shared genes above the curveball, not same block, no R code): %d\n",
      nrow(CAND)
    )
    log_print(sig(CAND[, .(a,
      name_a = substr(name_a, 1, 26), b, name_b = substr(name_b, 1, 26),
      genes_obs = shared_gene_obs, genes_exp = shared_gene_exp, q = shared_gene_q, nA, nB, ppi_z, ppi_p
    )]))
  }
}

log_cat("\nReading guide. A: the replicated vs Catalonia-only OR should stay well above 1 after removing coding-related pairs.\n")
log_cat("B: modules group the comorbidity genes into mechanisms (pathways) and list the clean replicated pairs each module explains.\n")
log_cat("C: positive z = the non-shared genes of A and B are more connected in the PPI than degree-matched random genes (complementary to sharing).\n")
log_cat("Done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
