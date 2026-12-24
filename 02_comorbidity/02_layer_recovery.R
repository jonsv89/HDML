## Which comorbidities does each layer recover, and which only that layer?
##
## For the comorbid pairs of Denmark, Catalonia and both: pairwise unique recovery between layers,
## shared and exclusive pairs, ICD-10 chapter enrichment of the exclusive pairs and, with
## HDML_NULL > 0, the comparison with degree-preserving rewired copies of each layer.
##
## Usage: Rscript 02_layer_recovery.R <ml> <dk_file>,<cat_file> [layers|pair_evidence.txt] [min_pairs_chapter=30]
## Options: HDML_NULL (rewired copies; 10000 in the paper), HDML_CLEAN=1 (drop pairs in the same
##          ICD-10 block and symptom codes), HDML_CORES, HDML_OMICS, HDML_OUT_TAG
## Output: MultiplexAnalysis/LayerComplementarity_<ml>[_<tag>]/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
options(width = 220, datatable.print.class = FALSE, datatable.optimize = 1L)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
files <- strsplit(args[2], ",")[[1]]
src <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "layers"
min_ch <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 30L
DATA <- Sys.getenv("HDML_OMICS", "WorkFiles/ICD10_Omics/")
if (!grepl("/$", DATA)) DATA <- paste0(DATA, "/")
OUT_TAG <- Sys.getenv("HDML_OUT_TAG", "")
out_dir <- paste0(
  "MultiplexAnalysis/LayerComplementarity_", if (src == "layers") ml else "curveball",
  if (Sys.getenv("HDML_CLEAN", "0") == "1") "_clean" else "", if (nzchar(OUT_TAG)) paste0("_", OUT_TAG),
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

#### Comorbidity networks (edge lists; raw RR tables filtered as in the other comorbidity scripts) ####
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
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))

#### Recovery and testability per layer ####
if (src == "layers") {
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
    ) # ml can carry a suffix, e.g. chembl_uniform_ifs_cosine
    if (l %in% names(m)) paste0(DATA, m[[l]]) else ""
  }
  EDG <- list()
  NODES <- list()
  ETAB <- list()
  for (i in seq_along(layers)) {
    l <- layers[i]
    e <- fread(lt[[1]][i], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
    colnames(e) <- c("a", "b")
    e <- e[!is.na(a) & !is.na(b) & a != "" & b != ""][, `:=`(a = toupper(a), b = toupper(b))][a != b]
    EDG[[l]] <- unique(pk(e$a, e$b))
    ETAB[[l]] <- unique(data.table(a = pmin(e$a, e$b), b = pmax(e$a, e$b)))
    f <- ann_file(l)
    nd <- unique(c(e$a, e$b))
    if (nzchar(f) && file.exists(f)) {
      t <- fread(f)
      nmz <- tolower(names(t))
      keep <- if ("occurrence" %in% nmz) as.numeric(t[[which(nmz == "occurrence")]]) > 0 else rep(
        TRUE,
        nrow(t)
      )
      nd <- unique(c(nd, toupper(as.character(t[[1]])[keep])))
    }
    NODES[[l]] <- nd
  }
  log_cat("recovery = edges of the HDML layers (%s); testable = both diseases annotated in the layer\n", ml)
} else {
  EV <- fread(src)
  layers <- sub("^shared_(.*)_supported$", "\\1", grep("^shared_.*_supported$", names(EV), value = TRUE))
  EV[, key := pk(a, b)]
  EDG <- lapply(layers, function(l) EV$key[EV[[paste0("shared_", l, "_supported")]] %in% TRUE])
  TST <- lapply(layers, function(l) EV$key[!is.na(EV[[paste0("shared_", l, "_q")]])])
  names(EDG) <- names(TST) <- layers
  log_cat(
    "recovery = pairs supported above the curveball in %s (the curveball script); testable = pair evaluated in that layer\n",
    src
  )
}
log_cat("layers: %s\n", paste(sprintf("%s (%d edges)", layers, lengths(EDG)), collapse = ", "))

#### ICD-10 chapters (letter with the D and H splits) ####
chap <- function(x) {
  l <- substr(x, 1, 1)
  n <- suppressWarnings(as.integer(substr(x, 2, 3)))
  fifelse(
    l %in% c("A", "B"), "I infect",
    fifelse(l == "C" | (l == "D" & !is.na(n) & n <= 48), "II neopl", fifelse(
      l == "D", "III blood",
      fifelse(l == "E", "IV endoc", fifelse(l == "F", "V mental", fifelse(l == "G", "VI nerv", fifelse(
        l == "H" & !is.na(n) & n <= 59, "VII eye",
        fifelse(
          l == "H", "VIII ear",
          fifelse(l == "I", "IX circ", fifelse(l == "J", "X resp", fifelse(l == "K", "XI digest", fifelse(
            l == "L", "XII skin",
            fifelse(
              l == "M", "XIII musc",
              fifelse(
                l == "N", "XIV genit",
                fifelse(l == "O", "XV preg", fifelse(l == "P", "XVI perin", fifelse(
                  l == "Q", "XVII congen",
                  fifelse(
                    l == "R", "XVIII sympt",
                    fifelse(
                      l %in% c("S", "T"), "XIX injury",
                      fifelse(
                        l %in% c("V", "W", "X", "Y"), "XX extern",
                        fifelse(l == "Z", "XXI factors", "XXII special")
                      )
                    )
                  )
                )))
              )
            )
          ))))
        )
      ))))
    ))
  )
}
chpair <- function(key) {
  s <- tstrsplit(key, " ")
  c1 <- chap(s[[1]])
  c2 <- chap(s[[2]])
  ifelse(c1 <= c2, paste(c1, "-", c2), paste(c2, "-", c1))
}
roman_order <- function(x) x # keep alphabetical order of the labels

#### Analysis per comorbidity set ####
SETS <- list()
for (nm in names(EPI)) SETS[[nm]] <- unique(pk(EPI[[nm]]$a, EPI[[nm]]$b))
if (length(EPI) == 2) {
  U2 <- intersect(EPI[[1]]$universe, EPI[[2]]$universe)
  r <- intersect(SETS[[1]], SETS[[2]])
  s <- tstrsplit(r, " ")
  SETS[["Replicated"]] <- r[s[[1]] %in% U2 & s[[2]] %in% U2]
  ## cohort-specific comorbidities on the same universe (diseases present in both networks): the contrast for "robust vs cohort-specific"
  inU <- function(k) {
    s <- tstrsplit(k, " ")
    k[s[[1]] %in% U2 & s[[2]] %in% U2]
  }
  SETS[["Denmark only"]] <- setdiff(inU(SETS[[1]]), SETS[[2]])
  SETS[["Catalonia only"]] <- setdiff(inU(SETS[[2]]), SETS[[1]])
}
pdf(paste0(out_dir, "plots_complementarity.pdf"), width = 11, height = 8.5)
show_plot <- function(p, file = NULL, w = 9, h = 7) tryCatch(
  {
    print(p)
    if (!is.null(file)) ggsave(file, p, width = w, height = h, device = "pdf")
  },
  error = function(e) log_cat(
    "  [plot skipped: %s] (tables are still written; update ggplot2/S7 if this repeats)\n",
    conditionMessage(e)
  )
)
# 1 = drop pairs in the same ICD-10 block (same letter and tens) and pairs with an R code
CLEAN <- Sys.getenv("HDML_CLEAN", "0") == "1"
if (CLEAN) log_cat("HDML_CLEAN=1: pairs in the same ICD-10 block and pairs with a symptom/sign code (R) removed\n")
SETINFO <- list()
NAMES_F <- Sys.getenv("HDML_NAMES", "DiseaseName_ICD10_dictionary.txt")
for (nm in names(SETS)) {
  C <- SETS[[nm]]
  s <- tstrsplit(C, " ")
  if (CLEAN) {
    tn <- function(x) suppressWarnings(as.integer(substr(x, 2, 3)) %/% 10)
    l1 <- substr(s[[1]], 1, 1)
    l2 <- substr(s[[2]], 1, 1)
    ok <- !(l1 == l2 & tn(s[[1]]) == tn(s[[2]])) & l1 != "R" & l2 != "R"
    C <- C[ok]
    s <- tstrsplit(C, " ")
  }
  A_ <- s[[1]]
  B_ <- s[[2]]
  if (length(C) < 2) {
    log_cat("\n%s: %d comorbid pairs, skipped\n", nm, length(C))
    next
  }
  rec <- sapply(layers, function(l) C %in% EDG[[l]])
  tst <- if (src == "layers") sapply(layers, function(l) A_ %in% NODES[[l]] & B_ %in%
    NODES[[l]]) else sapply(layers, function(l) C %in% TST[[l]])
  rec <- rec & tst
  colnames(rec) <- colnames(tst) <- layers
  log_cat(
    "\n################ %s: %d comorbid pairs; recovered by >= 1 layer: %d (%.1f%%) ################\n",
    nm, length(C), sum(rowSums(rec) > 0), 100 * mean(rowSums(rec) > 0)
  )
  ## A. pairwise unique recovery
  H <- CJ(X = layers, Y = layers)[, val := mapply(function(x, y) {
    if (x == y) return(100 * sum(rec[, x]) / max(1, sum(tst[, x])))
    w <- rec[, x] & tst[, y]
    if (!sum(w)) NA_real_ else 100 * mean(!rec[w, y])
  }, X, Y)][, n := mapply(function(x, y) if (x == y) sum(tst[, x]) else sum(rec[, x] & tst[, y]), X, Y)]
  fwrite(H, paste0(out_dir, "A_unique_recovery_", gsub(" ", "_", nm), ".txt"), sep = "\t")
  ord <- layers[order(-sapply(layers, function(l) sum(rec[, l])))]
  H[, `:=`(X = factor(X, ord), Y = factor(Y, rev(ord)))]
  H[, lab := ifelse(is.na(val), "",
    ifelse(as.character(X) == as.character(Y), sprintf("%.0f%%\nrecall", val),
      sprintf("%.0f%%\n(n=%d)", val, n)
    )
  )]
  pA <- ggplot(H, aes(X, Y, fill = val)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = lab), size = 2.6) +
    scale_fill_gradient(low = "#f7fbff", high = "#08519c", na.value = "grey90", name = "%") +
    labs(
      title = sprintf("%s: what X recovers that Y does not", nm),
      subtitle = "cell = % of the comorbid pairs recovered by X (column) and testable in Y (row) that Y does NOT recover\ndiagonal = recall of X among its testable comorbid pairs",
      x = "layer X (recovers)", y = "layer Y (misses)"
    ) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
  show_plot(pA, paste0(out_dir, "A_unique_recovery_", gsub(" ", "_", nm), ".pdf"), 9, 7)
  ## B. redundancy bars
  B <- rbindlist(lapply(layers, function(l) {
    w <- rec[, l]
    if (!sum(w)) return(NULL)
    oth_rec <- rowSums(rec[w, setdiff(layers, l), drop = FALSE]) > 0
    oth_tst <- rowSums(tst[w, setdiff(layers, l), drop = FALSE]) > 0
    data.table(
      layer = l, class = c(
        "shared with another layer", "exclusive (others testable)",
        "coverage only (no other layer testable)"
      ),
      n = c(sum(oth_rec), sum(!oth_rec & oth_tst), sum(!oth_rec & !oth_tst))
    )
  }))
  B[, share := n / sum(n), by = layer]
  fwrite(B, paste0(out_dir, "B_redundancy_", gsub(" ", "_", nm), ".txt"), sep = "\t")
  log_print(dcast(B, layer ~ class, value.var = "n"))
  B[, `:=`(
    layer = factor(layer, rev(ord)),
    class = factor(class, c(
      "coverage only (no other layer testable)", "exclusive (others testable)",
      "shared with another layer"
    ))
  )]
  pB <- ggplot(B, aes(n, layer, fill = class)) +
    geom_col() +
    scale_fill_manual(values = c("grey75", "#d95f02", "#1b9e77"), name = NULL) +
    labs(
      title = sprintf("%s: comorbid pairs recovered by each layer", nm), x = "comorbid pairs recovered",
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  show_plot(pB, paste0(out_dir, "B_redundancy_", gsub(" ", "_", nm), ".pdf"), 9, 5)
  ## Jaccard between recovered sets
  J <- CJ(X = layers, Y = layers)[, jac := mapply(function(x, y) {
    a <- rec[, x]
    b <- rec[, y]
    if (!sum(a | b)) NA_real_ else sum(a & b) / sum(a | b)
  }, X, Y)]
  J[, `:=`(X = factor(X, ord), Y = factor(Y, rev(ord)))]
  pJ <- ggplot(J, aes(X, Y, fill = jac)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(is.na(jac), "", sprintf("%.2f", jac))), size = 2.8) +
    scale_fill_gradient(low = "white", high = "#54278f", na.value = "grey90", name = "Jaccard") +
    labs(title = sprintf("%s: overlap of the recovered comorbid pairs", nm), x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
  show_plot(pJ)
  ## C. chapter pairs enriched among exclusive recoveries
  SETINFO[[nm]] <- list(C = C, rec = rec, tst = tst)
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
  EXL <- rbindlist(lapply(layers, function(l) {
    ex <- rec[, l] & rowSums(rec[, setdiff(layers, l), drop = FALSE]) == 0 &
      rowSums(tst[, setdiff(layers, l), drop = FALSE]) > 0
    if (!sum(ex)) return(NULL)
    data.table(layer = l, a = A_[ex], b = B_[ex], chapter_pair = chpair(C[ex]))
  }))
  if (nrow(EXL)) {
    if (!is.null(nmap)) EXL[, `:=`(name_a = nmap[a], name_b = nmap[b])]
    fwrite(EXL[order(layer, chapter_pair)], paste0(out_dir, "D_exclusive_pairs_", gsub(" ", "_", nm), ".txt"),
      sep = "\t"
    )
  }
  anyrec <- rowSums(rec) > 0
  cp <- chpair(C)
  keep_cp <- names(which(table(cp[anyrec]) >= min_ch))
  E <- rbindlist(lapply(layers, function(l) {
    ex <- rec[, l] & rowSums(rec[, setdiff(layers, l), drop = FALSE]) == 0 &
      rowSums(tst[, setdiff(layers, l), drop = FALSE]) > 0
    if (sum(ex) < 5) return(NULL)
    bg <- anyrec & !ex
    rbindlist(lapply(keep_cp, function(k) {
      a <- sum(ex & cp == k)
      b <- sum(ex & cp != k)
      c_ <- sum(bg & cp == k)
      d <- sum(bg & cp != k)
      ft <- fisher.test(matrix(c(a, b, c_, d), 2))
      data.table(
        layer = l, chapter_pair = k, n_exclusive = a, share_exclusive = a / (a + b), share_background = c_ /
          (c_ + d),
        log2OR = log2((a + 0.5) * (d + 0.5) / ((b + 0.5) * (c_ + 0.5))), p = ft$p.value
      )
    }))
  }))
  if (nrow(E)) {
    E[, q := p.adjust(p, "BH")]
    fwrite(E[order(layer, p)], paste0(out_dir, "C_chapter_enrichment_", gsub(" ", "_", nm), ".txt"),
      sep = "\t"
    )
    log_cat("chapter pairs enriched among exclusive recoveries (q <= 0.05):\n")
    log_print(E[q <= 0.05][
      order(layer, -log2OR),
      .(layer, chapter_pair, n_exclusive,
        share_exclusive = round(share_exclusive, 3),
        share_background = round(share_background, 3), log2OR = round(log2OR, 2), q = signif(q, 2)
      )
    ])
    topcp <- E[, .(m = max(abs(log2OR) * (q <= 0.05))),
      by = chapter_pair
    ][order(-m)][1:min(30, .N)]$chapter_pair
    Ep <- E[chapter_pair %in% topcp][
      ,
      star := ifelse(q <= 0.001, "***", ifelse(q <= 0.01, "**", ifelse(q <= 0.05, "*", "")))
    ]
    Ep[, log2OR_c := pmax(pmin(log2OR, 3), -3)]
    pC <- ggplot(Ep, aes(layer, chapter_pair, fill = log2OR_c)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = star), size = 3) +
      scale_fill_gradient2(
        low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
        name = "log2 OR\n(capped at 3)"
      ) +
      labs(
        title = sprintf(
          "%s: ICD-10 chapter pairs over/under-represented among the EXCLUSIVE recoveries of each layer",
          nm
        ),
        subtitle = "vs all other comorbid pairs recovered by any layer\nFisher, BH: * q<=0.05 ** q<=0.01 *** q<=0.001; no degree control",
        x = NULL, y = NULL
      ) +
      theme_minimal(base_size = 9) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
    show_plot(pC, paste0(out_dir, "C_chapter_enrichment_", gsub(" ", "_", nm), ".pdf"), 10, 9)
  }
}
#### E. degree-preserving null for the EXCLUSIVE recoveries (HDML_NULL replicates; layers mode only) ####
## For each layer X: X is rewired keeping the degree of every disease (igraph, 10 x edges swaps), the other layers stay as observed;
## exclusive(X) = comorbid pairs recovered by X and by no other layer (although testable in another). Observed vs null: does X add more
## comorbidities that no other layer captures than a random layer with the same degrees would?
NNULL <- as.integer(Sys.getenv("HDML_NULL", "0"))
if (NNULL > 0 && src == "layers") {
  suppressPackageStartupMessages({
    library(igraph)
    library(parallel)
  })
  THIN <- as.numeric(Sys.getenv("HDML_NULL_THIN", "2"))
  CORES <- as.integer(Sys.getenv("HDML_CORES", max(1, detectCores() - 1)))
  log_cat(
    "\n################ E. exclusive recoveries vs %d degree-preserving rewirings of each layer (other layers observed) ################\n",
    NNULL
  )
  log_cat(
    "Markov chain of rewirings per layer: burn-in 10 x edges swaps, then %.0f x edges swaps between samples; %d cores (HDML_CORES)\n",
    THIN, CORES
  )
  ## integer pair keys (much faster than strings)
  D <- sort(unique(c(
    unlist(lapply(ETAB, function(e) c(e$a, e$b))),
    unlist(lapply(SETINFO, function(si) unlist(tstrsplit(si$C, " "))))
  )))
  nD <- length(D)
  ik <- function(a, b) {
    i <- match(a, D)
    j <- match(b, D)
    (pmin(i, j) - 1) * nD + pmax(i, j)
  }
  SI2 <- lapply(SETINFO, function(si) {
    s2 <- tstrsplit(si$C, " ")
    list(k = ik(s2[[1]], s2[[2]]), rec = si$rec, tst = si$tst)
  })
  one_layer <- function(li) {
    l <- layers[li]
    set.seed(20261209 + li)
    g <- graph_from_data_frame(ETAB[[l]], directed = FALSE)
    ne <- ecount(g)
    vD <- match(V(g)$name, D)
    pre <- lapply(SI2, function(si) {
      o <- setdiff(layers, l)
      list(k = si$k, t = si$tst[, l], free = rowSums(si$rec[, o, drop = FALSE]) == 0 &
        rowSums(si$tst[, o, drop = FALSE]) > 0)
    })
    res <- matrix(NA_real_, NNULL, 2 * length(SI2))
    colnames(res) <- c(paste0("rec_", names(SI2)), paste0("exc_", names(SI2)))
    g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = 10 * ne)) # burn-in
    for (r in seq_len(NNULL)) {
      g <- rewire(g, with = keeping_degseq(loops = FALSE, niter = max(1, round(THIN * ne))))
      el <- as_edgelist(g, names = FALSE)
      a <- vD[el[, 1]]
      b <- vD[el[, 2]]
      keys <- (pmin(a, b) - 1) * nD + pmax(a, b)
      for (nm in names(pre)) {
        x <- pre[[nm]]
        rx <- (x$k %in% keys) & x$t
        res[r, paste0("rec_", nm)] <- sum(rx)
        res[r, paste0("exc_", nm)] <- sum(rx & x$free)
      }
    }
    res
  }
  t1 <- Sys.time()
  RES <- mclapply(seq_along(layers), one_layer, mc.cores = CORES, mc.preschedule = FALSE)
  names(RES) <- layers
  bad <- sapply(RES, function(x) inherits(x, "try-error") || is.null(x))
  if (any(bad)) stop("rewiring failed for: ", paste(layers[bad], collapse = ", "), "\n", RES[bad][[1]])
  log_cat("null done in %.1f min\n", as.numeric(difftime(Sys.time(), t1, units = "mins")))
  NL <- list()
  for (l in layers) {
    res <- RES[[l]]
    for (nm in names(SETINFO)) {
      si <- SETINFO[[nm]]
      o <- setdiff(layers, l)
      ob_rec <- sum(si$rec[, l])
      ob_exc <- sum(si$rec[, l] & rowSums(si$rec[, o, drop = FALSE]) == 0 &
        rowSums(si$tst[, o, drop = FALSE]) > 0)
      nr <- res[, paste0("rec_", nm)]
      nx <- res[, paste0("exc_", nm)]
      NL[[length(NL) + 1]] <- data.table(
        set = nm, layer = l, obs_recovered = ob_rec, null_recovered = mean(nr),
        z_recovered = (ob_rec - mean(nr)) / sd(nr),
        p_recovered = (1 + sum(nr >= ob_rec)) / (1 + NNULL), obs_exclusive = ob_exc,
        null_exclusive = mean(nx), null_lo = quantile(nx, 0.025), null_hi = quantile(nx, 0.975),
        fold_exclusive = ob_exc / mean(nx), z_exclusive = (ob_exc - mean(nx)) / sd(nx),
        p_exclusive = (1 + sum(nx >= ob_exc)) / (1 + NNULL)
      )
    }
  }
  NL <- rbindlist(NL)
  NL[, `:=`(q_recovered = p.adjust(p_recovered, "BH"), q_exclusive = p.adjust(p_exclusive, "BH"))]
  NL[, `:=`(testable = mapply(function(st, l) sum(SETINFO[[st]]$tst[, l]), set, layer))][
    ,
    `:=`(recall = obs_recovered / testable, fold_recovered = obs_recovered / null_recovered)
  ]
  fwrite(NL, paste0(out_dir, "E_exclusive_null.txt"), sep = "\t")
  ## F. robust vs cohort-specific: recovery over the degree-preserving null for replicated, Denmark-only and Catalonia-only comorbidities
  if (all(c("Replicated", "Denmark only", "Catalonia only") %in% NL$set)) {
    FG <- NL[
      set %in% c("Replicated", "Denmark only", "Catalonia only"),
      .(
        set, layer, testable, obs_recovered, null_recovered, recall, fold_recovered, z_recovered,
        q_recovered
      )
    ]
    fwrite(FG, paste0(out_dir, "F_robust_vs_specific.txt"), sep = "\t")
    log_cat("\n################ F. recovery over the rewiring null: replicated vs cohort-specific comorbidities (same universe) ################\n")
    log_print(dcast(FG, layer ~ set, value.var = "fold_recovered")[
      ,
      lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)
    ])
    FG[, `:=`(
      set = factor(set, c("Catalonia only", "Denmark only", "Replicated")),
      layer = factor(layer, FG[set == "Replicated"][order(fold_recovered)]$layer)
    )]
    pF <- ggplot(FG, aes(fold_recovered, layer, colour = set)) +
      geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
      geom_point(aes(size = obs_recovered), alpha = 0.85) +
      geom_text(aes(label = ifelse(q_recovered <= 0.05, "*", "")),
        colour = "black", nudge_y = 0.25,
        size = 4
      ) +
      scale_colour_manual(values = c(
        "Catalonia only" = "#7570b3", "Denmark only" = "#66a61e",
        "Replicated" = "#d95f02"
      ), name = NULL) +
      scale_size_area(max_size = 7, name = "pairs recovered") +
      labs(
        title = "Comorbidities recovered by each layer relative to its degree-preserving null",
        subtitle = "fold = observed / mean of the rewired layer; * BH q <= 0.05",
        x = "fold over rewired layer", y = NULL
      ) +
      theme_minimal(base_size = 11)
    show_plot(pF, paste0(out_dir, "F_robust_vs_specific.pdf"), 9, 5.5)
  }
  log_print(NL[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
  for (nm in names(SETINFO)) {
    d <- NL[set == nm]
    d[, layer := factor(layer, d[order(obs_exclusive)]$layer)]
    pE <- ggplot(d, aes(y = layer)) +
      geom_errorbar(aes(xmin = null_lo, xmax = null_hi), width = 0.3, orientation = "y", colour = "grey50") +
      geom_point(aes(x = null_exclusive, colour = "degree-preserving null (mean, 95%)"), size = 2) +
      geom_point(aes(x = obs_exclusive, colour = "observed"), size = 3) +
      geom_text(
        aes(
          x = pmax(obs_exclusive, null_hi),
          label = sprintf("  x%.1f%s", fold_exclusive, ifelse(p_exclusive <= 0.05, " *", ""))
        ),
        hjust = 0,
        size = 3
      ) +
      scale_colour_manual(
        values = c("observed" = "#d95f02", "degree-preserving null (mean, 95%)" = "grey40"),
        name = NULL
      ) +
      labs(
        title = sprintf("%s: comorbid pairs recovered ONLY by each layer, observed vs rewired layer", nm),
        x = "exclusive comorbid pairs", y = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(legend.position = "bottom")
    show_plot(pE, paste0(out_dir, "E_exclusive_null_", gsub(" ", "_", nm), ".pdf"), 9, 5)
  }
}
invisible(dev.off())
log_cat("\nOutputs in %s (plots_complementarity.pdf has every panel; one PDF per panel)\n", out_dir)
