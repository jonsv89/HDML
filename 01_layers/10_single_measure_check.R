## Rebuild all layers with one weight and similarity measure.
##
## Checks what happens if the measure is not chosen layer by layer. Uses the similarity files already
## computed, with the same edge rule.
##
## Usage: Rscript 10_single_measure_check.R <ml> <ifs_cosine|fs_wjaccard> [sim_dir] [layer_list]
## Output: MultiplexAnalysis/Networks_<ml>_uniform_<preset>/ and its layer list and summary

suppressPackageStartupMessages(library(data.table))
options(width = 200, datatable.print.class = FALSE)
args <- commandArgs(trailingOnly = TRUE)
ml <- args[1]
preset <- args[2]
sim_dir <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "Similarities/Similarities_with_fdr/"
if (!grepl("/$", sim_dir)) sim_dir <- paste0(sim_dir, "/")
ref_f <- if (length(args) >= 4 && nzchar(args[4])) args[4] else paste0(
  "MultiplexAnalysis/layer_list_", ml,
  ".tsv"
)
drug_in <- switch(ml,
  ctd = "drug",
  chembl = "drugchembl",
  chemblall = "drugchembl2",
  stop("ml must be ctd, chembl or chemblall")
)
SPEC <- switch(preset,
  ifs_cosine = list(
    symptom = "mksymptom_ifs_cosinesimilarities", gene = "gene_ifs_cosinesimilarities",
    miRNA = "miRNA_ifs_cosinesimilarities",
    drugs = paste0(drug_in, "_ifs_cosinesimilarities"), metabolome = "metabolome_ifs_cosinesimilarities",
    methylome = "methylome_ifs_cosinesimilarities", microbiome = "microbiome_ifsd_cosinesimilarities",
    transcriptome = "transcriptome_fc_cosinesimilarities"
  ),
  fs_wjaccard = list(
    symptom = "mksymptom_fs_weightedjaccardindex", gene = "gene_fs_weightedjaccardindex",
    miRNA = "miRNA_fs_weightedjaccardindex",
    drugs = paste0(drug_in, "_fs_weightedjaccardindex"), metabolome = "metabolome_fs_weightedjaccardindex",
    methylome = "methylome_fs_weightedjaccardindex", microbiome = "microbiome_fs_weightedjaccardindex",
    transcriptome = "transcriptome_fc_cosinesimilarities"
  ),
  stop("preset must be ifs_cosine or fs_wjaccard")
)
tag <- paste0(ml, "_uniform_", preset)
out_net <- paste0("MultiplexAnalysis/Networks_", tag, "/")
dir.create(out_net, showWarnings = FALSE, recursive = TRUE)
ref <- if (file.exists(ref_f)) fread(ref_f, header = FALSE, sep = "\t") else NULL
pk <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))

cat(sprintf("similarity files in %s: %d\n", sim_dir, length(list.files(sim_dir))))
SUM <- list()
LL <- list()
for (l in names(SPEC)) {
  f <- paste0(sim_dir, "ICD10_", SPEC[[l]], ".txt")
  if (!file.exists(f)) {
    cat(sprintf(
      "  %-13s MISSING %s -> layer left out (check the name with ls %s | grep %s)\n", l, f, sim_dir,
      sub("_.*", "", SPEC[[l]])
    ))
    next
  }
  t <- fread(f)
  nm <- tolower(names(t))
  fcol <- if ("fdr_up" %in% nm) "fdr_up" else if ("fdr" %in% nm) "fdr" else stop("no fdr column in ", f)
  w <- as.numeric(t[[3]])
  q <- as.numeric(t[[which(nm == fcol)]])
  keep <- !is.na(q) & q <= 0.05 & !is.na(w) & w > 0
  e <- data.table(
    node1 = as.character(t[[1]])[keep], node2 = as.character(t[[2]])[keep],
    weight = w[keep]
  )[node1 != node2]
  e <- unique(e[, `:=`(a = pmin(node1, node2), b = pmax(node1, node2))], by = c("a", "b"))[
    ,
    .(node1 = a, node2 = b, weight)
  ]
  of <- paste0(out_net, l, ".txt")
  fwrite(e, of, sep = "\t")
  LL[[l]] <- data.table(V1 = of, V2 = l)
  ov <- NA_real_
  n_cur <- NA_integer_
  if (!is.null(ref) && l %in% ref[[2]]) {
    cur <- fread(ref[[1]][ref[[2]] == l], header = TRUE, sep = "\t")[, 1:2, with = FALSE]
    setnames(cur, c("a", "b"))
    cur <- cur[!is.na(a) & !is.na(b) & a != b]
    k1 <- unique(pk(cur$a, cur$b))
    k2 <- pk(e$node1, e$node2)
    n_cur <- length(k1)
    ov <- length(intersect(k1, k2)) / length(union(k1, k2))
  }
  SUM[[l]] <- data.table(
    layer = l, file = basename(f), diseases = uniqueN(c(e$node1, e$node2)),
    edges_uniform = nrow(e), edges_current = n_cur, jaccard_with_current = round(ov, 3)
  )
  cat(sprintf("  %-13s %-45s %7d edges (current %s; Jaccard %.2f)\n", l, basename(f), nrow(e), n_cur, ov))
}
## keep the order of the reference list
LL <- rbindlist(LL)
if (!is.null(ref)) LL <- LL[order(match(V2, ref[[2]]))]
fwrite(LL, paste0("MultiplexAnalysis/layer_list_", tag, ".tsv"), sep = "\t", col.names = FALSE)
fwrite(rbindlist(SUM), paste0("MultiplexAnalysis/uniform_", ml, "_", preset, "_summary.txt"), sep = "\t")
cat(sprintf(
  "\nwritten: %s and MultiplexAnalysis/layer_list_%s.tsv\nnext: Rthe interlayer step_layer_recovery.R %s <dk>,<cat> layers 30\n",
  out_net, tag, tag
))
