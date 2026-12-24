## Multiplex of the eight layers and random walk with restart from every disease (RWRtoolkit,
## https://github.com/dkainer/RWRtoolkit).
##
## Usage: Rscript 01_random_walk.R <chembl|chemblall|ctd>
## The argument picks the source of the drugs layer; the other seven layers are the same.
## Input : Networks/Intralayer/<layer>.txt
## Output: MultiplexAnalysis/layer_list_<drugs>.tsv
##         MultiplexAnalysis/Multiplex_<drugs>_diffusion_profile_matrix.Rdata

library(data.table)
library(RWRtoolkit)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !args[1] %in% c("chembl", "chemblall", "ctd")) {
  stop("Usage: Rscript 01_random_walk.R <chembl|chemblall|ctd>")
}
drugs <- args[1]
matrix_name <- c(chembl = "ChEMBL", chemblall = "ChEMBLall", ctd = "CTD")[[drugs]]

## layer files; the name of each layer is the file name up to the first "_" ##
layer_files <- c(
  "symptom_2025", "transcriptome", paste0("drugs_", drugs), "gene",
  "metabolome", "methylome", "microbiome", "miRNA"
)
layer_names <- sub("_.+", "", layer_files)

seed_dir <- paste0("MultiplexAnalysis/MultiplexICD10s_", drugs, "/")
rwr_dir <- paste0("MultiplexAnalysis/DifProf_", drugs, "/")
for (d in c("MultiplexAnalysis/Networks", "MultiplexAnalysis/Objects", seed_dir, rwr_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

#### Prepare the layers: two columns, without the rows of the unconnected diseases ####
network_files <- paste0("MultiplexAnalysis/Networks/", layer_files, ".txt")
diseases <- c()
for (a in seq_along(layer_files)) {
  net <- fread(paste0("Networks/Intralayer/", layer_files[a], ".txt"), sep = "\t", header = FALSE)
  net <- net[!is.na(net[[2]]), 1:2]
  colnames(net) <- c("node1", "node2")
  fwrite(net, network_files[a], sep = "\t")
  diseases <- unique(c(diseases, net$node1, net$node2))
}
layer_list <- paste0("MultiplexAnalysis/layer_list_", drugs, ".tsv")
write.table(cbind(network_files, layer_names), layer_list,
  quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE
)

#### Build the multiplex ####
multiplex <- paste0("MultiplexAnalysis/Objects/multiplex_", drugs, ".Rdata")
RWR_make_multiplex(flist = layer_list, delta = 0.5, output = multiplex)

#### Random walk with restart, one seed disease at a time ####
for (icd in diseases) {
  seed_file <- paste0(seed_dir, icd, ".tsv")
  write.table(t(c(paste0("run_", icd), icd)), seed_file,
    quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE
  )
  RWR_LOE(
    data = multiplex, seed_geneset = seed_file,
    tau = rep(1, length(layer_files)), outdir = rwr_dir
  )
}

#### Put the diffusion profiles together: one column per seed disease ####
files <- list.files(rwr_dir)
icds <- gsub("_default.+", "", gsub("RWR-LOE_run_", "", files))
matriz <- matrix(NA, nrow = length(icds), ncol = length(icds), dimnames = list(icds, icds))
for (a in seq_along(files)) {
  profile <- fread(paste0(rwr_dir, files[a]), sep = "\t")
  profile <- profile[profile$NodeNames %in% icds, ]
  matriz[profile$NodeNames, a] <- as.numeric(profile$Score)
}
save(matriz, file = paste0("MultiplexAnalysis/Multiplex_", matrix_name, "_diffusion_profile_matrix.Rdata"))
