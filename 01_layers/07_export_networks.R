## Write the significant edges of the layers and of the links between layers as plain tables
## (HDMLN/Intralayers/ and HDMLN/Interlayers/).
##
## Usage: Rscript 07_export_networks.R Final_networks

library(data.table)
library(igraph)

args = commandArgs(trailingOnly = TRUE)

if (args[1] == "Final_networks") {
  #### Intralayers ####
  summary <- c()
  ## drug ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_drugchembl_fs_weightedjaccardindex.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- unique(c(red[[1]], red[[2]]))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/drug.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## gene ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_gene_fs_weightedjaccardindex.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/gene.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## metabolome ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_metabolome_fs_cosinesimilarities.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/metabolome.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## methylome ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_methylome_ifs_cosinesimilarities.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/methylome.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## microbiome ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_microbiome_fsd_cosinesimilarities.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/microbiome.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## mirna ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_miRNA_fs_weightedjaccardindex.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/miRNA.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## symptom ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_mksymptom_tfidf_weightedjaccardindex.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
  if (length(which(net[[3]] == 0)) > 0) {
    net <- net[-which(net[[3]] == 0), ]
  }
  if (length(which(net$fdr_down <= 0.05)) > 0) {
    net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
  }
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/symptom.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(red$fdr_down <= 0.05)), length(which(red$fdr_up <= 0.05)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))

  ## transcriptome ##
  red <- fread("Similarities/Similarities_with_fdr/ICD10_transcriptome_fc_cosinesimilarities.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseases <- c(diseases, unique(c(red[[1]], red[[2]])))
  net <- red[which(red$fdr <= 0.05)]
  net <- net[, 1:3]
  colnames(net) <- c("icd10_1", "icd10_2", "weight")
  write.table(net, "HDMLN/Intralayers/transcriptome.txt", quote = F, sep = "\t", row.names = F)
  summary <- rbind(summary, c(
    length(which(net$weight < 0)), length(which(net$weight > 0)),
    length(unique(c(red[[1]], red[[2]]))), length(red[[1]])
  ))
  ## add row and column names
  colnames(summary) <- c("negative", "positive", "diseases", "interactions")
  rownames(summary) <- c(
    "drug", "gene", "metabolome", "methylome", "microbiome", "mirna", "symptom",
    "transcriptome"
  )
  ## get index for row names
  indfila <- dim(summary)[1] + 1

  #### Interlayers ####
  ficheros <- list.files("Similarities/Similarities_Interlayer_with_fdr/")
  nombres <- c()
  for (a in 1:length(ficheros)) {
    red <- fread(paste("Similarities/Similarities_Interlayer_with_fdr/", ficheros[a], sep = ""),
      quote = F,
      sep = "\t"
    )
    net <- red[unique(c(which(red$fdr_down <= 0.05), which(red$fdr_up <= 0.05)))]
    if (length(which(net[[3]] == 0)) > 0) {
      net <- net[-which(net[[3]] == 0), ]
    }
    if (length(which(net$fdr_down <= 0.05)) > 0) {
      net[which(net$fdr_down <= 0.05)][[3]] <- -1 * net[which(net$fdr_down <= 0.05)][[3]]
    }
    net <- net[, 1:3]
    colnames(net)[3] <- c("weight")
    write.table(net, paste("HDMLN/Interlayers/", gsub("_associations", "", gsub("ICD10_", "", ficheros[a])),
      sep = ""
    ), quote = F, sep = "\t", row.names = F)
    nombres <- c(nombres, paste(gsub("icd10_", "", colnames(net)[1:2]), collapse = " - "))
    summary <- rbind(summary, c(
      length(which(net$weight < 0)), length(which(net$weight > 0)),
      paste(length(unique(red[[1]])), "-", length(unique(red[[2]]))), length(red[[1]])
    ))
  }
  rownames(summary)[9:dim(summary)[1]] <- nombres
  write.table(summary, "Summaries/HDMLN_interactions.txt", quote = F, sep = "\t")
}
