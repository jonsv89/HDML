## Choose the weight and similarity measure of each layer and write the layer files.
##
## Every combination is compared with the Danish comorbidity network (overlap against 10,000
## degree-preserving rewired copies) and, among the significant ones, the combination with the
## highest recall x precision is kept.
##
## Usage:
##   Rscript 05_select_layers.R calculate_overlaps intra <similarity file> <Denmark|Catalonia> <all|age range>
##   Rscript 05_select_layers.R summaryze_overlaps
##   Rscript 05_select_layers.R Create_final_layers
## Output: EpidemiologyOverlap/, Results/, Networks/Intralayer/<layer>.txt

library(data.table)
library(igraph)
library(ggplot2)

args = commandArgs(trailingOnly = TRUE)

if (args[1] == "calculate_overlaps") {
  ## The function ##
  calculateoverlaps <- function(comparison, thenet, numberrandom, agerange, epinet) {
    set.seed(1)
    ## Get the icds ##
    icds2 <- unique(c(thenet[[1]], thenet[[2]]))
    if (agerange == "all") {
      if (epinet == "Denmark") {
        epidemiology2 <- fread("Epidemiology/ICD10_epidemiology_denmark.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        ## Diseases in both networks ##
        icds <- intersect(icds2, unique(c(epidemiology2$disease1, epidemiology2$disease2)))
        ## Select the comorbidities between shared diseases ##
        ind1 <- c()
        ind2 <- c()
        for (a in 1:length(icds)) {
          ind1 <- c(ind1, which(epidemiology2$disease1 == icds[a]))
          ind2 <- c(ind2, which(epidemiology2$disease2 == icds[a]))
        }
        ## Select comorbidities between shared diseases ##
        epidemiology <- epidemiology2[intersect(ind1, ind2), ]
        ## Select the co-occurrences that are significant ##
        aresignificant <- which(as.numeric(epidemiology$RR) > 1.01)
        epi <- epidemiology[aresignificant, ] ## comorbid when the relative risk is above 1.01 ##
        if (length(which(duplicated(epi[, 1:2]))) > 0) {
          epi <- epi[-which(duplicated(epi[, 1:2])), ]
        }
        ## Which are the diseases that should be included as isolated nodes in the epidemiology? ##
        nodesthatshouldbethere_epidemiology <- setdiff(icds, unique(c(epi$disease1, epi$disease2)))
      }
      if (epinet == "Catalonia") {
        epidemiology2 <- fread("Epidemiology/Catalonia/N0_5_Adjusted.txt", stringsAsFactors = F, sep = "\t")
        colnames(epidemiology2)[1:2] <- c("disease1", "disease2")
        ## Diseases in both networks ##
        icds <- intersect(icds2, unique(c(epidemiology2$disease1, epidemiology2$disease2)))
        ## Select the comorbidities between shared diseases ##
        ind1 <- c()
        ind2 <- c()
        for (a in 1:length(icds)) {
          ind1 <- c(ind1, which(epidemiology2$disease1 == icds[a]))
          ind2 <- c(ind2, which(epidemiology2$disease2 == icds[a]))
        }
        ## Select comorbidities between shared diseases ##
        epidemiology <- epidemiology2[intersect(ind1, ind2), ]
        ## Select the co-occurrences that are significant ##
        epi <- epidemiology[intersect(intersect(
          which(as.numeric(epidemiology$OR) > 1),
          which(as.numeric(epidemiology$FDR) <= 0.05)
        ), which(as.numeric(epidemiology$CasesWith) >= 100)), ]
        sortednet <- t(apply(epi[, 1:2], 1, sort))
        epi$disease1 <- sortednet[, 1]
        epi$disease2 <- sortednet[, 2]
        if (length(which(duplicated(epi[, 1:2]))) > 0) {
          epi <- epi[-which(duplicated(epi[, 1:2])), ]
        }
        ## Which are the diseases that should be included as isolated nodes in the epidemiology? ##
        nodesthatshouldbethere_epidemiology <- setdiff(icds, unique(c(epi$disease1, epi$disease2)))
      }
      ## All the interactions or just the significant?? FDR ##
      if (comparison == "transcriptome") {
        thenet <- thenet[intersect(which(as.numeric(thenet[[3]]) > 0), which(as.numeric(thenet$fdr) <= 0.05))]
      }
      if (comparison != "transcriptome") {
        thenet <- thenet[intersect(
          which(as.numeric(thenet[[3]]) > 0),
          which(as.numeric(thenet$fdr_up) <= 0.05)
        )]
      }
      thenet <- thenet[, 1:2]
      ## Select common diseases ##
      colnames(thenet) <- c("disease1", "disease2")
      ## Select the similarities between shared diseases ##
      ind1 <- c()
      ind2 <- c()
      for (a in 1:length(icds)) {
        ind1 <- c(ind1, which(thenet$disease1 == icds[a]))
        ind2 <- c(ind2, which(thenet$disease2 == icds[a]))
      }
      thenet <- thenet[intersect(ind1, ind2)]

      ## Which are the diseases that should be included as isolated nodes in the omics layer? ##
      nodesthatshouldbethere_omics <- setdiff(icds, unique(c(thenet$disease1, thenet$disease2)))
    }
    if (agerange != "all") {
      gsub(
        "N0_5_Adjusted_", "",
        gsub(".txt", "", list.files("Epidemiology/Catalonia/")[grep(
          "-",
          list.files("Epidemiology/Catalonia/")
        )])
      )
      if (epinet == "Catalonia") {
        epidemiology2 <- fread(paste("Epidemiology/Catalonia/N0_5_Adjusted_", agerange, ".txt", sep = ""),
          stringsAsFactors = F, sep = "\t"
        )
        colnames(epidemiology2)[1:2] <- c("disease1", "disease2")
        ## Diseases in both networks ##
        icds <- intersect(icds2, unique(c(epidemiology2$disease1, epidemiology2$disease2)))
        ## Select the comorbidities between shared diseases ##
        ind1 <- c()
        ind2 <- c()
        for (a in 1:length(icds)) {
          ind1 <- c(ind1, which(epidemiology2$disease1 == icds[a]))
          ind2 <- c(ind2, which(epidemiology2$disease2 == icds[a]))
        }
        ## Select comorbidities between shared diseases ##
        epidemiology <- epidemiology2[intersect(ind1, ind2), ]
        ## Select the co-occurrences that are significant ##
        epi <- epidemiology[intersect(intersect(
          which(as.numeric(epidemiology$OR) > 1),
          which(as.numeric(epidemiology$FDR) <= 0.05)
        ), which(as.numeric(epidemiology$CasesWith) >= 5)), ]
        sortednet <- t(apply(epi[, 1:2], 1, sort))
        epi$disease1 <- sortednet[, 1]
        epi$disease2 <- sortednet[, 2]
        if (length(which(duplicated(epi[, 1:2]))) > 0) {
          epi <- epi[-which(duplicated(epi[, 1:2])), ]
        }
        ## Which are the diseases that should be included as isolated nodes in the epidemiology? ##
        nodesthatshouldbethere_epidemiology <- setdiff(icds, unique(c(epi$disease1, epi$disease2)))
      }
      ## All the interactions or just the significant?? FDR ##
      if (comparison == "transcriptome") {
        thenet <- thenet[intersect(which(as.numeric(thenet[[3]]) > 0), which(as.numeric(thenet$fdr) <= 0.05))]
      }
      if (comparison != "transcriptome") {
        thenet <- thenet[intersect(
          which(as.numeric(thenet[[3]]) > 0),
          which(as.numeric(thenet$fdr_up) <= 0.05)
        )]
      }
      thenet <- thenet[, 1:2]
      ## Select common diseases ##
      colnames(thenet) <- c("disease1", "disease2")
      ## Select the similarities between shared diseases ##
      ind1 <- c()
      ind2 <- c()
      for (a in 1:length(icds)) {
        ind1 <- c(ind1, which(thenet$disease1 == icds[a]))
        ind2 <- c(ind2, which(thenet$disease2 == icds[a]))
      }
      thenet <- thenet[intersect(ind1, ind2)]

      ## Which are the diseases that should be included as isolated nodes in the omics layer? ##
      nodesthatshouldbethere_omics <- setdiff(icds, unique(c(thenet$disease1, thenet$disease2)))
    }
    ## Calculate overlaps ##
    print(paste("Calculating significance of the overlap in ", comparison, ":", sep = ""))
    ## Transform the table into an igraph object - Epidemiology ##
    if (length(nodesthatshouldbethere_epidemiology) > 0) {
      allepi <- graph_from_data_frame(epi,
        directed = FALSE,
        vertices = unique(c(epi$disease1, epi$disease2, nodesthatshouldbethere_epidemiology))
      )
    }
    if (length(nodesthatshouldbethere_epidemiology) == 0) {
      allepi <- graph_from_data_frame(epi, directed = FALSE)
    }
    ## Transform the table into an igraph object - Omics ##
    if (length(nodesthatshouldbethere_omics) > 0) {
      omics <- graph_from_data_frame(thenet,
        directed = FALSE,
        vertices = unique(c(thenet$disease1, thenet$disease2, nodesthatshouldbethere_omics))
      )
    }
    if (length(nodesthatshouldbethere_omics) == 0) {
      omics <- graph_from_data_frame(thenet, directed = FALSE)
    }
    ## Overlapping edges ##
    overlapingedges <- E(intersection(allepi, omics))
    theoverlappingedges <- as_ids(overlapingedges)
    ## Number of overlapping edges ##
    noverlapingedges <- length(overlapingedges)
    ## Random similarities ##
    roverlap <- c()
    for (b in 1:numberrandom) {
      omics2 <- rewire(omics, with = keeping_degseq(loops = FALSE, niter = ecount(omics) * 10))
      roverlap <- c(roverlap, length(E(intersection(allepi, omics2))))
      print(paste(round((b / numberrandom) * 100, 2), "%", sep = ""))
    }
    ## Obtain the pvalues of the overlap ##
    pvalue <- length(which(roverlap >= noverlapingedges)) / length(roverlap)
    resultados <- list(
      "Tabla" = c(
        comparison, length(E(omics)), length(E(allepi)), noverlapingedges, pvalue, mean(roverlap),
        length(V(omics)), length(V(allepi)), length(V(graph.intersection(omics, allepi))),
        paste(sort(components(omics)$csize, decreasing = T), collapse = "-"),
        paste(sort(components(allepi)$csize, decreasing = T), collapse = "-"),
        paste(sort(components(graph.intersection(omics, allepi))$csize, decreasing = T), collapse = "-")
      ),
      "omics" = E(omics), "epidemiology" = E(allepi), "overlapping" = theoverlappingedges
    )
    return(resultados)
  }

  ## Calculate the overlaps ##
  if (args[2] == "intra") {
    thecomparison <- gsub("_.+", "", gsub(".+ICD10_", "", args[3]))
    thenet <- fread(args[3], stringsAsFactors = F, sep = "\t")
    if (args[4] == "Denmark") {
      resultados <- calculateoverlaps(thecomparison, thenet, 10000, args[5], args[4])
      save(resultados, file = paste("EpidemiologyOverlap/", gsub(".txt", "", gsub(".+ICD10_", "", args[3])),
        "_all_Denmark.RData",
        sep = ""
      ))
    }
    if (args[4] == "Catalonia") {
      resultados <- calculateoverlaps(thecomparison, thenet, 10000, args[5], args[4])
      save(resultados, file = paste("EpidemiologyOverlap/", gsub(".txt", "", gsub(".+ICD10_", "", args[3])),
        "_", args[5], "_Catalonia.RData",
        sep = ""
      ))
    }
  }
  if (args[2] == "inter") {
    thecomparison <- gsub("_associations.+", "", gsub(".+ICD10_", "", args[3]))
    thenet <- fread(args[3], stringsAsFactors = F, sep = "\t")
    colnames(thenet)[1:2] <- c("disease1", "disease2")
    sortednet <- t(apply(thenet[, 1:2], 1, sort))
    thenet$disease1 <- sortednet[, 1]
    thenet$disease2 <- sortednet[, 2]

    if (args[4] == "Denmark") {
      resultados <- calculateoverlaps(thecomparison, thenet, 10000, args[5], args[4])
      save(resultados, file = paste("EpidemiologyOverlap/", thecomparison, "_all_Denmark.RData", sep = ""))
    }
    if (args[4] == "Catalonia") {
      resultados <- calculateoverlaps(thecomparison, thenet, 10000, args[5], args[4])
      save(resultados, file = paste("EpidemiologyOverlap/", thecomparison, "_", args[5], "_Catalonia.RData",
        sep = ""
      ))
    }
  }
}

if (args[1] == "summaryze_overlaps") {
  overlaps <- list.files("EpidemiologyOverlap/")
  entire_population <- overlaps[grep("all", overlaps)]
  catalonia <- entire_population[grep("Catalonia", entire_population)]
  denmark <- entire_population[grep("Denmark", entire_population)]
  theoverlapsd <- c()
  theoverlapsc <- c()
  loverlaps <- list()
  value <- c()
  population <- c()
  layer <- c()
  colors <- c()
  files <- gsub("_Denmark.RData", "", denmark)
  files <- setdiff(files, "epidemiology_relativerisk_all")
  for (a in 1:length(files)) {
    load(paste("EpidemiologyOverlap/", files[a], "_Denmark.RData", sep = ""))
    theoverlapsd <- rbind(theoverlapsd, as.numeric(resultados$Tabla[c(2:5, 7)]))
    loverlaps[[gsub("_all.+", "", files[a])]]$Denmark <- intersect(
      as_ids(resultados$epidemiology),
      as_ids(resultados$omics)
    )
    load(paste("EpidemiologyOverlap/", files[a], "_Catalonia.RData", sep = ""))
    theoverlapsc <- rbind(theoverlapsc, as.numeric(resultados$Tabla[c(2:5, 7)]))
    loverlaps[[gsub("_all.+", "", files[a])]]$Catalonia <- intersect(
      as_ids(resultados$epidemiology),
      as_ids(resultados$omics)
    )
    population <- c(population, "Denmark", "Catalonia", "Shared")
    value <- c(
      value, length(setdiff(loverlaps[[a]]$Denmark, loverlaps[[a]]$Catalonia)),
      length(setdiff(loverlaps[[a]]$Catalonia, loverlaps[[a]]$Denmark)),
      length(intersect(loverlaps[[a]]$Catalonia, loverlaps[[a]]$Denmark))
    )
    layer <- c(layer, rep(gsub("_all.+", "", files[a]), 3))
    colors <- c(colors, "#9AA2B8", "#94B4B7", "#CC9E9A")
  }
  rownames(theoverlapsc) <- gsub("_all", "", files)
  rownames(theoverlapsd) <- gsub("_all", "", files)
  theoverlapsc <- theoverlapsc[c(
    setdiff(1:length(rownames(theoverlapsc)), grep("_", rownames(theoverlapsc))),
    grep("_", rownames(theoverlapsc))
  ), ]
  theoverlapsd <- theoverlapsd[c(
    setdiff(1:length(rownames(theoverlapsd)), grep("_", rownames(theoverlapsd))),
    grep("_", rownames(theoverlapsd))
  ), ]
  theoverlapsc <- cbind(
    theoverlapsc, round((theoverlapsc[, 3] / theoverlapsc[, 2]) * 100, 2),
    round((theoverlapsc[, 3] / theoverlapsc[, 1]) * 100, 2)
  )
  colnames(theoverlapsc) <- c(
    "similarities (omics)", "comorbidities", "overlap", "p-value",
    "shared diseases", "recall", "precision"
  )
  theoverlapsd <- cbind(
    theoverlapsd, round((theoverlapsd[, 3] / theoverlapsd[, 2]) * 100, 2),
    round((theoverlapsd[, 3] / theoverlapsd[, 1]) * 100, 2)
  )
  colnames(theoverlapsd) <- c(
    "similarities (omics)", "comorbidities", "overlap", "p-value",
    "shared diseases", "recall", "precision"
  )
  if ("Results" %in% list.files() == F) {
    dir.create("Results")
  }
  write.table(theoverlapsd, "Results/denmark_recall_and_precision_all.txt", quote = F, sep = "\t")
  write.table(theoverlapsc, "Results/catalonia_recall_and_precision_all.txt", quote = F, sep = "\t")

  ## Select the best weight and metric - Denmark ##
  theoverlapsd <- read.csv2("Results/denmark_recall_and_precision_all.txt", stringsAsFactors = F, sep = "\t")

  ## layer by layer select the best method combining pvalues with recall and precission ##
  layers <- gsub("_.+", "", rownames(theoverlapsd))
  ulayers <- unique(layers)
  ## calculate a score for selecting the most relevant layers ##
  sumtabd <- c()
  for (a in 1:(length(ulayers) - 1)) {
    submat <- theoverlapsd[which(layers == ulayers[a]), ]
    ## select only those significantly recovering comorbidity relationships ##
    submat <- submat[which(submat$p.value <= 0.05), ]
    submat2 <- cbind(submat, as.numeric(submat$recall) * as.numeric(submat$precision))
    colnames(submat2)[8] <- "score"
    print(submat2)
    sumtabd <- rbind(sumtabd, submat2[which(submat2$score == max(submat2$score)), ])
  }
  transcriptomics <- theoverlapsd[grep("transcriptome", rownames(theoverlapsd)), ]
  transcriptomics <- cbind(transcriptomics, as.numeric(transcriptomics[, 6]) *
    as.numeric(transcriptomics[, 7]))
  colnames(transcriptomics)[8] <- "score"
  sumtabd <- rbind(sumtabd, transcriptomics)
  write.table(sumtabd, "Data/Intermediate/Best_layers_for_comorbidites.txt", quote = F, sep = "\t")
  splited <- strsplit(rownames(sumtabd), "_")
  caracteristicas <- c()
  for (a in 1:length(splited)) {
    caracteristicas <- rbind(caracteristicas, splited[[a]])
  }
  resultadod <- cbind(caracteristicas, sumtabd)
  rownames(resultadod) <- NULL
  colnames(resultadod) <- c(
    "layer", "weight", "metric", "similarities", "comorbidities", "overlap", "pvalue",
    "shared_diseases", "recall", "precision", "score"
  )
  write.table(resultadod, "Results/Multiplex_overlap_comorbidities_denmark.txt",
    quote = F, sep = "\t",
    row.names = F
  )

  ## Select the best weight and metric - Catalonia ##
  theoverlapsc <- read.csv2("Results/catalonia_recall_and_precision_all.txt",
    stringsAsFactors = F,
    sep = "\t"
  )

  ## layer by layer select the best method combining pvalues with recall and precission ##
  layers <- gsub("_.+", "", rownames(theoverlapsc))
  ulayers <- unique(layers)
  ## calculate a score for selecting the most relevant layers ##
  sumtabc <- c()
  for (a in 1:(length(ulayers) - 1)) {
    submat <- theoverlapsc[which(layers == ulayers[a]), ]
    ## select only those significantly recovering comorbidity relationships ##
    submat <- submat[which(submat$p.value <= 0.05), ]
    submat2 <- cbind(submat, as.numeric(submat$recall) * as.numeric(submat$precision))
    colnames(submat2)[8] <- "score"
    print(submat2)
    sumtabc <- rbind(sumtabc, submat2[which(submat2$score == max(submat2$score)), ])
  }
  transcriptomics <- theoverlapsc[grep("transcriptome", rownames(theoverlapsc)), ]
  transcriptomics <- cbind(transcriptomics, as.numeric(transcriptomics[, 6]) *
    as.numeric(transcriptomics[, 7]))
  colnames(transcriptomics)[8] <- "score"
  sumtabc <- rbind(sumtabc, transcriptomics)
  write.table(sumtabc, "Data/Intermediate/Best_layers_for_comorbidites_catalonia.txt", quote = F, sep = "\t")
  splited <- strsplit(rownames(sumtabc), "_")
  caracteristicas <- c()
  for (a in 1:length(splited)) {
    caracteristicas <- rbind(caracteristicas, splited[[a]])
  }
  resultadoc <- cbind(caracteristicas, sumtabc)
  rownames(resultadoc) <- NULL
  colnames(resultadoc) <- c(
    "layer", "weight", "metric", "similarities", "comorbidities", "overlap", "pvalue",
    "shared_diseases", "recall", "precision", "score"
  )
  write.table(resultadoc, "Results/Multiplex_overlap_comorbidities_catalonia.txt",
    quote = F, sep = "\t",
    row.names = F
  )

  ## Plot recalls vs. precisions for all weights and similarity metrics ##
  ## put in red non-significant overlaps ##
  pdf(file = "Plots/precision_vs_recall_all_combinations.pdf")
  colores <- rep("black", length(theoverlapsc$similarities..omics.))
  colores[which(theoverlapsc$p.value > 0.05)] <- "red"
  plot(theoverlapsc$recall, theoverlapsc$precision,
    xlim = c(0, 100), ylim = c(0, 100), xlab = "recall",
    ylab = "precision", col = colores, main = "Catalonia"
  )
  colores <- rep("black", length(theoverlapsd$similarities..omics.))
  colores[which(theoverlapsd$p.value > 0.05)] <- "red"
  plot(theoverlapsd$recall, theoverlapsd$precision,
    xlim = c(0, 100), ylim = c(0, 100), xlab = "recall",
    ylab = "precision", col = colores, main = "Denmark"
  )
  dev.off()

  ## Barplot Recalls Denmark and Catalonia ##
  resultadod$layer[which(resultadod$layer == "symptom")] <- "symptom\n(2014)"
  resultadod$layer[which(resultadod$layer == "mksymptom")] <- "symptom\n(2025)"
  resultadod$layer[which(resultadod$layer == "drug")] <- "drug\n(CTD)"
  resultadod$layer[which(resultadod$layer == "drugchembl")] <- "drug\n(ChEMBL)"
  resultadod$layer[which(resultadod$layer == "drugchembl2")] <- "drug\n(ChEMBL-all)"
  resultadoc$layer[which(resultadoc$layer == "symptom")] <- "symptom\n(2014)"
  resultadoc$layer[which(resultadoc$layer == "mksymptom")] <- "symptom\n(2025)"
  resultadoc$layer[which(resultadoc$layer == "drug")] <- "drug\n(CTD)"
  resultadoc$layer[which(resultadoc$layer == "drugchembl")] <- "drug\n(ChEMBL)"

  ## Prepare the data.frame for the barplot ##
  layer <- rep(resultadod$layer, 2)
  population <- c(rep("Catalonia", 11), rep("Denmark", 11))
  colors <- c(rep("#94B4B7", 11), rep("#9AA2B8", 11))
  recall <- as.numeric(c(resultadoc$recall, resultadod$recall))

  df2 <- data.frame(layer, population, recall, colors)
  pdf(file = "Plots/Barplot_recalls_catalonia_denmark.pdf", width = 14)
  ggplot(data = df2, aes(x = layer, y = recall, fill = population)) +
    geom_bar(stat = "identity", position = position_dodge()) +
    geom_text(aes(label = recall),
      vjust = 1.6, color = "black",
      position = position_dodge(0.9), size = 5
    ) +
    scale_fill_manual(values = c("#94B4B7", "#9AA2B8")) +
    theme_minimal() +
    ylim(c(0, 100)) +
    theme(
      axis.text.x = element_text(
        color = "grey20", size = 12, angle = 0, hjust = .5, vjust = .5,
        face = "plain"
      ),
      axis.text.y = element_text(
        color = "grey20", size = 14, angle = 0, hjust = 1, vjust = 0,
        face = "plain"
      ),
      axis.title.x = element_text(
        color = "grey20", size = 18, angle = 0, hjust = .5, vjust = 0,
        face = "plain"
      ),
      axis.title.y = element_text(
        color = "grey20", size = 18, angle = 90, hjust = .5, vjust = .5,
        face = "plain"
      ),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 18)
    )
  dev.off()

  ## Barplot Recalls only Denmark ##
  solodenmark <- resultadod[-10, ]
  layer <- solodenmark$layer
  population <- rep("Denmark", 10)
  colors <- rep("#9AA2B8", 10)
  recall <- as.numeric(solodenmark$recall)

  df2 <- data.frame(layer, population, recall, colors)
  pdf(file = "Plots/Barplot_recalls_denmark.pdf", width = 14)
  ggplot(data = df2, aes(x = layer, y = recall, fill = population)) +
    geom_bar(stat = "identity", position = position_dodge()) +
    geom_text(aes(label = recall),
      vjust = 1.6, color = "black",
      position = position_dodge(0.9), size = 5
    ) +
    scale_fill_manual(values = "#9AA2B8") +
    theme_minimal() +
    ylim(c(0, 100)) +
    theme(
      axis.text.x = element_text(
        color = "grey20", size = 14, angle = 0, hjust = .5, vjust = .5,
        face = "plain"
      ),
      axis.text.y = element_text(
        color = "grey20", size = 14, angle = 0, hjust = 1, vjust = 0,
        face = "plain"
      ),
      axis.title.x = element_text(
        color = "grey20", size = 18, angle = 0, hjust = .5, vjust = 0,
        face = "plain"
      ),
      axis.title.y = element_text(
        color = "grey20", size = 18, angle = 90, hjust = .5, vjust = .5,
        face = "plain"
      ),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 18)
    )
  dev.off()

  ## Plot recalls by each layer in each population (and shared) ##
  denmarks <- paste(rownames(sumtabd), "_all_Denmark.RData", sep = "")
  catalonias <- paste(rownames(sumtabd), "_all_Catalonia.RData", sep = "")
  theoverlapsd <- c()
  theoverlapsc <- c()
  loverlaps <- list()
  value <- c()
  population <- c()
  layer <- c()
  colors <- c()
  for (a in 1:length(denmarks)) {
    load(paste("EpidemiologyOverlap/", denmarks[a], sep = ""))
    theoverlapsd <- rbind(theoverlapsd, as.numeric(resultados$Tabla[c(2:5, 7)]))
    loverlaps[[gsub("_all.+", "", denmarks[a])]]$Denmark <- intersect(
      as_ids(resultados$epidemiology),
      as_ids(resultados$omics)
    )
    load(paste("EpidemiologyOverlap/", catalonias[a], sep = ""))
    theoverlapsc <- rbind(theoverlapsc, as.numeric(resultados$Tabla[c(2:5, 7)]))
    loverlaps[[gsub("_all.+", "", catalonias[a])]]$Catalonia <- intersect(
      as_ids(resultados$epidemiology),
      as_ids(resultados$omics)
    )
    population <- c(population, "Denmark", "Catalonia", "Shared")
    value <- c(
      value, length(setdiff(loverlaps[[a]]$Denmark, loverlaps[[a]]$Catalonia)),
      length(setdiff(loverlaps[[a]]$Catalonia, loverlaps[[a]]$Denmark)),
      length(intersect(loverlaps[[a]]$Catalonia, loverlaps[[a]]$Denmark))
    )
    layer <- c(layer, rep(gsub("_.+", "", denmarks[a]), 3))
    colors <- c(colors, "#9AA2B8", "#94B4B7", "#CC9E9A")
    print(a)
  }

  ## Prepare the data.frame for the barplot ##
  layer[which(layer == "drug")] <- "drug\n(CTD)"
  layer[which(layer == "drugchembl")] <- "drug\n(ChEMBL)"
  layer[which(layer == "drugchembl2")] <- "drug\n(ChEMBL-all)"
  layer[which(layer == "symptom")] <- "symptom\n(2014)"
  layer[which(layer == "mksymptom")] <- "symptom\n(2025)"
  data <- data.frame(layer, population, value, colors)
  data$population <- factor(data$population, levels = c("Denmark", "Shared", "Catalonia"))
  pdf(file = "Plots/Barplot_overlap_epidemiology.pdf")
  ggplot(data, aes(fill = population, y = value, x = layer)) +
    geom_bar(position = "fill", stat = "identity") + ## position = fill stacks each layer to 100% ##
    scale_fill_manual(values = c("#9AA2B8", "#CC9E9A", "#94B4B7")) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = .5),
      panel.background = element_blank(),
      legend.title = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    geom_text(aes(label = value),
      position = position_fill(vjust = 0.5), size = 3
    ) +
    scale_y_continuous(labels = scales::percent_format(scale = 100))
  dev.off()
}

if (args[1] == "Create_final_layers") {
  ## Create a directory with the networks ##
  sumtab <- read.csv2("Data/Intermediate/Best_layers_for_comorbidites.txt", stringsAsFactors = F, sep = "\t")
  if ("Networks" %in% list.files() == F) {
    dir.create("Networks")
  }
  if ("Intralayer" %in% list.files("Networks/") == F) {
    dir.create("Networks/Intralayer")
  }
  if ("Interlayer" %in% list.files("Networks/") == F) {
    dir.create("Networks/Interlayer")
  }
  densidades <- c()
  edges <- c()
  for (a in 1:length(sumtab$comorbidities)) {
    if (a != 11) {
      tt <- fread(paste("Similarities/Similarities_with_fdr/ICD10_", rownames(sumtab)[a], ".txt", sep = ""),
        stringsAsFactors = F, sep = "\t"
      )
      diseases <- unique(c(tt$disease1, tt$disease2))
      ## Calculate the maximum number of potential interactions ##
      potential_interactions <- (length(diseases) * (length(diseases) - 1)) / 2
      if (length(which(tt$fdr_up <= 0.05)) > 0) {
        tt2 <- tt[which(tt$fdr_up <= 0.05)]
      }
      tt2 <- tt2[, 1:3]
      colnames(tt2) <- c("disease1", "disease2", "weight")
      densidades <- c(densidades, length(tt2$disease1) / potential_interactions)
      diffes <- setdiff(diseases, c(tt2$disease1, tt2$disease2))
      if (length(diffes) > 0) {
        diftab <- cbind(diffes, NA, NA)
        colnames(diftab) <- colnames(tt2)
        tt2 <- rbind(tt2, diftab)
      }
      edges <- rbind(edges, c(
        length(unique(c(tt2$disease1, tt2$disease2))),
        length(which(is.na(tt2$disease2) == FALSE))
      ))
      if (gsub("_.+", ".txt", rownames(sumtab)[a]) == "drug.txt") {
        write.table(tt2, paste("Networks/Intralayer/drugs_ctd.txt", sep = ""),
          quote = F, sep = "\t",
          row.names = F, col.names = F
        )
      }
      if (gsub("_.+", ".txt", rownames(sumtab)[a]) == "drugchembl.txt") {
        write.table(tt2, paste("Networks/Intralayer/drugs_chembl.txt", sep = ""),
          quote = F, sep = "\t",
          row.names = F, col.names = F
        )
      }
      if (gsub("_.+", ".txt", rownames(sumtab)[a]) == "drugchembl2.txt") {
        write.table(tt2, paste("Networks/Intralayer/drugs_chemblall.txt", sep = ""),
          quote = F, sep = "\t",
          row.names = F, col.names = F
        )
      }
      if (gsub("_.+", ".txt", rownames(sumtab)[a]) == "symptom.txt") {
        write.table(tt2, paste("Networks/Intralayer/symptom_2014.txt", sep = ""),
          quote = F, sep = "\t",
          row.names = F, col.names = F
        )
      }
      if (gsub("_.+", ".txt", rownames(sumtab)[a]) == "mksymptom.txt") {
        write.table(tt2, paste("Networks/Intralayer/symptom_2025.txt", sep = ""),
          quote = F, sep = "\t",
          row.names = F, col.names = F
        )
      }
      if (gsub("_.+", ".txt", rownames(sumtab)[a]) != "drug.txt" &&
        gsub("_.+", ".txt", rownames(sumtab)[a]) != "drugchembl.txt" &&
        gsub("_.+", ".txt", rownames(sumtab)[a]) != "drugchembl2.txt" &&
        gsub("_.+", ".txt", rownames(sumtab)[a]) != "symptom.txt" &&
        gsub("_.+", ".txt", rownames(sumtab)[a]) != "mksymptom.txt") {
        write.table(tt2, paste("Networks/Intralayer/", gsub("_.+", ".txt", rownames(sumtab)[a]), sep = ""),
          quote = F, sep = "\t", row.names = F, col.names = F
        )
      }
    }
    if (a == 11) {
      tt <- fread(paste("Similarities/Similarities_with_fdr/ICD10_", rownames(sumtab)[a], ".txt", sep = ""),
        stringsAsFactors = F, sep = "\t"
      )
      if (length(which(tt$fdr <= 0.05)) > 0) {
        tt2 <- tt[which(tt$fdr <= 0.05)]
        tt2 <- tt2[which(tt2$cosinesimilarities > 0)]
      }
      tt2 <- tt2[, 1:3]
      colnames(tt2) <- c("disease1", "disease2", "weight")
      densidades <- c(densidades, length(tt2$disease1) / potential_interactions)
      diffes <- setdiff(c(tt$disease1, tt$disease2), c(tt2$disease1, tt2$disease2))
      if (length(diffes) > 0) {
        diftab <- cbind(diffes, NA, NA)
        colnames(diftab) <- colnames(tt2)
        tt2 <- rbind(tt2, diftab)
      }
      edges <- rbind(edges, c(
        length(unique(c(tt2$disease1, tt2$disease2))),
        length(which(is.na(tt2$disease2) == FALSE))
      ))
      write.table(tt2, paste("Networks/Intralayer/", gsub("_.+", ".txt", rownames(sumtab)[a]), sep = ""),
        quote = F, sep = "\t", row.names = F, col.names = F
      )
    }
  }
  splited <- strsplit(rownames(sumtab), "_")
  tabla <- c()
  for (a in 1:length(splited)) {
    tabla <- rbind(tabla, c(splited[[a]][1], splited[[a]][2], splited[[a]][3]))
  }
  tabla <- cbind(tabla, sumtab, densidades)
  rownames(tabla) <- NULL
  tabla <- cbind(tabla[, c(1:3)], edges, tabla[, 12], tabla[, c(4:11)])
  tabla[which(tabla[, 1] == "drug"), 1] <- "drug (CTD)"
  tabla[which(tabla[, 1] == "drugchembl"), 1] <- "drug (ChEMBL)"
  tabla[which(tabla[, 1] == "drugchembl2"), 1] <- "drug (ChEMBL-all)"
  tabla[which(tabla[, 1] == "symptom"), 1] <- "symptom (2014)"
  tabla[which(tabla[, 1] == "mksymptom"), 1] <- "symptom (2025)"
  colnames(tabla) <- c(
    "layer", "weight", "metric", "nodes", "edges", "density",
    "similarities_shared_diseases", "comorbidities_shared_diseases", "overlap", "pvalue", "shared_diseases",
    "recall", "precision", "score"
  )
  write.table(tabla, "Results/Tabla_nodos_y_recall_densidad.txt", quote = F, sep = "\t")
}
