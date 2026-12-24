## Disease-disease similarity within each layer.
##
## Cosine similarity, Jaccard index and weighted Jaccard index for every pair of diseases.
## The transcriptome similarities come from the differential expression profiles computed in
## Sanchez-Valle et al. and are only reformatted here.
##
## Usage: Rscript 03_disease_similarity.R <step> [...]
## Steps: calculate_cosinesimilarities, calculate_fuzzyjaccards,
##        symptom_mk_calculate_cosinesimilarities, symptom_mk_calculate_fuzzyjaccards,
##        transcriptomicsandepidemiology
## Output: Similarities/OriginalAssociations/

library(data.table)
library(lsa)

args = commandArgs(trailingOnly = TRUE)

if (args[1] == "calculate_cosinesimilarities") {
  cosine_similarities <- function(classification, input, valor) {
    ini <- Sys.time()
    icdomic_matrix <- read.csv2(paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_",
      input, "_", valor, ".txt",
      sep = ""
    ), stringsAsFactors = F, sep = "\t")
    icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
    rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
    remove(icdomic_matrix)
    ## Calculate cosine similarities ##
    cosinesimilarities <- cosine(icdomic_matrix2)
    ind <- which(upper.tri(cosinesimilarities, diag = TRUE), arr.ind = TRUE)
    netmode2 <- cbind(
      colnames(cosinesimilarities)[ind[, 1]], colnames(cosinesimilarities)[ind[, 2]],
      cosinesimilarities[ind]
    )
    netmode2 <- netmode2[-which(netmode2[, 1] == netmode2[, 2]), ]
    write.table(netmode2, paste("Similarities/OriginalAssociations/", classification, "_", input, "_", valor,
      "_cosinesimilarities.txt",
      sep = ""
    ), quote = F, sep = "\t", row.names = F, col.names = F)
    fin <- Sys.time()
    print(paste("Calculating similarities based on ", classification, " - ", input, " - ", valor,
      " done, it took: ", fin - ini,
      sep = ""
    ))
  }
  ## Calculate cosine similarities with the ifs or the tf-idf ##
  ## mirna ##
  cosine_similarities("ICD10", "miRNA", "tfidf")
  cosine_similarities("ICD10", "miRNA", "ifs")
  cosine_similarities("ICD10", "miRNA", "fs")
  ## symptom ##
  cosine_similarities("ICD10", "symptom", "tfidf")
  cosine_similarities("ICD10", "symptom", "ifs")
  cosine_similarities("ICD10", "symptom", "fs")
  ## gene ##
  cosine_similarities("ICD10", "gene", "ifs")
  cosine_similarities("ICD10", "gene", "fs")
  ## drug ##
  cosine_similarities("ICD10", "drug", "ifs")
  cosine_similarities("ICD10", "drug", "fs")
  ## drugchembl ##
  cosine_similarities("ICD10", "drugchembl", "ifs")
  cosine_similarities("ICD10", "drugchembl", "fs")
  ## drugchembl2 ##
  cosine_similarities("ICD10", "drugchembl2", "ifs")
  cosine_similarities("ICD10", "drugchembl2", "fs")
  ## metabolome ##
  cosine_similarities("ICD10", "metabolome", "ifs")
  cosine_similarities("ICD10", "metabolome", "fs")
  ## methylome1e7 ##
  cosine_similarities("ICD10", "methylome", "tvalue")
  cosine_similarities("ICD10", "methylome", "ifs")
  cosine_similarities("ICD10", "methylome", "fs")
  ## microbiome ##
  cosine_similarities("ICD10", "microbiome", "ifs")
  cosine_similarities("ICD10", "microbiome", "fs")
  cosine_similarities("ICD10", "microbiome", "ifsd")
  cosine_similarities("ICD10", "microbiome", "fsd")
}

if (args[1] == "calculate_fuzzyjaccards") {
  calculatejaccards <- function(classification, input, valor) {
    ini <- Sys.time()
    icdomic_matrix <- read.csv2(paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_",
      input, "_", valor, ".txt",
      sep = ""
    ), stringsAsFactors = F, sep = "\t")
    icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
    rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
    remove(icdomic_matrix)
    ## Get the number of comparisons that will be made ##
    ncompas <- ((length(icdomic_matrix2[1, ]) * length(icdomic_matrix2[1, ])) -
      length(icdomic_matrix2[1, ])) / 2
    normaljaccard <- matrix(ncol = 3, nrow = ncompas, NA)
    fuzzyjaccard <- matrix(ncol = 3, nrow = ncompas, NA)
    ## Start a counter to register the loops ##
    contador <- c()
    for (a in 1:(length(icdomic_matrix2[1, ]) - 1)) {
      for (b in (a + 1):length(icdomic_matrix2[1, ])) {
        contador <- sum(contador, 1)
        submat <- icdomic_matrix2[, c(a, b)]
        theintersection <- intersect(which(submat[, 1] > 0), which(submat[, 2] > 0))
        theunion <- unique(c(which(submat[, 1] > 0), which(submat[, 2] > 0)))
        normaljaccard[contador, ] <- c(colnames(submat), length(theintersection) / length(theunion))
        if (length(theintersection) == 0) {
          fuzzyjaccard[contador, ] <- c(colnames(submat), 0)
        }
        fuzzyjaccard[contador, ] <- c(colnames(submat), sum(apply(submat, 1, min)) /
          sum(apply(submat, 1, max)))
      }
      print(paste(round((a / (length(icdomic_matrix2[1, ]) - 1)) * 100, 2), "%", sep = ""))
    }
    write.table(normaljaccard,
      paste("Similarities/OriginalAssociations/", classification, "_", input, "_", valor,
        "_jaccardindex.txt",
        sep = ""
      ),
      quote = F, sep = "\t", row.names = F, col.names = F
    )
    write.table(fuzzyjaccard, paste("Similarities/OriginalAssociations/", classification, "_", input, "_",
      valor, "_weightedjaccardindex.txt",
      sep = ""
    ), quote = F, sep = "\t", row.names = F, col.names = F)
    fin <- Sys.time()
    print(paste("Calculating similarities based on ", input, " done, it took: ", fin - ini, sep = ""))
  }
  ## Calculate weighted and normal jaccard indexes ##
  ## mirna ##
  calculatejaccards("ICD10", "miRNA", "tfidf")
  calculatejaccards("ICD10", "miRNA", "ifs")
  calculatejaccards("ICD10", "miRNA", "fs")
  ## symptom ##
  calculatejaccards("ICD10", "symptom", "tfidf")
  calculatejaccards("ICD10", "symptom", "ifs")
  calculatejaccards("ICD10", "symptom", "fs")
  ## gene ##
  calculatejaccards("ICD10", "gene", "ifs")
  calculatejaccards("ICD10", "gene", "fs")
  ## drug ##
  calculatejaccards("ICD10", "drug", "ifs")
  calculatejaccards("ICD10", "drug", "fs")
  ## drugchembl ##
  calculatejaccards("ICD10", "drugchembl", "ifs")
  calculatejaccards("ICD10", "drugchembl", "fs")
  ## drugchembl2 ##
  calculatejaccards("ICD10", "drugchembl2", "ifs")
  calculatejaccards("ICD10", "drugchembl2", "fs")
  ## metabolome ##
  calculatejaccards("ICD10", "metabolome", "ifs")
  calculatejaccards("ICD10", "metabolome", "fs")
  ## methylome1e7 ##
  calculatejaccards("ICD10", "methylome", "ifs")
  calculatejaccards("ICD10", "methylome", "fs")
  ## microbiome ##
  calculatejaccards("ICD10", "microbiome", "ifs")
  calculatejaccards("ICD10", "microbiome", "fs")
}

if (args[1] == "symptom_mk_calculate_cosinesimilarities") {
  ## Calculate cosine similarities with the ifs or the tf-idf ##
  if (args[2] == "original") {
    cosine_similarities <- function(classification, input, valor) {
      ini <- Sys.time()
      icdomic_matrix <- read.csv2(paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_",
        input, "_", valor, ".txt",
        sep = ""
      ), stringsAsFactors = F, sep = "\t")
      icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
      rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
      remove(icdomic_matrix)
      ## Calculate cosine similarities ##
      cosinesimilarities <- cosine(icdomic_matrix2)
      ind <- which(upper.tri(cosinesimilarities, diag = TRUE), arr.ind = TRUE)
      netmode2 <- cbind(
        colnames(cosinesimilarities)[ind[, 1]], colnames(cosinesimilarities)[ind[, 2]],
        cosinesimilarities[ind]
      )
      netmode2 <- netmode2[-which(netmode2[, 1] == netmode2[, 2]), ]
      write.table(netmode2, paste("Similarities/OriginalAssociations/", classification, "_", input, "_",
        valor, "_cosinesimilarities.txt",
        sep = ""
      ), quote = F, sep = "\t", row.names = F, col.names = F)
      fin <- Sys.time()
      print(paste("Calculating similarities based on ", classification, " - ", input, " - ", valor,
        " done, it took: ", fin - ini,
        sep = ""
      ))
    }
    cosine_similarities("ICD10", "mksymptom", "tfidf")
    cosine_similarities("ICD10", "mksymptom", "ifs")
    cosine_similarities("ICD10", "mksymptom", "fs")
  }
  if (args[2] == "random") {
    if ("Random_similarities" %in% list.files("Data/Symptoms_MK_31032025") == FALSE) {
      dir.create("Data/Symptoms_MK_31032025/Random_similarities")
    }
    rcosine_similarities <- function(input) {
      ini <- Sys.time()
      icdomic_matrix <- read.csv2(paste("Data/Symptoms_MK_31032025/Random_Omics_Matrix/", input, sep = ""),
        stringsAsFactors = F, sep = "\t"
      )
      icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
      rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
      remove(icdomic_matrix)
      ## Calculate cosine similarities ##
      cosinesimilarities <- cosine(icdomic_matrix2)
      ind <- which(upper.tri(cosinesimilarities, diag = TRUE), arr.ind = TRUE)
      netmode2 <- cbind(
        colnames(cosinesimilarities)[ind[, 1]], colnames(cosinesimilarities)[ind[, 2]],
        cosinesimilarities[ind]
      )
      netmode2 <- netmode2[-which(netmode2[, 1] == netmode2[, 2]), ]
      write.table(netmode2, paste("Data/Symptoms_MK_31032025/Random_similarities/",
        gsub(".txt", "_cosinesimilarities.txt", input),
        sep = ""
      ),
      quote = F, sep = "\t", row.names = F,
      col.names = F
      )
      fin <- Sys.time()
      print(paste("Calculating similarities based on ", gsub(".txt", "", input), " done, it took: ", fin -
        ini, sep = ""))
    }
    files <- list.files("Data/Symptoms_MK_31032025/Random_Omics_Matrix/")
    files <- files[as.numeric(args[3]):as.numeric(args[4])]
    for (a in 1:length(files)) {
      rcosine_similarities(files[a])
    }
  }
}

if (args[1] == "symptom_mk_calculate_fuzzyjaccards") {
  if (args[2] == "original") {
    calculatejaccards <- function(classification, input, valor) {
      ini <- Sys.time()
      icdomic_matrix <- read.csv2(paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_",
        input, "_", valor, ".txt",
        sep = ""
      ), stringsAsFactors = F, sep = "\t")
      icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
      rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
      remove(icdomic_matrix)
      ## Get the number of comparisons that will be made ##
      ncompas <- ((length(icdomic_matrix2[1, ]) * length(icdomic_matrix2[1, ])) -
        length(icdomic_matrix2[1, ])) / 2
      normaljaccard <- matrix(ncol = 3, nrow = ncompas, NA)
      fuzzyjaccard <- matrix(ncol = 3, nrow = ncompas, NA)
      ## Start a counter to register the loops ##
      contador <- c()
      for (a in 1:(length(icdomic_matrix2[1, ]) - 1)) {
        for (b in (a + 1):length(icdomic_matrix2[1, ])) {
          contador <- sum(contador, 1)
          submat <- icdomic_matrix2[, c(a, b)]
          theintersection <- intersect(which(submat[, 1] > 0), which(submat[, 2] > 0))
          theunion <- unique(c(which(submat[, 1] > 0), which(submat[, 2] > 0)))
          normaljaccard[contador, ] <- c(colnames(submat), length(theintersection) / length(theunion))
          if (length(theintersection) == 0) {
            fuzzyjaccard[contador, ] <- c(colnames(submat), 0)
          }
          fuzzyjaccard[contador, ] <- c(colnames(submat), sum(apply(submat, 1, min)) /
            sum(apply(submat, 1, max)))
        }
        print(paste(round((a / (length(icdomic_matrix2[1, ]) - 1)) * 100, 2), "%", sep = ""))
      }
      write.table(normaljaccard,
        paste("Similarities/OriginalAssociations/", classification, "_", input, "_", valor,
          "_jaccardindex.txt",
          sep = ""
        ),
        quote = F, sep = "\t", row.names = F, col.names = F
      )
      write.table(fuzzyjaccard,
        paste("Similarities/OriginalAssociations/", classification, "_", input, "_", valor,
          "_weightedjaccardindex.txt",
          sep = ""
        ),
        quote = F, sep = "\t", row.names = F, col.names = F
      )
      fin <- Sys.time()
      print(paste("Calculating similarities based on ", input, " done, it took: ", fin - ini, sep = ""))
    }
    ## Calculate weighted and normal jaccard indexes ##
    ## symptom ##
    calculatejaccards("ICD10", "mksymptom", "tfidf")
    calculatejaccards("ICD10", "mksymptom", "ifs")
    calculatejaccards("ICD10", "mksymptom", "fs")
  }
  if (args[2] == "random") {
    if ("Random_similarities" %in% list.files("Data/Symptoms_MK_31032025") == FALSE) {
      dir.create("Data/Symptoms_MK_31032025/Random_similarities")
    }
    rcalculatejaccards <- function(input) {
      ini <- Sys.time()
      icdomic_matrix <- read.csv2(paste("Data/Symptoms_MK_31032025/Random_Omics_Matrix/", input, sep = ""),
        stringsAsFactors = F, sep = "\t"
      )
      icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
      rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
      remove(icdomic_matrix)
      ## Get the number of comparisons that will be made ##
      ncompas <- ((length(icdomic_matrix2[1, ]) * length(icdomic_matrix2[1, ])) -
        length(icdomic_matrix2[1, ])) / 2
      normaljaccard <- matrix(ncol = 3, nrow = ncompas, NA)
      fuzzyjaccard <- matrix(ncol = 3, nrow = ncompas, NA)
      ## Start a counter to register the loops ##
      contador <- c()
      for (a in 1:(length(icdomic_matrix2[1, ]) - 1)) {
        for (b in (a + 1):length(icdomic_matrix2[1, ])) {
          contador <- sum(contador, 1)
          submat <- icdomic_matrix2[, c(a, b)]
          theintersection <- intersect(which(submat[, 1] > 0), which(submat[, 2] > 0))
          theunion <- unique(c(which(submat[, 1] > 0), which(submat[, 2] > 0)))
          normaljaccard[contador, ] <- c(colnames(submat), length(theintersection) / length(theunion))
          if (length(theintersection) == 0) {
            fuzzyjaccard[contador, ] <- c(colnames(submat), 0)
          }
          fuzzyjaccard[contador, ] <- c(colnames(submat), sum(apply(submat, 1, min)) /
            sum(apply(submat, 1, max)))
        }
        print(paste(round((a / (length(icdomic_matrix2[1, ]) - 1)) * 100, 2), "%", sep = ""))
      }
      write.table(normaljaccard,
        paste("Data/Symptoms_MK_31032025/Random_similarities/", gsub(".txt", "_jaccardindex.txt", input),
          sep = ""
        ),
        quote = F, sep = "\t", row.names = F, col.names = F
      )
      write.table(fuzzyjaccard,
        paste("Data/Symptoms_MK_31032025/Random_similarities/",
          gsub(".txt", "_weightedjaccardindex.txt", input),
          sep = ""
        ),
        quote = F, sep = "\t", row.names = F,
        col.names = F
      )
      fin <- Sys.time()
      print(paste("Calculating similarities based on ", gsub(".txt", "", input), " done, it took: ", fin -
        ini, sep = ""))
    }
    ## Calculate weighted and normal jaccard indexes ##
    ## symptom ##
    files <- list.files("Data/Symptoms_MK_31032025/Random_Omics_Matrix/")
    files <- files[as.numeric(args[3]):as.numeric(args[4])]
    for (a in 1:length(files)) {
      rcalculatejaccards(files[a])
    }
  }
}

if (args[1] == "transcriptomicsandepidemiology") {
  ## transcriptomics ##
  transcrip <- fread("Data/Transcriptomics_JSV/ICD10_Adjusted_pvals_network.txt",
    stringsAsFactors = F,
    sep = "\t"
  )
  transcrip <- transcrip[, c(1, 2, 16, 17)]
  transcriptomics <- fread("Data/Transcriptomics_JSV/ICD10_Adjusted_fdr_network.txt",
    stringsAsFactors = F,
    sep = "\t"
  )
  transcriptomics <- transcriptomics[, c(1, 2, 16, 17)]
  transcriptomics <- cbind(
    transcriptomics$Disease1, transcriptomics$Disease2,
    transcriptomics$AllCosineSimilarity, transcrip$AllPvalCosineSimilarity,
    transcriptomics$AllFDRCosineSimilarity
  )
  colnames(transcriptomics) <- c("disease1", "disease2", "cosinesimilarities", "pval", "fdr")
  write.table(transcriptomics,
    "Similarities/Similarities_with_fdr/ICD10_transcriptome_fc_cosinesimilarities.txt",
    quote = F,
    sep = "\t", row.names = F
  )
  ## epidemiology ##
  epidemiology <- fread("Data/Epidemiology_westergaard/41467_2019_8475_MOESM6_ESM.txt",
    stringsAsFactors = F,
    sep = "\t"
  )
  epidemiology <- epidemiology[, c(1, 2, 7)]
  epidemiology <- cbind(t(apply(epidemiology[, 1:2], 1, sort)), epidemiology$adjustedRR2.5)
  colnames(epidemiology) <- c("disease1", "disease2", "RR")
  ## we don't take into consideration the NAs ##
  if (length(which(is.na(epidemiology[, 3]))) > 0) {
    epidemiology <- epidemiology[-which(is.na(epidemiology[, 3])), ]
  }
  epidemiology <- as.data.table(epidemiology)
  epidemiology$RR <- as.numeric(epidemiology$RR)
  ## Remove duplicated associations selecting always the layers RR
  if (length(which(duplicated(epidemiology))) > 0) {
    duplis <- epidemiology[which(duplicated(epidemiology))]
    for (a in 1:length(duplis$disease1)) {
      indices <- intersect(
        which(epidemiology$disease1 == duplis$disease1[a]),
        which(epidemiology$disease2 == duplis$disease2[a])
      )
      epidemiology <- epidemiology[-setdiff(
        indices,
        indices[which(epidemiology$RR[indices] == max(epidemiology$RR[indices]))[1]]
      )]
    }
  }
  pasted <- paste(epidemiology$disease1, epidemiology$disease2)
  epidemiology <- epidemiology[order(pasted)]
  write.table(epidemiology, "Similarities/Similarities_with_fdr/ICD10_epidemiology_relativerisk.txt",
    quote = F, sep = "\t", row.names = F
  )
}
