## Permutation threshold that defines the edges of each layer.
##
## The weights of each disease are reassigned to random variables 10,000 times, keeping the number
## of variables of every disease, and the similarities are recomputed. Empirical p-values are then
## multiplied by the number of pairs, so that an edge is a pair whose similarity exceeds that of all
## permutations. The permutations are independent jobs and were run on MareNostrum 5.
##
## Usage: Rscript 04_permutation_threshold.R <step> [...]
## Steps: random_cosinesimilarities, random_jaccardindexes <ICD10> <layer> <weight> <seed> <n>
##        generate_random_tfidf, get_pvals_for_symptoms, get_pvals_for_symptoms_art_2
##        calculate_pval <ICD10> <layer> <weight> <metric>, calculate_fdr
## Output: Similarities/Similarities_with_pval/, Similarities/Similarities_with_fdr/

library(data.table)
library(lsa)

args = commandArgs(trailingOnly = TRUE)

if (args[1] == "random_cosinesimilarities") {
  random_distances <- function(classification, input, valor, semilla, randomnum) {
    inicio <- Sys.time()
    set.seed(semilla)
    icdomic_matrix <- read.csv2(paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_",
      input, "_", valor, ".txt",
      sep = ""
    ), stringsAsFactors = F, sep = "\t")
    icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
    rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
    remove(icdomic_matrix)
    for (a in 1:randomnum) {
      ini <- Sys.time()
      ricdomic_matrix <- apply(icdomic_matrix2, 2, sample)
      rcosinesimilarities <- cosine(ricdomic_matrix)
      ind <- which(upper.tri(rcosinesimilarities, diag = TRUE), arr.ind = TRUE)
      netmode2 <- cbind(
        colnames(rcosinesimilarities)[ind[, 1]], colnames(rcosinesimilarities)[ind[, 2]],
        rcosinesimilarities[ind]
      )
      netmode2 <- netmode2[-which(netmode2[, 1] == netmode2[, 2]), ]
      write.table(netmode2, paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
        "_cosinesimilarities/Seed_", semilla, "_round_", a, ".txt",
        sep = ""
      ),
      quote = F, sep = "\t",
      row.names = F, col.names = F
      )
      fin <- Sys.time()
      print(paste("Seed ", semilla, " round ", a, " time: ", fin - ini, sep = ""))
    }
    final <- Sys.time()
    print(final - inicio)
  }
  random_distances(args[2], args[3], args[4], args[5], args[6])
}

if (args[1] == "random_jaccardindexes") {
  random_distances <- function(classification, input, valor, semilla, randomnum) {
    inicio <- Sys.time()
    set.seed(semilla)
    icdomic_matrix <- read.csv2(paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_",
      input, "_", valor, ".txt",
      sep = ""
    ), stringsAsFactors = F, sep = "\t")
    icdomic_matrix2 <- as.matrix(sapply(icdomic_matrix, as.numeric))
    rownames(icdomic_matrix2) <- rownames(icdomic_matrix)
    remove(icdomic_matrix)
    for (a in 1:randomnum) {
      ini <- Sys.time()
      ricdomic_matrix <- apply(icdomic_matrix2, 2, sample)

      ## Get the number of comparisons that will be made ##
      ncompas <- ((length(ricdomic_matrix[1, ]) * length(ricdomic_matrix[1, ])) -
        length(ricdomic_matrix[1, ])) / 2
      normaljaccard <- matrix(ncol = 3, nrow = ncompas, NA)
      fuzzyjaccard <- matrix(ncol = 3, nrow = ncompas, NA)
      ## Start a counter to register the loops ##
      contador <- c()
      for (d in 1:(length(ricdomic_matrix[1, ]) - 1)) {
        for (e in (d + 1):length(ricdomic_matrix[1, ])) {
          contador <- sum(contador, 1)
          submat <- ricdomic_matrix[, c(d, e)]
          theintersection <- intersect(which(submat[, 1] > 0), which(submat[, 2] > 0))
          theunion <- unique(c(which(submat[, 1] > 0), which(submat[, 2] > 0)))
          normaljaccard[contador, ] <- c(colnames(submat), length(theintersection) / length(theunion))
          if (length(theintersection) == 0) {
            fuzzyjaccard[contador, ] <- c(colnames(submat), 0)
          }
          fuzzyjaccard[contador, ] <- c(colnames(submat), sum(apply(submat, 1, min)) /
            sum(apply(submat, 1, max)))
        }
        print(paste(round((d / (length(ricdomic_matrix[1, ]) - 1)) * 100, 2), "%", sep = ""))
      }
      write.table(normaljaccard,
        paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
          "_jaccardindex/NSeed_", semilla, "_round_", a, ".txt",
          sep = ""
        ),
        quote = F, sep = "\t",
        row.names = F, col.names = F
      )
      write.table(fuzzyjaccard,
        paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
          "_weightedjaccardindex/NSeed_", semilla, "_round_", a, ".txt",
          sep = ""
        ),
        quote = F, sep = "\t",
        row.names = F, col.names = F
      )
      fin <- Sys.time()
      print(paste("Seed ", semilla, " round ", a, " time: ", fin - ini, sep = ""))
    }
    final <- Sys.time()
    print(final - inicio)
  }
  random_distances(args[2], args[3], args[4], args[5], args[6])
}

if (args[1] == "generate_random_tfidf") {
  if ("Random_TFIDF" %in% list.files("Data/Symptoms_MK_31032025/") == FALSE) {
    dir.create("Data/Symptoms_MK_31032025/Random_TFIDF")
  }
  if ("Random_Omics_Matrix" %in% list.files("Data/Symptoms_MK_31032025/") == FALSE) {
    dir.create("Data/Symptoms_MK_31032025/Random_Omics_Matrix")
  }
  ## Define the function for calculating the TF-IDF ##
  tfidf <- function(occurrence, diseaseswithsymptom, numberdiseases) {
    rtfidf <- occurrence * log(numberdiseases / diseaseswithsymptom)
    return(rtfidf)
  }
  ## Calculate the number of shared symptoms ##
  ini <- Sys.time()
  sympmid <- fread("Data/Symptoms_MK_31032025/Symptom_PMIDs.txt",
    stringsAsFactors = F, sep = "\t",
    header = F
  )
  colnames(sympmid) <- c("symptom", "pubmedid")
  setkey(sympmid, "symptom")
  icdpmid <- fread("Data/Symptoms_MK_31032025/ICD10_PMIDs.txt", stringsAsFactors = F, sep = "\t", header = F)
  colnames(icdpmid) <- c("icd10", "pubmedid")
  setkey(icdpmid, "icd10")
  icduniverse <- unique(icdpmid$pubmedid)
  icds <- table(icdpmid$icd10)
  symptoms <- unique(sympmid$symptom)
  set.seed(as.numeric(args[2]))
  for (z in 1:20) {
    cooccurrences <- matrix(nrow = length(icds) * length(symptoms), ncol = 5, NA)
    counter <- 0
    for (a in 1:length(icds)) {
      idicds <- sample(icduniverse, as.numeric(icds[a]))
      for (b in 1:length(symptoms)) {
        counter <- counter + 1
        idsymp <- sympmid[symptoms[b]]$pubmedid
        cooccurrences[counter, ] <- c(
          names(icds)[a], symptoms[b], length(intersect(idicds, idsymp)),
          length(idicds), length(idsymp)
        )
      }
      print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
    }
    cooccurrences <- as.data.table(cooccurrences)
    colnames(cooccurrences) <- c("icd10", "symptom", "occurrence", "n_icd10", "n_symptom")
    cooccurrences$occurrence <- as.numeric(cooccurrences$occurrence)
    ## First get the number of ICD10 associated to each symptom ##
    Ndiseasesbysymptom <- table(cooccurrences[which(cooccurrences$occurrence > 0)]$symptom)
    ## Now go disease by disease ##
    theicds <- unique(cooccurrences$icd10)
    icdswithtfidf <- c()
    for (a in 1:length(theicds)) {
      thedisease <- cooccurrences[which(cooccurrences$icd10 == theicds[a])]
      thetfidfs <- c()
      for (b in 1:length(thedisease$icd10)) {
        thevalue <- tfidf(
          thedisease$occurrence[b], Ndiseasesbysymptom[thedisease$symptom[b]],
          length(theicds)
        )
        thetfidfs <- c(thetfidfs, as.numeric(thevalue))
      }
      thedisease <- cbind(thedisease, thetfidfs)
      icdswithtfidf <- rbind(icdswithtfidf, thedisease)
      print(paste(round((a / length(theicds)) * 100, 2), "%", sep = ""))
    }
    icdswithtfidf <- icdswithtfidf[, c(1, 2, 6)]
    ## Consider only those real icd-disease associations for the fs and ifs calculations ##
    numsympassocdis <- table(cooccurrences$symptom[cooccurrences$occurrence != 0])
    pesos <- numsympassocdis[icdswithtfidf$symptom]
    ifs_f <- 1 / pesos
    ifs_f[which(cooccurrences$occurrence == 0)] <- 0
    fs_f <- pesos
    fs_f[which(cooccurrences$occurrence == 0)] <- 0
    icdswithtfidf <- cbind(icdswithtfidf, as.numeric(ifs_f), as.numeric(fs_f))
    colnames(icdswithtfidf)[3:5] <- c("tfidf", "ifs", "fs")
    ## Write the table containing the number of ICD10 - symptom occurrences with the associated TF-IDF ##
    icdswithtfidf$symptom <- tolower(icdswithtfidf$symptom)
    write.table(icdswithtfidf,
      paste("Data/Symptoms_MK_31032025/Random_TFIDF/Random_TFIDF_", as.numeric(args[2]), "_", z, ".txt",
        sep = ""
      ),
      quote = F, sep = "\t", row.names = F
    )
    ## convert them into a matrix ##
    valores <- c("tfidf", "ifs", "fs")
    for (y in 1:length(valores)) {
      assocs <- as.data.table(cbind(
        icdswithtfidf[[1]], icdswithtfidf[[2]],
        icdswithtfidf[[which(colnames(icdswithtfidf) == valores[y])]]
      ))
      assocs$V3 <- as.numeric(assocs$V3)
      colnames(assocs) <- c("icd", "omic", "value")
      ## First create a matrix with the value of each omic variable in each ICD ##
      diseases <- unique(assocs$icd)
      variables <- unique(assocs$omic)
      icdomic_matrix <- matrix(ncol = length(diseases), nrow = length(variables), 0)
      colnames(icdomic_matrix) <- diseases
      rownames(icdomic_matrix) <- variables
      ## If we have less diseases than variables ##
      if (length(diseases) <= length(variables)) {
        for (a in 1:length(diseases)) {
          icdomic_matrix[
            assocs$omic[which(assocs$icd == diseases[a])],
            diseases[a]
          ] <- assocs$value[which(assocs$icd == diseases[a])]
        }
      }
      ## If we have more diseases than variables ##
      if (length(diseases) > length(variables)) {
        for (a in 1:length(variables)) {
          icdomic_matrix[
            variables[a],
            assocs$icd[which(assocs$omic == variables[a])]
          ] <- assocs$value[which(assocs$omic == variables[a])]
        }
      }
      ## Write the generated table ##
      write.table(icdomic_matrix,
        paste("Data/Symptoms_MK_31032025/Random_Omics_Matrix/Random_TFIDF_", as.numeric(args[2]), "_", z,
          "_", valores[y], ".txt",
          sep = ""
        ),
        quote = F, sep = "\t"
      )
    }
    fin <- Sys.time()
    print(paste("generation of the random associations done in:", fin - ini))
  }
}

if (args[1] == "get_pvals_for_symptoms") {
  coords <- cbind(seq(1, 10000, 1000), seq(0, 10000, 1000)[-1])
  archivos <- list.files(
    path = "Data/Symptoms_MK_31032025/Random_similarities", pattern = "\\.txt$",
    full.names = TRUE
  )
  archivos <- archivos[grep(gsub(".txt", "", gsub("ICD10_mksymptom", "", args[2])), archivos)]
  for (a in 1:length(coords[, 1])) {
    subarch <- archivos[coords[a, 1]:coords[a, 2]]
    columnas <- lapply(subarch, function(f) fread(f, select = 3)[[1]])
    resultado <- as.data.table(columnas)
    write.table(resultado, paste("Data/Symptoms_MK_31032025/Random_",
      gsub(".txt", "", gsub("ICD10_mksymptom_", "", args[2])), "_", a, ".txt",
      sep = ""
    ),
    quote = F,
    sep = "\t", row.names = F, col.names = F
    )
    print(paste(round((a / length(coords[, 1])) * 100, 2), "%", sep = ""))
  }
}

if (args[1] == "get_pvals_for_symptoms_art_2") {
  ## using bash put together all the tables for the same weight and similarity metric ##

  ## Create a table with one column showing the real values ##

  ## Ver el numero de filas ##

  ## Ver el numero de columnas ##

  ## Cosine similarities ##
  ## frequency score ##
  ## inverse frequency score ##

  ## jaccard index ##
  ## frequency score ##
  ## inverse frequency score ##
  ## term frequency-inverse document frequency

  ## weighted jaccard index ##
  ## frequency score ##
  ## inverse frequency score ##
  ## term frequency-inverse document frequency
}

if (args[1] == "calculate_pval") {
  if ("Similarities_with_pval" %in% list.files("Similarities") == FALSE) {
    dir.create("Similarities/Similarities_with_pval")
  }
  getpval <- function(classification, input, valor, metric) {
    thefile <- paste(classification, "_", input, "_", valor, "_", metric, sep = "")
    originalnetwork <- fread(paste("Similarities/OriginalAssociations/", thefile, ".txt", sep = ""),
      stringsAsFactors = F, sep = "\t"
    )
    ## continue only if we haven't created the pvalue file yet ##
    if (paste(thefile, ".txt", sep = "") %in% list.files("Similarities/Similarities_with_pval") == F) {
      randomfiles <- list.files(paste("Similarities/RandomAssociations/", thefile, sep = ""))
      ## continue only if we have 10.000 random associations ##
      if (length(randomfiles) == 10000) {
        randommatrix <- matrix(ncol = 10000, nrow = length(originalnetwork$V1), NA)
        for (b in 1:length(randomfiles)) {
          randomnetwork <- fread(paste("Similarities/RandomAssociations/", thefile, "/", randomfiles[b],
            sep = ""
          ), stringsAsFactors = F, sep = "\t")
          randommatrix[, b] <- randomnetwork$V3
          print(paste(round((b / length(randomfiles)) * 100, 2), "%", sep = ""))
        }
        resultmatrix <- matrix(ncol = 4, nrow = length(originalnetwork$V1), NA)
        for (a in 1:length(originalnetwork$V1)) {
          thepvalup <- length(which(randommatrix[a, ] >= originalnetwork$V3[a])) / length(randommatrix[a, ])
          thepvaldown <- length(which(randommatrix[a, ] <= originalnetwork$V3[a])) / length(randommatrix[a, ])
          meandistance <- mean(randommatrix[a, ])
          sddistance <- sd(randommatrix[a, ])
          resultmatrix[a, ] <- c(thepvalup, thepvaldown, meandistance, sddistance)
          print(paste(round((a / length(originalnetwork$V1)) * 100, 2), "%", sep = ""))
        }
        resultmatrix <- cbind(originalnetwork, resultmatrix)
        colnames(resultmatrix) <- c("disease1", "disease2", metric, "pval_up", "pval_down", "mean", "sd")
        write.table(resultmatrix, paste("Similarities/Similarities_with_pval/", thefile, ".txt", sep = ""),
          quote = F, sep = "\t", row.names = F
        )
      }
      if (length(randomfiles) != 10000) {
        print(paste(thefile, "has only", length(randomfiles), "random files"))
      }
    }
    if (paste(thefile, ".txt", sep = "") %in% list.files("Similarities/Similarities_with_pval") == T) {
      print("The file has been already created")
    }
    print("Finished!")
  }
  ## get the p-values ##
  getpval(args[2], args[3], args[4], args[5])
}

if (args[1] == "calculate_fdr") {
  if ("Similarities_with_fdr" %in% list.files("Similarities") == FALSE) {
    dir.create("Similarities/Similarities_with_fdr")
  }
  getfdr <- function(classification, input, valor, metric) {
    thefile <- paste(classification, "_", input, "_", valor, "_", metric, sep = "")
    originalnetwork <- fread(paste("Similarities/Similarities_with_pval/", thefile, ".txt", sep = ""),
      stringsAsFactors = F, sep = "\t"
    )
    sortednet <- t(apply(originalnetwork[, 1:2], 1, sort))
    originalnetwork$disease1 <- sortednet[, 1]
    originalnetwork$disease2 <- sortednet[, 2]
    fdr_up <- originalnetwork$pval_up * length(originalnetwork$pval_up)
    if (length(which(fdr_up > 1)) > 0) {
      fdr_up[which(fdr_up > 1)] <- 1
    }
    fdr_down <- originalnetwork$pval_down * length(originalnetwork$pval_down)
    if (length(which(fdr_down > 1)) > 0) {
      fdr_down[which(fdr_down > 1)] <- 1
    }
    originalnetwork <- cbind(originalnetwork, fdr_up, fdr_down)
    colnames(originalnetwork)[6:7] <- c("random_mean", "random_sd")
    originalnetwork <- originalnetwork[, c(1:4, 8, 5, 9, 6, 7)]
    write.table(originalnetwork, paste("Similarities/Similarities_with_fdr/", thefile, ".txt", sep = ""),
      quote = F, sep = "\t", row.names = F
    )
    print(paste(input, "finished!"))
  }
  ## get the FDR ##
  files <- list.files("Similarities/Similarities_with_pval/")
  dones <- list.files("Similarities/Similarities_with_fdr/")
  ## run it only for those networks that have not been generated yet ##
  files <- setdiff(files, dones)
  for (a in 1:length(files)) {
    elements <- strsplit(files[a], "_")[[1]]
    getfdr(elements[1], elements[2], elements[3], gsub(".txt", "", elements[4]))
    print(paste(round((a / length(files)) * 100, 2), "%", sep = ""))
  }
}
