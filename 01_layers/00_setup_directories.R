## Create the folder structure used by the layer-construction scripts.
##
## Run once from the data folder, before anything else:
##   Rscript 00_setup_directories.R createdirectories
## and, before the permutations:
##   Rscript 00_setup_directories.R createdirectoriesforrandomassociaciones

args = commandArgs(trailingOnly = TRUE)

if (args[1] == "createdirectories") {
  if ("DiseaseName_Omics" %in% list.files("WorkFiles/") == F) {
    dir.create("WorkFiles/DiseaseName_Omics")
  }
  if ("ICD10_Omics" %in% list.files("WorkFiles/") == F) {
    dir.create("WorkFiles/ICD10_Omics")
  }
  if ("ICD10_Omics_Matrix" %in% list.files("WorkFiles/") == F) {
    dir.create("WorkFiles/ICD10_Omics_Matrix")
  }
  if ("ICD10_Networks" %in% list.files("WorkFiles/") == F) {
    dir.create("WorkFiles/ICD10_Networks")
  }
  if ("Similarities" %in% list.files() == F) {
    dir.create("Similarities")
  }
  if ("OriginalAssociations" %in% list.files("Similarities") == F) {
    dir.create("Similarities/OriginalAssociations")
  }
  if ("RandomAssociations" %in% list.files("Similarities") == F) {
    dir.create("Similarities/RandomAssociations")
  }
  if ("out" %in% list.files() == F) {
    dir.create("out")
  }
  if ("err" %in% list.files() == F) {
    dir.create("err")
  }
  if ("Plots" %in% list.files() == F) {
    dir.create("Plots")
  }
  if ("EpidemiologyOverlap" %in% list.files() == F) {
    dir.create("EpidemiologyOverlap")
  }
}

if (args[1] == "createdirectoriesforrandomassociaciones") {
  createdirectories <- function(classification, input, valor) {
    if (valor == "tvalue" || valor == "ifsd" || valor == "fsd") {
      if (paste(classification, "_", input, "_", valor, "_cosinesimilarities", sep = "") %in%
        list.files("Similarities/RandomAssociations/") == FALSE) {
        dir.create(paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
          "_cosinesimilarities",
          sep = ""
        ))
      }
    }
    if (valor != "tvalue" && valor != "ifsd" && valor != "fsd") {
      if (paste(classification, "_", input, "_", valor, "_cosinesimilarities", sep = "") %in%
        list.files("Similarities/RandomAssociations/") == FALSE) {
        dir.create(paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
          "_cosinesimilarities",
          sep = ""
        ))
      }
      if (paste(classification, "_", input, "_", valor, "_jaccardindex", sep = "") %in%
        list.files("Similarities/RandomAssociations/") == FALSE) {
        dir.create(paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
          "_jaccardindex",
          sep = ""
        ))
      }
      if (paste(classification, "_", input, "_", valor, "_weightedjaccardindex", sep = "") %in%
        list.files("Similarities/RandomAssociations/") == FALSE) {
        dir.create(paste("Similarities/RandomAssociations/", classification, "_", input, "_", valor,
          "_weightedjaccardindex",
          sep = ""
        ))
      }
    }
  }
  ## mirna ##
  createdirectories("ICD10", "miRNA", "tfidf")
  createdirectories("ICD10", "miRNA", "ifs")
  createdirectories("ICD10", "miRNA", "fs")
  ## symptom ##
  createdirectories("ICD10", "symptom", "tfidf")
  createdirectories("ICD10", "symptom", "ifs")
  createdirectories("ICD10", "symptom", "fs")
  ## symptom ##
  createdirectories("ICD10", "mksymptom", "tfidf")
  createdirectories("ICD10", "mksymptom", "ifs")
  createdirectories("ICD10", "mksymptom", "fs")
  ## gene ##
  createdirectories("ICD10", "gene", "ifs")
  createdirectories("ICD10", "gene", "fs")
  ## drug ##
  createdirectories("ICD10", "drug", "ifs")
  createdirectories("ICD10", "drug", "fs")
  ## drugchembl ##
  createdirectories("ICD10", "drugchembl", "ifs")
  createdirectories("ICD10", "drugchembl", "fs")
  ## drugchembl ##
  createdirectories("ICD10", "drugchembl2", "ifs")
  createdirectories("ICD10", "drugchembl2", "fs")
  ## metabolome ##
  createdirectories("ICD10", "metabolome", "ifs")
  createdirectories("ICD10", "metabolome", "fs")
  ## methylome1e7 ##
  createdirectories("ICD10", "methylome", "tvalue")
  createdirectories("ICD10", "methylome", "ifs")
  createdirectories("ICD10", "methylome", "fs")
  ## microbiome ##
  createdirectories("ICD10", "microbiome", "ifs")
  createdirectories("ICD10", "microbiome", "fs")
  createdirectories("ICD10", "microbiome", "ifsd")
  createdirectories("ICD10", "microbiome", "fsd")
}
