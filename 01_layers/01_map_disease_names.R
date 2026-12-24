## Map the disease names of every source database to ICD-10 three-character codes.
##
## UMLS (MRCONSO) is used to match names automatically; the remaining names are curated by hand.
## The result is the dictionary DiseaseName_ICD10_dictionary.txt, used by all later steps.
##
## Usage: Rscript 01_map_disease_names.R <step> [source]
## Steps: Loaddata, miRNA, Genes, Drugs, Symptoms, Metabolome, microbiome, methylation,
##        dictionary

library(data.table)
library(VennDiagram)
library(RColorBrewer)

args = commandArgs(trailingOnly = TRUE)

if ("Intermediate_data" %in% list.files() == FALSE) {
  dir.create("Intermediate_data")
}

if (args[1] == "Loaddata") {
  if ("Intermediate_data" %in% list.files() == FALSE) {
    dir.create("Intermediate_data")
  }
  umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
  umls$V15 <- tolower(umls$V15)
  ## Create a subtable with the ICD9s and ICD10s ##
  if ("MRCONSO_ICDs.txt" %in% list.files() == FALSE) {
    icd_ids <- unique(c(
      which(umls$V12 == "ICD9CM"), which(umls$V12 == "ICD10"),
      which(umls$V12 == "ICD10CM")
    ))
    umls_icds <- umls[icd_ids]
    write.table(umls_icds, "MRCONSO_ICDs.txt", quote = F, sep = "|", row.names = F)
  }
}

if (args[1] == "miRNA") {
  if (args[2] == "HMDD") {
    if ("Intermediate_data" %in% list.files("Data/miRNA_HMDD_20240523/") == FALSE) {
      dir.create("Data/miRNA_HMDD_20240523/Intermediate_data")
    }
    ## Get the CUIs looking for the name of the disease ##
    if (as.character(args[3]) == "1") {
      umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
      umls$V15 <- tolower(umls$V15)
      hmdd <- fread("Data/miRNA_HMDD_20240523/alldata_v4.txt", stringsAsFactors = F)
      thediseases <- unique(tolower(hmdd$disease))
      for (a in 1:length(thediseases)) {
        thegreps <- unique(umls$V1[grep(thediseases[a], umls$V15)])
        if (length(thegreps) == 0) {
          tablagreps <- cbind(thediseases[a], "")
        }
        if (length(thegreps) > 0) {
          tablagreps <- cbind(thediseases[a], thegreps)
        }
        write.table(tablagreps, "Data/miRNA_HMDD_20240523/Intermediate_data/alldata_greps.txt",
          quote = F,
          sep = "\t", row.names = F, col.names = F, append = T
        )
        thewhichs <- unique(umls$V1[which(umls$V15 == thediseases[a])])
        if (length(thewhichs) == 0) {
          tablawhichs <- cbind(thediseases[a], "")
        }
        if (length(thewhichs) > 0) {
          tablawhichs <- cbind(thediseases[a], thewhichs)
        }
        write.table(tablawhichs, "Data/miRNA_HMDD_20240523/Intermediate_data/alldata_whichs.txt",
          quote = F,
          sep = "\t", row.names = F, col.names = F, append = T
        )
        print(paste(round((a / length(thediseases) * 100), 2), "%", sep = ""))
      }
    }
    ## Get associations previously described in other tables ##
    if (as.character(args[3]) == "2") {
      ## Load the DOID - ICD10 associations downloaded from https://github.com/DiseaseOntology/HumanDiseaseOntology/blob/main/DOreports/ICD10inDO.tsv on 2024/05/23
      doid2icd10 <- read.csv2("Common_files/ICD10inDO.tsv", stringsAsFactors = F, sep = "\t")
      doid2icd10$label <- tolower(gsub("@en", "", doid2icd10$label))
      fdoid2icd10 <- doid2icd10$xrefs
      names(fdoid2icd10) <- doid2icd10$label
      ## Load the disease names ##
      hmdd <- fread("Data/miRNA_HMDD_20240523/alldata_v4.txt", stringsAsFactors = F)
      thediseases <- unique(tolower(hmdd$disease))
      ## Create a table with the associated codes ##
      name_icd10_association <- cbind(thediseases, gsub("ICD10CM:", "", fdoid2icd10[thediseases]))
      diseaseswithdois <- names(fdoid2icd10[thediseases][which(is.na(fdoid2icd10[thediseases]) == F)])
      ## Load the DOID - MeSH associations downloaded from https://github.com/DiseaseOntology/HumanDiseaseOntology/blob/main/DOreports/MESHinDO.tsv on 2024/05/23
      doid2mesh <- read.csv2("Common_files/MESHinDO.tsv", stringsAsFactors = F, sep = "\t")
      doid2mesh$label <- tolower(gsub("@en", "", doid2mesh$label))
      fdoid2mesh <- doid2mesh$xrefs
      names(fdoid2mesh) <- doid2mesh$label
      diseaseswithmesh <- names(fdoid2mesh[thediseases][which(is.na(fdoid2mesh[thediseases]) == F)])
      diseasesandmesh <- fdoid2mesh[setdiff(diseaseswithmesh, diseaseswithdois)]
      ##  MeSH - ICD10 mapping downloaded from: https://github.com/kush02/Automated-ICD10-Codes-Assignment/blob/master/MESH_ICD10_Mapping.csv on 2024/05/23
      meshtoicd <- read.csv2("Common_files/MESH_ICD10_Mapping.csv", stringsAsFactors = F, sep = ",")
      fmeshtoicd <- meshtoicd$ICD10CM_CODE
      names(fmeshtoicd) <- meshtoicd$MESH_ID
      meshandicds <- fmeshtoicd[gsub(
        "MESH:", "",
        as.character(fdoid2mesh[setdiff(diseaseswithmesh, diseaseswithdois)])
      )]
      namesmeshicds <- cbind(
        names(diseasesandmesh[which(is.na(meshandicds) == F)]),
        as.character(meshandicds[which(is.na(meshandicds) == F)])
      )
      ## Add more codes to the names ##
      for (a in 1:length(namesmeshicds[, 1])) {
        name_icd10_association[
          which(name_icd10_association[, 1] == namesmeshicds[a, 1]),
          2
        ] <- namesmeshicds[a, 2]
      }
      ## With these steps we have ICD10 codes for 348 diseases, representing 14.67% of the diseases with miRNA information ##
      colnames(name_icd10_association) <- c("disease", "icd10cm")
      rownames(name_icd10_association) <- NULL
      write.table(name_icd10_association,
        "Data/miRNA_HMDD_20240523/Intermediate_data/First_disease_icd10cm_association.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
    ## Get for each disease their corresponding ICD10 ##
    if (as.character(args[3]) == "3") {
      mrconsos <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
      if (as.character(args[4] == "1")) {
        ## Work the whichs ##
        thewhichs <- fread("Data/miRNA_HMDD_20240523/Intermediate_data/alldata_whichs.txt",
          stringsAsFactors = F, sep = "\t", header = F
        )
        thewhichs <- thewhichs[which(thewhichs$V2 != "")]
        thediseases <- unique(thewhichs$V1)
        for (a in 1:length(thediseases)) {
          ## We select the CUIs associated with the disease
          cuis <- thewhichs$V2[which(thewhichs$V1 == thediseases[a])]
          ## Get the ICD10, since several cuis can refer to the same disease, we do a loop
          icd9s <- c()
          icd10s <- c()
          for (b in 1:length(cuis)) {
            cual <- which(mrconsos$V1 == cuis[b])
            if (length(cual) > 0) {
              submat <- mrconsos[cual]
              ## ICD10 ##
              if (length(which(submat$V12 == "ICD10CM")) == 0) {
                icd10cm <- ""
              }
              if (length(which(submat$V12 == "ICD10CM")) > 0) {
                icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
              }
              if (length(which(submat$V12 == "ICD10")) == 0) {
                icd10 <- ""
              }
              if (length(which(submat$V12 == "ICD10")) > 0) {
                icd10 <- submat$V14[which(submat$V12 == "ICD10")]
              }
              icd10s <- unique(c(icd10s, icd10, icd10cm))
              if (length(which(icd10s == "")) > 0) {
                icd10s <- icd10s[-which(icd10s == "")]
              }
            }
          }
          if (length(icd10s) > 0) {
            icd10tab <- cbind(thediseases[a], icd10s)
            write.table(icd10tab, "Data/miRNA_HMDD_20240523/Intermediate_data/alldata_whichs_ICD10.txt",
              quote = F, sep = "\t", row.names = F, col.names = F, append = T
            )
          }
          print(paste("Whichs --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
        }
        print("Finished!")
      }
      if (as.character(args[4] == "2")) {
        ## Work the greps ##
        thegreps <- fread("Data/miRNA_HMDD_20240523/Intermediate_data/alldata_greps.txt",
          stringsAsFactors = F, sep = "\t", header = F
        )
        thegreps <- thegreps[which(thegreps$V2 != "")]
        thediseases <- unique(thegreps$V1)
        for (a in 1:length(thediseases)) {
          cuis <- thegreps$V2[which(thegreps$V1 == thediseases[a])]
          ## Get the ICD9 and ICD10
          icd9s <- c()
          icd10s <- c()
          for (b in 1:length(cuis)) {
            cual <- which(mrconsos$V1 == cuis[b])
            if (length(cual) > 0) {
              submat <- mrconsos[cual]
              ## ICD10 ##
              if (length(which(submat$V12 == "ICD10CM")) == 0) {
                icd10cm <- ""
              }
              if (length(which(submat$V12 == "ICD10CM")) > 0) {
                icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
              }
              if (length(which(submat$V12 == "ICD10")) == 0) {
                icd10 <- ""
              }
              if (length(which(submat$V12 == "ICD10")) > 0) {
                icd10 <- submat$V14[which(submat$V12 == "ICD10")]
              }
              icd10s <- unique(c(icd10s, icd10, icd10cm))
              if (length(which(icd10s == "")) > 0) {
                icd10s <- icd10s[-which(icd10s == "")]
              }
            }
          }
          if (length(icd10s) > 0) {
            icd10tab <- cbind(thediseases[a], icd10s)
            write.table(icd10tab, "Data/miRNA_HMDD_20240523/Intermediate_data/alldata_greps_ICD10.txt",
              quote = F, sep = "\t", row.names = F, col.names = F, append = T
            )
          }
          print(paste("Greps --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
        }
        print("Finished!")
      }
    }
    ## Check if the greps identify associations not found with the whichs ##
    if (as.character(args[3]) == "4") {
      if (as.character(args[4]) == "ICD10") {
        diseasenames <- fread("Data/miRNA_HMDD_20240523/Intermediate_data/First_disease_icd10cm_association.txt",
          stringsAsFactors = F, sep = "\t"
        )
        diseasenames[, ("new") := ""]
        diseasenames[, ("additionalwhich") := ""]
        diseasenames$icd10cm <- gsub(", ", ";", diseasenames$icd10cm)
        ## ICD 10 ##
        ## Whichs ##
        thewhichs10 <- fread("Data/miRNA_HMDD_20240523/Intermediate_data/alldata_whichs_ICD10.txt",
          stringsAsFactors = F, sep = "\t", header = F
        )
        uniquethewhichs10 <- unique(thewhichs10$V1)
        ## Since we might have found several ICD10cm por the same disease we are going to put them together separated by a "-"
        mergedunique <- c()
        for (a in 1:length(uniquethewhichs10)) {
          if (length(which(thewhichs10$V1 == uniquethewhichs10[a])) == 1) {
            mergedunique <- rbind(mergedunique, thewhichs10[which(thewhichs10$V1 == uniquethewhichs10[a])])
          }
          if (length(which(thewhichs10$V1 == uniquethewhichs10[a])) > 1) {
            reduced <- unique(substring(thewhichs10$V2[which(thewhichs10$V1 == uniquethewhichs10[a])], 1, 3))
            if (length(reduced) == 1) {
              cduced <- cbind(uniquethewhichs10[a], reduced)
              colnames(cduced) <- c("V1", "V2")
              mergedunique <- rbind(mergedunique, cduced)
            }
            if (length(reduced) > 1) {
              reduced <- paste(reduced, collapse = "-")
              cduced <- cbind(uniquethewhichs10[a], reduced)
              colnames(cduced) <- c("V1", "V2")
              mergedunique <- rbind(mergedunique, cduced)
            }
          }
        }
        ## Now we are going to complete the original table with the whichs ##
        for (a in 1:length(mergedunique$V1)) {
          if (length(which(diseasenames$disease == mergedunique$V1[a])) > 0) {
            if (length(which(is.na(diseasenames[which(diseasenames$disease == mergedunique$V1[a])]$icd10cm))) > 0) {
              diseasenames[which(diseasenames$disease == mergedunique$V1[a])]$icd10cm <- mergedunique$V2[a]
              diseasenames[which(diseasenames$disease == mergedunique$V1[a])]$new <- "which"
            }
            if (length(which(is.na(diseasenames[which(diseasenames$disease == mergedunique$V1[a])]$icd10cm))) == 0) {
              diseasenames[which(diseasenames$disease == mergedunique$V1[a])]$additionalwhich <- mergedunique$V2[a]
            }
          }
        }
        ## Add a fifth column were we are going to put just one code per disease if possible ##
        ## First start with the codes extracted from DOID ##
        diseasenames[, ("threedigits") := diseasenames$icd10cm]
        splited <- strsplit(diseasenames$threedigits[grep(";", diseasenames$threedigits)], ";")
        simplified <- c()
        for (a in 1:length(splited)) {
          simplified <- c(simplified, paste(unique(substring(splited[[a]], 1, 3)), collapse = "-"))
        }
        diseasenames$threedigits[grep(";", diseasenames$threedigits)] <- simplified
        ## Now with the rest, manual curation ##
        diseasenames[grep("-", diseasenames$threedigits), c(1, 5)]
        ## When we have doubts we choose the most general one, for example, for depression we choose depressive episode instead of major depression,
        ## or for cartilage diseases we choose "Other disorders of cartilage" instead of "Other juvenile osteochondrosis"
        ## Similarly, some times we get to terms but one is included into the "excludes" at ICD10Data.com
        ## If the name directly matches the name of a combination of codes we keep it (Metabolic disorders is the name of the category E70-E88)
        ## If we are not sure we leave both names, and if one of them doesn't make sense and the other one is general we keep the general ##
        diseasenames[grep("-", diseasenames$threedigits)]$threedigits <- c(
          "M19-M15", "F32", "J80", "M94", "E08-E13", "I25", "M60-M63", "K70-76", "I42", "I60-I69",
          "N28", "E00-E07", "E70-E88", "G00-G99", "I63", "K30", "B35-B49", "I25", "F30-F39", "J00",
          "M35", "D68", "O03", "D50", "B34", "H20-H30", "M26", "N52", "C85", "I21-I22",
          "M89", "N40-N53", "G95", "I35", "P78", "S00-S09", "N64", "R06", "E03", "A64",
          "K40-K46", "I20-I25", "T59", "R09", "K64", "A79", "E40-E46", "K63", "D47", "J00-J98",
          "N28", "H11", "Q05", "G62", "C00-D49", "G93", "K65-K66", "R82", "K00-K92", "K60", "A18"
        )
        ## Those those without a "-" select the first 3 digits ##
        diseasenames$threedigits[setdiff(
          1:length(diseasenames$disease),
          sort(unique(c(
            which(is.na(diseasenames$threedigits)),
            grep(
              "-",
              diseasenames$threedigits
            )
          )))
        )] <- substring(
          diseasenames$threedigits[setdiff(
            1:length(diseasenames$disease),
            sort(unique(c(which(is.na(diseasenames$threedigits)), grep("-", diseasenames$threedigits))))
          )], 1,
          3
        )
        write.table(diseasenames, "Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )

        ## Greps ##
        thegreps10 <- fread("Data/miRNA_HMDD_20240523/Intermediate_data/alldata_greps_ICD10.txt",
          stringsAsFactors = F, sep = "\t", header = F
        )
        thegreps10diseases <- unique(thegreps10$V1)
        greps10_1to1 <- c()
        for (a in 1:length(thegreps10diseases)) {
          qwhich <- thegreps10$V2[which(thegreps10$V1 == thegreps10diseases[a])]
          theqwhich <- unique(substring(qwhich, 1, 3))
          if (length(theqwhich) > 1) {
            theqwhich <- paste(theqwhich, collapse = ";")
          }
          greps10_1to1 <- rbind(greps10_1to1, c(thegreps10diseases[a], theqwhich, "not-exact"))
        }

        ## Are the greps adding new diseases?
        newdiseases <- setdiff(
          greps10_1to1[, 1],
          diseasenames$disease[which(is.na(diseasenames$threedigits) == F)]
        )

        greps10_1to1 <- as.data.table(greps10_1to1)
        setkey(greps10_1to1, "V1")
        pnewgreps10 <- greps10_1to1[newdiseases]
        ## Manually curate this set ##
        write.table(pnewgreps10, "Data/miRNA_HMDD_20240523/Intermediate_data/alldata_new_greps_ICD10.txt",
          quote = F, sep = "\t", row.names = F, col.names = F
        )
        pnewgreps10[201:205, c(1, 2)]
        dim(pnewgreps10)
        ## How we code the mappings of the codes identified using grep:
        ## If the code identified with grep is correct --> correct
        ## If the code is among the codes identified --> manually-selected
        ## If none of the codes is the selected one --> manually-corrected
        codigos <- c(
          "C16-D13", "C74", "C50-D24", "C18-D12", "C56-D27", "C73-D34", "C71", "C61-D29", "S27", "D26-C54",
          "C15-D13", "M62", "M51", "C15", "C43", "C62-D29", "-", "-", "C25", "L40",
          "-", "C32-D38", "B15", "-", "N97", "F43", "C71-D49", "-", "-", "R09", "E83", "R99", "J45", "B17",
          "C23-D13", "J46", "-", "I42", "-", "-",
          "-", "C26-D13", "C85", "C84-C86", "E11", "I73", "-", "-", "C18-D12", "C75-D35", "-", "-", "-",
          "E79", "G40", "-", "E88", "R86", "-", "-",
          "D82", "-", "K52", "N61", "-", "E78", "-", "Q61", "-", "H35", "G89", "N71", "C74-D35", "G31", "H34",
          "C60-D29", "C17-D13", "M85", "-", "I42",
          "-", "-", "K06", "-", "L93", "-", "-", "-", "I21", "H25", "H90", "-", "C25", "-", "M75", "-", "-",
          "M10", "-", "H35",
          "-", "C91", "-", "F84", "-", "M41", "-", "G37", "C61", "-", "-", "N93", "G11", "-", "I77", "-",
          "G23", "J44", "L92", "E04",
          "H35", "-", "-", "M30-M36", "-", "G62-G72", "C16", "-", "E76", "D59", "-", "-", "N85", "-", "-",
          "K31", "M26", "E59", "D76", "C44-D23",
          "F78", "F82", "I25", "L97", "D18", "L81", "-", "E22", "D44", "E78", "J98", "-", "N30", "-", "-",
          "M31", "C72-D33", "R96", "K00-K14", "J39",
          "C53-D06", "-", "-", "C37-D15", "K80", "-", "M65", "F70-F79", "M27", "-", "M51", "-", "-", "H35",
          "B44", "-", "K12", "B96", "E76", "H44",
          "-", "-", "G04", "-", "T84", "R63", "-", "Z92", "-", "C72-D33", "-", "M62", "-", "-", "-", "K09",
          "G06", "G57", "-", "-",
          "-", "M27", "C71", "O36", "I83"
        )
        pnewgreps10$V2 <- codigos
        seleccion <- c(
          "not-exact", "manually-corrected", "not-exact", "not-exact", "not-exact", "not-exact",
          "manually-corrected", "not-exact", "not-exact", "not-exact", "not-exact", "manually-corrected",
          "correct", "manually-corrected", "manually-selected", "not-exact", "not-exact", "not-exact",
          "correct", "correct",
          "not-exact", "not-exact", "manually-selected", "not-exact", "correct", "correct", "not-exact",
          "not-exact", "not-exact", "correct", "manually-corrected", "manually-selected", "correct",
          "manually-selected", "not-exact", "correct", "not-exact", "correct", "not-exact", "not-exact",
          "not-exact", "not-exact", "manually-corrected", "not-exact", "manually-selected",
          "manually-selected", "not-exact", "not-exact", "not-exact", "not-exact", "not-exact",
          "not-exact", "not-exact", "correct", "manually-selected", "not-exact", "correct",
          "manually-corrected", "not-exact", "not-exact",
          "correct", "not-exact", "correct", "manually-selected", "not-exact", "manually-selected",
          "not-exact", "manually-corrected", "not-exact", "manually-selected", "manually-selected",
          "manually-corrected", "not-exact", "correct", "correct", "not-exact", "not-exact",
          "manually-corrected", "not-exact", "correct",
          "not-exact", "not-exact", "correct", "not-exact", "correct", "not-exact", "not-exact", "not-exact",
          "manually-selected", "correct", "correct", "not-exact", "correct", "not-exact",
          "manually-selected", "not-exact", "not-exact", "manually-corrected", "not-exact",
          "manually-corrected",
          "not-exact", "manually-corrected", "not-exact", "correct", "not-exact", "correct", "not-exact",
          "manually-selected", "manually-corrected", "not-exact", "not-exact", "manually-corrected",
          "correct", "not-exact", "manually-selected", "not-exact", "correct", "manually-corrected",
          "manually-corrected", "manually-selected",
          "manually-selected", "not-exact", "not-exact", "not-exact", "not-exact", "not-exact",
          "manually-corrected", "not-exact", "manually-selected", "correct", "not-exact", "not-exact",
          "correct", "not-exact", "not-exact", "manually-corrected", "correct", "correct",
          "manually-selected", "not-exact",
          "manually-corrected", "manually-corrected", "correct", "manually-corrected", "manually-corrected",
          "manually-selected", "not-exact", "correct", "manually-corrected", "correct",
          "manually-corrected", "not-exact", "correct", "not-exact", "not-exact", "correct", "not-exact",
          "manually-corrected", "not-exact", "manually-corrected",
          "not-exact", "not-exact", "not-exact", "not-exact", "correct", "not-exact", "manually-selected",
          "not-exact", "correct", "not-exact", "correct", "not-exact", "not-exact", "correct", "correct",
          "not-exact", "manually-selected", "correct", "correct", "manually-selected",
          "not-exact", "not-exact", "manually-selected", "not-exact", "correct", "manually-selected",
          "not-exact", "correct", "not-exact", "not-exact", "not-exact", "manually-selected", "not-exact",
          "not-exact", "not-exact", "manually-selected", "correct", "correct", "not-exact", "not-exact",
          "not-exact", "correct", "manually-corrected", "manually-selected", "correct"
        )
        pnewgreps10$V3 <- seleccion
        length(codigos)
        length(seleccion)
        ## Write the table again ##
        write.table(pnewgreps10, "Data/miRNA_HMDD_20240523/Intermediate_data/alldata_new_greps_ICD10.txt",
          quote = F, sep = "\t", row.names = F, col.names = F
        )
        ## Add the new recovered terms to the translation table ##
        diseasenames <- fread("Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        thegreps10 <- fread("Data/miRNA_HMDD_20240523/Intermediate_data/alldata_new_greps_ICD10.txt",
          stringsAsFactors = F, sep = "\t", header = F
        )
        thegreps10 <- thegreps10[-which(thegreps10$V3 == "not-exact")]

        for (a in 1:length(thegreps10$V1)) {
          indice <- which(diseasenames$disease == thegreps10$V1[a])
          diseasenames$icd10cm[indice] <- thegreps10$V2[a]
          diseasenames$threedigits[indice] <- thegreps10$V2[a]
          diseasenames$new[indice] <- paste("grep", thegreps10$V3[a], sep = "-")
        }
        write.table(diseasenames, "Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )
      }
    }
    ## Plot the summary of the overlap ## Old ##
    if (as.character(args[3]) == "5") {
      summaryresults <- cbind(
        "miRNA", "HMDD", length(which(is.na(diseasenames$threedigits))),
        length(diseasenames$threedigits), paste(round((1297 / 2372) * 100, 2), "%", sep = ""),
        length(unique(diseasenames$threedigits))
      )
      colnames(summaryresults) <- c(
        "omic", "database", "recovered_diseases", "total_diseases", "percentage",
        "icd10"
      )
      write.table(summaryresults, "Summary_diseases_translated_to_icd10cm.txt",
        quote = F, sep = "\t",
        row.names = F
      )
    }
    ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ## The dictionary had: miRNA, DisGeNET and Ruiz2021 ##
    if (as.character(args[3]) == "6") {
      diseasenames <- fread("Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      if (dim(diseasenames)[2] == 5) {
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        dictio <- dictionary$icd10
        names(dictio) <- dictionary$disease
        dictiosource <- dictionary$source
        names(dictiosource) <- dictionary$disease
        newterms <- dictio[intersect(
          dictionary$disease,
          setdiff(diseasenames$disease, diseasenames$disease[which(nchar(diseasenames$threedigits) == 3)])
        )]
        newsources <- dictiosource[intersect(
          dictionary$disease,
          setdiff(diseasenames$disease, diseasenames$disease[which(nchar(diseasenames$threedigits) == 3)])
        )]
        indices <- c()
        for (a in 1:length(newterms)) {
          indices <- c(indices, which(diseasenames$disease == names(newterms)[a]))
          diseasenames$threedigits[which(diseasenames$disease == names(newterms)[a])] <- as.character(newterms[a])
        }
        diseasenames <- cbind(diseasenames, NA)
        diseasenames$V2[indices] <- as.character(newsources)
        colnames(diseasenames)[6] <- "addedfromdictionary"
        write.table(diseasenames, "Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )
      }
    }
    ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ## After including Symptoms
    if (as.character(args[3]) == "7") {
      diseasenames <- fread("Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      if (dim(diseasenames)[2] == 6) {
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        dictio <- dictionary$icd10
        names(dictio) <- dictionary$disease
        dictiosource <- dictionary$source
        names(dictiosource) <- dictionary$disease
        newterms <- dictio[intersect(
          dictionary$disease,
          setdiff(diseasenames$disease, diseasenames$disease[which(nchar(diseasenames$threedigits) == 3)])
        )]
        newsources <- dictiosource[intersect(
          dictionary$disease,
          setdiff(diseasenames$disease, diseasenames$disease[which(nchar(diseasenames$threedigits) == 3)])
        )]
        indices <- c()
        for (a in 1:length(newterms)) {
          indices <- c(indices, which(diseasenames$disease == names(newterms)[a]))
          diseasenames$threedigits[which(diseasenames$disease == names(newterms)[a])] <- as.character(newterms[a])
        }
        diseasenames$addedfromdictionary[indices] <- as.character(newsources)
        write.table(diseasenames, "Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )
      }
    }
  }

  if (args[2] == "miR2Disease") {
    ## There are some disease-miRNA associations that can be added from miR2Disease database ##
    doid2icd10 <- read.csv2("miRNA_miR2Disease_20220711/ICD10inDO.tsv", stringsAsFactors = F, sep = "\t")
    doid2icd10$label <- gsub("@en", "", tolower(doid2icd10$label))
    icdcodes <- c(doid2icd10$xrefs)
    names(icdcodes) <- doid2icd10$label
    diseaselist <- read.csv2("miRNA_miR2Disease_20220711/diseaseList.txt", stringsAsFactors = F, sep = "\t")
    allentries <- read.csv2("miRNA_miR2Disease_20220711/AllEntries.txt",
      stringsAsFactors = F, sep = "\t",
      header = F
    )

    ## ICD codes for the new diseases ##
    icdcodes[setdiff(tolower(unique(allentries$V2)), diseasenames$disease)]
  }
}

if (args[1] == "Genes") {
  if (args[2] == "DISEASES_2_0") {
    ## Fil doesn't have ICD codes while full it has them ##
    ## Knowledge ##
    knowledge_full <- fread("Data/OtherLayers/Genes_Diseases2.0_20240525/human_disease_knowledge_full.tsv",
      stringsAsFactors = F, sep = "\t"
    )
    knowledge_icd10 <- gsub("ICD10:", "", unique(knowledge_full$V3[grep("ICD", knowledge_full$V3)]))
    knowledge_three_icd10 <- knowledge_icd10[which(nchar(knowledge_icd10) == 3)]

    ## Experiments ##
    ## Fil doesn't have ICD codes while full it has them ##
    experiment_full <- fread("Data/OtherLayers/Genes_Diseases2.0_20240525/human_disease_experiments_full.tsv",
      stringsAsFactors = F, sep = "\t"
    )
    experiment_icd10 <- gsub("ICD10:", "", unique(experiment_full$V3[grep("ICD", experiment_full$V3)]))
    experiment_three_icd10 <- experiment_icd10[which(nchar(experiment_icd10) == 3)]

    ## Text-mining ##
    ## Fil doesn't have ICD codes while full it has them ##
    textmining_full <- fread("Data/OtherLayers/Genes_Diseases2.0_20240525/human_disease_textmining_full.tsv",
      stringsAsFactors = F, sep = "\t"
    )
    textmining_icd10 <- gsub("ICD10:", "", unique(textmining_full$V3[grep("ICD", textmining_full$V3)]))
    textmining_three_icd10 <- textmining_icd10[which(nchar(textmining_icd10) == 3)]

    ## Information overlap ##
    myCol <- brewer.pal(3, "Pastel2")
    futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
    venn.diagram(
      main = "Shared diseases, ICD10 (3 digits)",
      x = list(experiment_three_icd10, knowledge_three_icd10, textmining_three_icd10),
      category.names = c("experiment", "knowledge", "text-mining"),
      filename = "Data/OtherLayers/Genes_Diseases2.0_20240525/VennDiagram_sources.png", output = TRUE,
      imagetype = "png", fill = myCol
    )

    length(experiment_three_icd10)
    length(knowledge_three_icd10)
    length(textmining_three_icd10)
    length(unique(c(experiment_three_icd10, knowledge_three_icd10)))
  }
  if (args[2] == "DisGeNET") {
    ## Get the ICD10 codes for the CUIs provided by DisGeNET ##
    if (args[3] == "1") {
      umlsicd <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
      setkey(umlsicd, "V1")
      disgenet <- fread("Data/Genes_DisGeNET_20230113/curated_gene_disease_associations.tsv",
        stringsAsFactors = F, sep = "\t"
      )
      disgenetnames <- disgenet$diseaseName
      names(disgenetnames) <- disgenet$diseaseId
      cuis <- unique(disgenet$diseaseId)
      matriz <- cbind(cuis, NA)
      for (a in 1:length(cuis)) {
        subtab <- umlsicd[cuis[a]]
        if (length(which(subtab$V12 == "ICD10CM")) > 0) {
          matriz[a, 2] <- paste(subtab[which(subtab$V12 == "ICD10CM")]$V14, collapse = ";")
        }
        print(paste(round((a / length(cuis)) * 100, 2), "%", sep = ""))
      }
      ## Put only three digitis ##
      threedigits <- rep(NA, length(matriz[, 1]))
      for (a in 1:length(matriz[, 1])) {
        if (is.na(matriz[a, 2]) == F) {
          threedigits[a] <- paste(unique(substring(strsplit(matriz[a, 2], ";")[[1]], 1, 3)), collapse = ";")
        }
      }
      matriz <- cbind(matriz, threedigits)
      colnames(matriz) <- c("CUI", "ICD10", "threedigits")
      ## Check those with more than one ICD10 code ##
      submat <- matriz[grep(";", matriz[, 3]), ]
      subname <- c()
      for (a in 1:length(submat[, 1])) {
        subname <- c(subname, paste(unique(disgenet$diseaseName[which(disgenet$diseaseId == submat[a, 1])]),
          collapse = "---"
        ))
      }
      submat2 <- cbind(subname, submat)
      codes <- c("F32", "F32", "I25", "I70", "Q65;Q79", "F30;F39", "G00;G98", "M15;M19", "")

      codigs <- rep(NA, length(subname))
      for (a in 1:length(subname)) {
        if (length(diseasenames$threedigits[which(diseasenames$disease == tolower(subname[a]))]) > 0) {
          codigs[a] <- diseasenames$threedigits[which(diseasenames$disease == tolower(subname[a]))]
        }
      }
      diseasenames$threedigits[which(diseasenames$disease == tolower(subname[9]))]
      subnames <- cbind(subname, submat, codigs)
      codigs[which(is.na(codigs))] <- c(
        "F32", "I25", "Q65-Q79", "G00-G99", "M15;M19", "Q00-Q07", "N05", "G72", "N12", "N00-N08",
        "C64-C68", "D84", "Q37", "F24", "M13", "G62", "D47;D89;Q82", "I24", "M12", "I77",
        "H47", "Q30-Q34", "G04", "H27"
      )
      matriz[grep(";", matriz[, 3]), 3] <- codigs
      matriz <- as.data.table(matriz)
      write.table(matriz, "Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
        quote = F, sep = "\t",
        row.names = F
      )
      ## Add the name of the diseases ##
      matriz <- cbind(tolower(as.character(disgenetnames[matriz$CUI])), matriz)
      colnames(matriz)[1] <- "disease"
      write.table(matriz, "Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
        quote = F, sep = "\t",
        row.names = F
      )
    }
    ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ## The dictionary had: miRNA, DisGeNET and Ruiz2021 ##
    if (args[3] == "2") {
      disgenet <- fread("Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      if (dim(disgenet)[2] == 4) {
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        dictio <- dictionary$icd10
        names(dictio) <- dictionary$disease
        dictiosource <- dictionary$source
        names(dictiosource) <- dictionary$disease
        newterms <- dictio[intersect(
          dictionary$disease,
          setdiff(disgenet$disease, disgenet$disease[which(nchar(disgenet$threedigits) == 3)])
        )]
        newsources <- dictiosource[intersect(
          dictionary$disease,
          setdiff(disgenet$disease, disgenet$disease[which(nchar(disgenet$threedigits) == 3)])
        )]
        indices <- c()
        for (a in 1:length(newterms)) {
          indices <- c(indices, which(disgenet$disease == names(newterms)[a]))
          disgenet$threedigits[which(disgenet$disease == names(newterms)[a])] <- as.character(newterms[a])
        }
        disgenet <- cbind(disgenet, NA)
        disgenet$V2[indices] <- as.character(newsources)
        colnames(disgenet)[5] <- "addedfromdictionary"
        write.table(disgenet, "Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )
      }
    }
    ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ## After including Symptoms
    if (args[3] == "3") {
      disgenet <- fread("Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      if (dim(disgenet)[2] == 5) {
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        dictio <- dictionary$icd10
        names(dictio) <- dictionary$disease
        dictiosource <- dictionary$source
        names(dictiosource) <- dictionary$disease
        newterms <- dictio[intersect(
          dictionary$disease,
          setdiff(disgenet$disease, disgenet$disease[which(nchar(disgenet$threedigits) == 3)])
        )]
        newsources <- dictiosource[intersect(
          dictionary$disease,
          setdiff(disgenet$disease, disgenet$disease[which(nchar(disgenet$threedigits) == 3)])
        )]
        indices <- c()
        for (a in 1:length(newterms)) {
          indices <- c(indices, which(disgenet$disease == names(newterms)[a]))
          disgenet$threedigits[which(disgenet$disease == names(newterms)[a])] <- as.character(newterms[a])
        }
        disgenet$addedfromdictionary[indices] <- as.character(newsources)
        write.table(disgenet, "Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )
      }
    }
  }
  if (args[2] == "VennDiagram") {
    ## Venn diagram between DISEASES 2.0 and DisGeNET ##
    myCol <- brewer.pal(4, "Pastel2")
    futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
    venn.diagram(
      main = "Shared diseases, ICD10 (3 digits)",
      x = list(
        experiment_three_icd10, knowledge_three_icd10, textmining_three_icd10,
        unique(matriz[which(nchar(matriz$threedigits) == 3), ]$threedigits)
      ),
      category.names = c("experiment", "knowledge", "text-mining", "DisGeNET"),
      filename = "VennDiagram_Genes_sources.png", output = TRUE, imagetype = "png", fill = myCol
    )
  }
}

if (args[1] == "Drugs") {
  ## This is the list of approved drugs extracted from Supplementary Data 6 from https://www.nature.com/articles/s41467-021-21770-8#Sec37 ##
  ## Authors filtered approved drug–disease treatment pairs to only include drugs with at least one known target in DrugBank or the Drug Repurposing Hub and
  ## diseases with at least one associated gene in the curated version of DisGeNet as these are the only drugs and diseases that the multiscale interactome represents
  if (args[2] == "DrugsRuiz") {
    ## Get for each disease their corresponding ICD10 ##
    if (as.character(args[3]) == "1") {
      mrconsos <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
      drugs <- read.csv2("Data/OtherLayers/Drugs_Ruiz2021/41467_2021_21770_MOESM8_ESM.csv",
        stringsAsFactors = F, sep = ";"
      )
      thediseases <- unique(drugs$indication)
      for (a in 1:length(thediseases)) {
        ## We select the CUIs associated with the disease
        cuis <- thediseases[a]
        ## Get the ICD10, since several cuis can refer to the same disease, we do a loop
        icd10s <- c()
        cual <- which(mrconsos$V1 == cuis)
        if (length(cual) > 0) {
          submat <- mrconsos[cual]
          ## ICD10 ##
          if (length(which(submat$V12 == "ICD10CM")) == 0) {
            icd10cm <- ""
          }
          if (length(which(submat$V12 == "ICD10CM")) > 0) {
            icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
          }
          if (length(which(submat$V12 == "ICD10")) == 0) {
            icd10 <- ""
          }
          if (length(which(submat$V12 == "ICD10")) > 0) {
            icd10 <- submat$V14[which(submat$V12 == "ICD10")]
          }
          icd10s <- unique(c(icd10s, icd10, icd10cm))
          if (length(which(icd10s == "")) > 0) {
            icd10s <- icd10s[-which(icd10s == "")]
          }
        }
        if (length(icd10s) > 0) {
          icd10tab <- cbind(thediseases[a], icd10s)
          write.table(icd10tab, "Intermediate_data/Drugs_Ruiz2021_alldata_whichs_ICD10.txt",
            quote = F,
            sep = "\t", row.names = F, col.names = F, append = T
          )
        }
        print(paste("Whichs --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
      }
    }
    ## Add miRNA and metabolome dictionaries ##
    if (as.character(args[3]) == "2") {
      ## ICD 10 ##
      ## load cui - diseasename associations ##
      drugs <- read.csv2("Data/OtherLayers/Drugs_Ruiz2021/41467_2021_21770_MOESM8_ESM.csv",
        stringsAsFactors = F, sep = ";"
      )
      if (length(which(duplicated(drugs[, 3:4]))) > 0) {
        drugs <- drugs[-which(duplicated(drugs[, 3:4])), 3:4]
      }
      disname <- drugs$indication_name
      names(disname) <- drugs$indication
      ## load the cui - icd associations
      directlymatched <- fread("Intermediate_data/Drugs_Ruiz2021_alldata_whichs_ICD10.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      diseases <- unique(directlymatched$V1)
      onetoonedirectlymatched <- c()
      for (a in 1:length(diseases)) {
        cuales <- which(directlymatched$V1 == diseases[a])
        enfs <- directlymatched$V2[cuales]
        ## To verify that no . preceeds a - ##
        if (length(intersect(grep("\\.", enfs), grep("-", enfs))) > 0) {
          print(paste(a, ":", sep = ""))
          print(enfs)
        }
        enfs <- unique(gsub("\\..+", "", enfs))
        onetoonedirectlymatched <- rbind(onetoonedirectlymatched, c(diseases[a], paste(enfs, collapse = ";")))
      }
      ## Those having a range of diseases ##
      ## Load previously generated disease-ICD associations ##
      mirna10 <- read.csv2("Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      colnames(mirna10) <- c("Name", "ICD10")
      mirna10 <- mirna10[which(nchar(mirna10$threedigits) == 3), c(1, 5)]
      metab10 <- read.csv2("Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      previousdiseases <- rbind(mirna10, metab10)
      if (length(which(duplicated(previousdiseases))) > 0) {
        previousdiseases <- previousdiseases[-which(duplicated(previousdiseases)), ]
      }
      ## diseases with several icds ##
      dim(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ])
      ## get the name associated to each cui ##
      thenames <- tolower(as.character(disname[onetoonedirectlymatched[grep(
        "-",
        onetoonedirectlymatched[, 2]
      ), 1]]))
      intersect(thenames, tolower(previousdiseases$Name))
      previousdiseases$ICD10[which(previousdiseases$Name == "osteoarthritis")]
      previousdiseases$ICD10[which(previousdiseases$Name == "glaucoma")]
      cbind(thenames, onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), 2])[11:16, ]
      onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), 2] <- c(
        "C50", "E10-E14", "E40-E46", "I10", "M19", "H40", "N10-N11", "A15-A19", "A79", "D86",
        "M30-M36", "I67", "N20-N23", "N19", "G72", "I25"
      )
      ## Those with duplicated codes ##
      dim(onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), ])
      ## get the name associated to each cui ##
      thenames <- tolower(as.character(disname[onetoonedirectlymatched[grep(
        ";",
        onetoonedirectlymatched[, 2]
      ), 1]]))
      intersect(thenames, tolower(previousdiseases$Name))
      previousdiseases$ICD10[which(previousdiseases$Name == "myocardial infarction")]
      previousdiseases$ICD10[which(previousdiseases$Name == "atherosclerosis")]
      previousdiseases$ICD10[which(previousdiseases$Name == "stroke")]
      previousdiseases$ICD10[which(previousdiseases$Name == "arthritis")]
      previousdiseases$ICD10[which(previousdiseases$Name == "myositis")]
      previousdiseases$ICD10[which(previousdiseases$Name == "cardiomyopathy")]
      previousdiseases$ICD10[which(previousdiseases$Name == "mastocytosis")]
      cbind(thenames, onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), 2])[11:16, ]

      simplificados <- c(
        "D47", "I21", "I24", "C85", "I70", "I63", "N52", "F32", "K64", "M19",
        "M60", "L26", "N05", "I42", "D47", ""
      )
      length(simplificados)
      onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), 2] <- simplificados
      ## Together before removing the diseases associated to more than con ICD10 code ##
      together_pre <- cbind(as.character(disname[onetoonedirectlymatched[, 1]]), onetoonedirectlymatched[, 2])
      colnames(together_pre) <- c("Name", "ICD10")
      write.table(together_pre, "Intermediate_data/Drugs_Ruiz2021_beforeremovingdoubleassociations.txt",
        quote = F, sep = "\t", row.names = F
      )
      ## If there are still diseases with more than con ICD10 code remove them ##
      if (length(grep("-", onetoonedirectlymatched[, 2])) > 0) {
        onetoonedirectlymatched <- onetoonedirectlymatched[-grep("-", onetoonedirectlymatched[, 2]), ]
      }
      together <- cbind(
        as.character(disname[onetoonedirectlymatched[, 1]]), onetoonedirectlymatched[, 2],
        onetoonedirectlymatched[, 1]
      )
      colnames(together) <- c("Name", "ICD10", "CUI")
      ## Save the disease name table ##
      write.table(together, "Data/OtherLayers/Drugs_Ruiz2021/DiseaseNameICD10.txt",
        quote = F, sep = "\t",
        row.names = F
      )
    }
    ## Check if we can recoved more diseases ##
    if (as.character(args[3]) == "3") {
      alldiseases <- fread("Data/OtherLayers/Drugs_Ruiz2021/41467_2021_21770_MOESM8_ESM.csv",
        stringsAsFactors = F, sep = ";"
      )
      knowndiseases <- fread("Data/OtherLayers/Drugs_Ruiz2021/DiseaseNameICD10.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      lostcuis <- setdiff(alldiseases$indication, knowndiseases$CUI)
      lostnames <- setdiff(alldiseases$indication_name, knowndiseases$Name)
      mirna <- fread("Data/miRNA_HMDD_20240523/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      submirna <- mirna[which(nchar(mirna$threedigits) == 3), c(1, 5)]
      transmirna <- submirna$threedigits
      names(transmirna) <- submirna$disease
      disgenet <- fread("Data/Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      disgenet <- disgenet[which(nchar(disgenet$threedigits) == 3), c(1, 3)]
      transdisgenet <- disgenet$threedigits
      names(transdisgenet) <- disgenet$CUI
      newassociations <- cbind(lostnames, transdisgenet[lostcuis], transmirna[lostnames])
      addnewassociations <- newassociations[-intersect(
        which(is.na(newassociations[, 2])),
        which(is.na(newassociations[, 3]))
      ), ]
      nameicdcorresp <- rbind(
        addnewassociations[setdiff(
          which(is.na(addnewassociations[, 2]) == F),
          which(is.na(addnewassociations[, 3]) == F)
        ), 1:2],
        addnewassociations[which(is.na(addnewassociations[, 3]) == F), c(1, 3)]
      )
      thecuis <- c()
      for (a in 1:length(nameicdcorresp[, 1])) {
        thecuis <- c(
          thecuis,
          unique(alldiseases$indication[which(alldiseases$indication_name == nameicdcorresp[a, 1])])
        )
      }
      newicds <- cbind(nameicdcorresp, thecuis)
      colnames(newicds) <- colnames(knowndiseases)
      knowndiseases <- rbind(knowndiseases, newicds)
      write.table(knowndiseases, "Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
    ## Add NAs in the dictionary to be able to add new diseases that might have been lost in previus steps ##
    if (as.character(args[3]) == "4") {
      alldiseases <- fread("Data/OtherLayers/Drugs_Ruiz2021/41467_2021_21770_MOESM8_ESM.csv",
        stringsAsFactors = F, sep = ";"
      )
      transdis <- alldiseases$indication
      names(transdis) <- alldiseases$indication_name
      diseasenames <- fread("Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
        stringsAsFactors = F, sep = "\t"
      )
      newdiseases <- setdiff(alldiseases$indication_name, diseasenames$Name)
      notknown <- cbind(newdiseases, NA, as.character(transdis[newdiseases]))
      colnames(notknown) <- colnames(diseasenames)
      thediseases <- rbind(diseasenames, notknown)
      write.table(thediseases, "Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
    ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ## The dictionary had: miRNA, DisGeNET and Ruiz2021 ##
    if (as.character(args[3]) == "5") {
      diseasenames <- fread("Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
        stringsAsFactors = F, sep = "\t"
      )
      if (dim(diseasenames)[2] == 3) {
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        dictio <- dictionary$icd10
        names(dictio) <- dictionary$disease
        dictiosource <- dictionary$source
        names(dictiosource) <- dictionary$disease
        newterms <- dictio[intersect(
          dictionary$disease,
          tolower(setdiff(diseasenames$Name, diseasenames$Name[which(nchar(diseasenames$ICD10) == 3)]))
        )]
        newsources <- dictiosource[intersect(
          dictionary$disease,
          tolower(setdiff(diseasenames$Name, diseasenames$Name[which(nchar(diseasenames$ICD10) == 3)]))
        )]
        indices <- c()
        for (a in 1:length(newterms)) {
          indices <- c(indices, which(tolower(diseasenames$Name) == names(newterms)[a]))
          diseasenames$ICD10[which(tolower(diseasenames$Name) == names(newterms)[a])] <- as.character(newterms[a])
        }
        diseasenames <- cbind(diseasenames, NA)
        diseasenames$V2[indices] <- as.character(newsources)
        colnames(diseasenames)[4] <- "addedfromdictionary"
        write.table(diseasenames, "Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
          quote = F,
          sep = "\t", row.names = F
        )
      }
    }
    ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ## After including Symptoms
    if (as.character(args[3]) == "5") {
      diseasenames <- fread("Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
        stringsAsFactors = F, sep = "\t"
      )
      if (dim(diseasenames)[2] == 4) {
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        dictio <- dictionary$icd10
        names(dictio) <- dictionary$disease
        dictiosource <- dictionary$source
        names(dictiosource) <- dictionary$disease
        if (length(intersect(
          dictionary$disease,
          tolower(setdiff(
            diseasenames$Name,
            diseasenames$Name[which(nchar(diseasenames$ICD10) == 3)]
          ))
        )) > 0) {
          newterms <- dictio[intersect(
            dictionary$disease,
            tolower(setdiff(diseasenames$Name, diseasenames$Name[which(nchar(diseasenames$ICD10) == 3)]))
          )]
          newsources <- dictiosource[intersect(
            dictionary$disease,
            tolower(setdiff(diseasenames$Name, diseasenames$Name[which(nchar(diseasenames$ICD10) == 3)]))
          )]
          indices <- c()
          for (a in 1:length(newterms)) {
            indices <- c(indices, which(tolower(diseasenames$Name) == names(newterms)[a]))
            diseasenames$ICD10[which(tolower(diseasenames$Name) == names(newterms)[a])] <- as.character(newterms[a])
          }
          diseasenames$addedfromdictionary[indices] <- as.character(newsources)
          write.table(diseasenames, "Data/OtherLayers/Drugs_Ruiz2021/Disease_ICD10_translation.txt",
            quote = F, sep = "\t", row.names = F
          )
        }
      }
    }
  }
  if (args[2] == "CTD") {
    tabla <- fread("Data/Drugs_CTD_20220712/CTD_chemicals_diseases.csv", stringsAsFactors = F, sep = ",")
    tabla <- tabla[which(tabla$DirectEvidence == "therapeutic")]
    dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
    dictio <- dictionary$icd10
    names(dictio) <- dictionary$disease
    diseasetoicd <- cbind(tabla$DiseaseName, as.character(dictio[tolower(tabla$DiseaseName)]))
    colnames(diseasetoicd) <- c("disease", "threedigits")
    if (length(which(duplicated(diseasetoicd))) > 0) {
      diseasetoicd <- diseasetoicd[-which(duplicated(diseasetoicd)), ]
    }
    write.table(diseasetoicd, "Data/Drugs_CTD_20220712/Disease_ICD10_translation.txt",
      quote = F, sep = "\t",
      row.names = F
    )
  }
}

if (args[1] == "dictionary") {
  if (args[2] == "ICD10dictionary") {
    ## The dictionary is created using the information from miRNA HMDD, DisGeNET and Ruiz2021, discordances are corrected and then the three sources are updated to increase the overlap between them ##
    if ("DiseaseName_ICD10_dictionary.txt" %in% list.files() == F) {
      mirna <- fread("miRNA_HMDD_20240523/Disease_ICD10_translation.txt", stringsAsFactors = F, sep = "\t")
      mirnadictio <- cbind(mirna[which(nchar(mirna$threedigits) == 3), c(1, 5)], "mirna")
      colnames(mirnadictio) <- c("disease", "icd10", "source")
      disgenet <- fread("Genes_DisGeNET_20230113/Disease_ICD10_translation.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      disgenetdictio <- cbind(disgenet[which(nchar(disgenet$threedigits) == 3), c(1, 4)], "disgenet")
      colnames(disgenetdictio) <- c("disease", "icd10", "source")
      drugs <- fread("Drugs_Ruiz2021/Disease_ICD10_translation.txt", stringsAsFactors = F, sep = "\t")
      drugsdictio <- cbind(drugs[, 1:2], "Ruiz2021")
      colnames(drugsdictio) <- c("disease", "icd10", "source")
      dictionary <- rbind(mirnadictio, disgenetdictio, drugsdictio)
      dictionary$disease <- tolower(dictionary$disease)
      if (length(which(duplicated(dictionary[, 1:2]))) > 0) {
        diseases <- unique(dictionary$disease)
        newdict <- c()
        for (a in 1:length(diseases)) {
          icd10code <- unique(dictionary$icd10[which(dictionary$disease == diseases[a])])
          sources <- paste(unique(dictionary$source[which(dictionary$disease == diseases[a])]),
            collapse = ";"
          )
          if (length(icd10code) > 1) {
            print(paste(a, "- error!"))
            print(paste(diseases[a], icd10code, sources, sep = " "))
            ## We remove the three manually, that where:
          }
          if (length(icd10code) == 1) {
            newdict <- rbind(newdict, c(diseases[a], icd10code, sources))
          }
        }
        colnames(newdict) <- c("disease", "icd10", "source")
      }
      write.table(newdict, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
    }
    if ("DiseaseName_ICD10_dictionary.txt" %in% list.files() == T) {
      dictionary <- read.csv2("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
      rownames(dictionary) <- dictionary$disease
      ## Add the terms analyzed for the Symptoms database ##
      if (length(grep("symptom", dictionary$source)) == 0) {
        ## First check that, for the shared diseases, we have the correct ICD10 ##
        fdictionary <- dictionary$icd10
        names(fdictionary) <- dictionary$disease
        tsymptom <- fread("Data/Symptoms_Zhou2014_20220712/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        symptom <- tsymptom
        symptom$Name <- tolower(symptom$Name)
        comun <- intersect(symptom$Name, dictionary$disease)
        fsymptom <- symptom$ICD10
        names(fsymptom) <- symptom$Name
        ## Get the known terms ##
        overlapping <- cbind(fdictionary[comun], fsymptom[comun])
        ## discordant terms ##
        discordant <- overlapping[which(overlapping[, 1] != overlapping[, 2]), ]
        correctones <- dictionary[rownames(discordant), ]
        for (a in 1:length(correctones[, 1])) {
          tsymptom$ICD10[which(symptom$Name == correctones$disease[a])] <- correctones$icd10[a]
        }
        write.table(tsymptom, "Data/Symptoms_Zhou2014_20220712/DiseaseNameICD10.txt",
          quote = F, sep = "\t",
          row.names = F
        )
        ## Now that all the terms are correct we should add the new ones to the dictionary ##
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        symptom <- fread("Data/Symptoms_Zhou2014_20220712/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        comun <- intersect(tolower(symptom$Name), dictionary$disease)
        for (a in 1:length(comun)) {
          dictionary$source[which(dictionary$disease == comun[a])] <- paste(dictionary$source[which(dictionary$disease == comun[a])],
            "symptom",
            sep = ";"
          )
        }
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
        ## Add the new codes from symptoms to the dictionary ##
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        symptom <- fread("Data/Symptoms_Zhou2014_20220712/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        lsymptom <- symptom
        lsymptom$Name <- tolower(lsymptom$Name)
        flsymptom <- lsymptom$ICD10
        names(flsymptom) <- lsymptom$Name
        newterms <- setdiff(lsymptom$Name, dictionary$disease)
        newtermsdt <- cbind(names(flsymptom[newterms]), as.character(flsymptom[newterms]), "symptom")
        colnames(newtermsdt) <- colnames(dictionary)
        dictionary <- rbind(dictionary, newtermsdt)
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
      }
      ## Add the terms analyzed for the Metabolome database ##
      if (length(grep("metabolome", dictionary$source)) == 0) {
        ## First check that, for the shared diseases, we have the correct ICD10 ##
        fdictionary <- dictionary$icd10
        names(fdictionary) <- dictionary$disease
        tmetabolome <- fread("Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        metabolome <- tmetabolome
        metabolome$Name <- tolower(metabolome$Name)
        comun <- intersect(metabolome$Name, dictionary$disease)
        fmetabolome <- metabolome$threedigits
        names(fmetabolome) <- metabolome$Name
        ## Get the known terms ##
        overlapping <- cbind(fdictionary[comun], fmetabolome[comun])
        ## discordant terms ##
        discordant <- overlapping[which(overlapping[, 1] != overlapping[, 2]), ]
        correctones <- dictionary[rownames(discordant), ]
        for (a in 1:length(correctones[, 1])) {
          tmetabolome$threedigits[which(metabolome$Name == correctones$disease[a])] <- correctones$icd10[a]
        }
        write.table(tmetabolome, "Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
          quote = F, sep = "\t",
          row.names = F
        )
        ## Now that all the terms are correct we should add the new ones to the dictionary ##
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        metabolome <- fread("Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        comun <- intersect(tolower(metabolome$Name), dictionary$disease)
        for (a in 1:length(comun)) {
          dictionary$source[which(dictionary$disease == comun[a])] <- paste(dictionary$source[which(dictionary$disease == comun[a])],
            "metabolome",
            sep = ";"
          )
        }
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
        ## Add the new codes from metabolomes to the dictionary ##
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        metabolome <- fread("Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        lmetabolome <- metabolome
        lmetabolome$Name <- tolower(lmetabolome$Name)
        flmetabolome <- lmetabolome$threedigits
        names(flmetabolome) <- lmetabolome$Name
        newterms <- setdiff(lmetabolome$Name, dictionary$disease)
        newtermsdt <- cbind(names(flmetabolome[newterms]), as.character(flmetabolome[newterms]), "metabolome")
        colnames(newtermsdt) <- colnames(dictionary)
        dictionary <- rbind(dictionary, newtermsdt)
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
      }
      ## Add the terms analyzed for the Microbiome database ##
      if (length(grep("microbiome", dictionary$source)) == 0) {
        ## First check that, for the shared diseases, we have the correct ICD10 ##
        fdictionary <- dictionary$icd10
        names(fdictionary) <- dictionary$disease
        tmicrobiome <- fread("Data/Microbiome_disbiome_20220714/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        microbiome <- tmicrobiome
        microbiome$Name <- tolower(microbiome$Name)
        comun <- intersect(microbiome$Name, dictionary$disease)
        fmicrobiome <- microbiome$ICD10
        names(fmicrobiome) <- microbiome$Name
        ## Get the known terms ##
        overlapping <- cbind(fdictionary[comun], fmicrobiome[comun])
        ## discordant terms ##
        discordant <- overlapping[which(overlapping[, 1] != overlapping[, 2]), ]
        correctones <- dictionary[rownames(discordant), ]
        if (dim(correctones)[1] > 0) {
          for (a in 1:length(correctones[, 1])) {
            tmicrobiome$ICD10[which(microbiome$Name == correctones$disease[a])] <- correctones$icd10[a]
          }
          write.table(tmicrobiome, "Data/Microbiome_disbiome_20220714/DiseaseNameICD10.txt",
            quote = F,
            sep = "\t", row.names = F
          )
        }
        ## Now that all the terms are correct we should add the new ones to the dictionary ##
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        microbiome <- fread("Data/Microbiome_disbiome_20220714/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        comun <- intersect(tolower(microbiome$Name), dictionary$disease)
        for (a in 1:length(comun)) {
          dictionary$source[which(dictionary$disease == comun[a])] <- paste(dictionary$source[which(dictionary$disease == comun[a])],
            "microbiome",
            sep = ";"
          )
        }
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
        ## Add the new codes from microbiomes to the dictionary ##
        dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
        microbiome <- fread("Data/Microbiome_disbiome_20220714/DiseaseNameICD10.txt",
          stringsAsFactors = F,
          sep = "\t"
        )
        lmicrobiome <- microbiome
        lmicrobiome$Name <- tolower(lmicrobiome$Name)
        flmicrobiome <- lmicrobiome$ICD10
        names(flmicrobiome) <- lmicrobiome$Name
        newterms <- setdiff(lmicrobiome$Name, dictionary$disease)
        newtermsdt <- cbind(names(flmicrobiome[newterms]), as.character(flmicrobiome[newterms]), "microbiome")
        colnames(newtermsdt) <- colnames(dictionary)
        dictionary <- rbind(dictionary, newtermsdt)
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
      }
    }
    if (args[3] == "checkdictionary") {
      ## Check that there are no wrong nor duplicate terms ##
      dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
      length(which(duplicated(dictionary[, 1:2])))
      length(which(nchar(dictionary$icd10) > 3))
      length(which(is.na(dictionary$icd10)))
      length(which(dictionary$icd10 == "-"))
      if (length(which(dictionary$icd10 == "-")) > 0) {
        dictionary <- dictionary[-which(dictionary$icd10 == "-"), ]
        write.table(dictionary, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)
      }
    }
  }
  if (args[2] == "ICD9dictionary") {
    if ("DiseaseName_ICD10_ICD9_dictionary.txt" %in% list.files == F) {
      icd10_dict <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
      ## Extracted from: https://www.nber.org/research/data/icd-9-cm-and-icd-10-cm-and-icd-10-pcs-crosswalk-or-general-equivalence-mappings
      icd10to9 <- fread("Common_files/icd10cmtoicd9gem.csv", stringsAsFactors = F, sep = ",")
      icd10to9_threedigits <- cbind(substr(icd10to9$icd10cm, 1, 3), substr(icd10to9$icd9cm, 1, 3))
      if (length(which(duplicated(icd10to9_threedigits))) > 0) {
        icd10to9_threedigits <- icd10to9_threedigits[-which(duplicated(icd10to9_threedigits)), ]
      }
      icd9 <- c()
      for (a in 1:length(icd10_dict$icd10)) {
        icd9 <- c(icd9, paste(icd10to9_threedigits[
          which(icd10to9_threedigits[, 1] == icd10_dict$icd10[a]),
          2
        ], collapse = ";"))
      }
      icd10_dict <- cbind(icd10_dict, icd9)
      write.table(icd10_dict, "DiseaseName_ICD10_ICD9_dictionary.txt", quote = F, sep = "\t", row.names = F)
    }
    #### Make use of UMLS ####
    if (args[3] == "umls") {
      icd10_dict <- fread("DiseaseName_ICD10_ICD9_dictionary.txt", stringsAsFactors = F, sep = "\t")
      umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
      umls$V15 <- tolower(umls$V15)
      setkey(umls, "V15")
      mrconsos <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
      mrconsos <- mrconsos[which(mrconsos$V12 == "ICD9CM")]
      setkey(mrconsos, "V1")
      thediseases <- unique(tolower(icd10_dict$disease))
      if (args[4] == "both") {
        theicd9grep <- rep(NA, length(thediseases))
        theicd9which <- rep(NA, length(thediseases))
        for (a in 1:length(thediseases)) {
          thegreps <- unique(umls$V1[grep(thediseases[a], umls$V15)])
          if (length(thegreps) > 0) {
            subtabgrep <- mrconsos[thegreps]
            if (length(which(is.na(subtabgrep$V11))) != length(thegreps)) {
              theicd9grep[a] <- paste(unique(substr(subtabgrep$V11[-which(is.na(subtabgrep$V11))], 1, 3)),
                collapse = ";"
              )
            }
          }
          thewhichs <- unique(umls[thediseases[a]]$V1)
          if (length(thewhichs) > 0) {
            subtabwhich <- mrconsos[thewhichs]
            if (length(which(is.na(subtabwhich$V11))) != length(thewhichs)) {
              theicd9which[a] <- paste(unique(substr(subtabwhich$V11[-which(is.na(subtabwhich$V11))], 1, 3)),
                collapse = ";"
              )
            }
          }
          print(paste(round((a / length(thediseases)) * 100, 2), "%", sep = ""))
        }
        icd10_dict <- cbind(icd10_dict, theicd9which, theicd9grep)
        write.table(icd10_dict, "DiseaseName_ICD10_ICD9_dictionary.txt", quote = F, sep = "\t", row.names = F)
      }
    }

    #### Add missing associations (if there are) ####
    if (args[3] == "umls") {
      icd10_dict <- fread("DiseaseName_ICD10_ICD9_dictionary.txt", stringsAsFactors = F, sep = "\t")
      setkey(icd10_dict, "disease")
      icd10 <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
      setkey(icd10, "disease")
      umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
      umls$V15 <- tolower(umls$V15)
      setkey(umls, "V15")
      mrconsos <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
      mrconsos <- mrconsos[which(mrconsos$V12 == "ICD9CM")]
      setkey(mrconsos, "V1")
      thediseases <- unique(tolower(setdiff(icd10$disease, icd10_dict$disease)))
      if (args[4] == "both") {
        theicd9grep <- rep(NA, length(thediseases))
        theicd9which <- rep(NA, length(thediseases))
        for (a in 1:length(thediseases)) {
          thegreps <- unique(umls$V1[grep(thediseases[a], umls$V15)])
          if (length(thegreps) > 0) {
            subtabgrep <- mrconsos[thegreps]
            if (length(which(is.na(subtabgrep$V11))) != length(thegreps)) {
              theicd9grep[a] <- paste(unique(substr(subtabgrep$V11[-which(is.na(subtabgrep$V11))], 1, 3)),
                collapse = ";"
              )
            }
          }
          thewhichs <- unique(umls[thediseases[a]]$V1)
          if (length(thewhichs) > 0) {
            subtabwhich <- mrconsos[thewhichs]
            if (length(which(is.na(subtabwhich$V11))) != length(thewhichs)) {
              theicd9which[a] <- paste(unique(substr(subtabwhich$V11[-which(is.na(subtabwhich$V11))], 1, 3)),
                collapse = ";"
              )
            }
          }
          print(paste(round((a / length(thediseases)) * 100, 2), "%", sep = ""))
        }
        newtab <- cbind(icd10[thediseases][, c(1:3)], NA, theicd9which, theicd9grep)
        colnames(newtab) <- colnames(icd10_dict)
        newicd10dict <- rbind(icd10_dict, newtab)
        write.table(newicd10dict, "DiseaseName_ICD10_ICD9_dictionary.txt",
          quote = F, sep = "\t",
          row.names = F
        )
      }
    }
  }
}

if (args[1] == "Symptoms") {
  ## Get the CUIs looking for the name of the disease ##
  if (as.character(args[2]) == "1") {
    umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
    ## Select only those rows with MeSH terms ##
    mshs <- umls[umls$V12 == "MSH"]
    listofdiseasesymptoms <- read.csv2("Data/Symptoms_Zhou2014_20220712/41467_2014_BFncomms5212_MOESM1045_ESM.txt",
      stringsAsFactors = F, sep = "\t"
    )
    meshterms <- unique(listofdiseasesymptoms$MeSH.Disease.Term)
    meshinds <- c()
    notiene <- c()
    for (a in 1:length(meshterms)) {
      cual <- which(mshs$V15 == meshterms[a])
      if (length(cual) == 0) {
        notiene <- c(notiene, meshterms[a])
      }
      if (length(cual) == 1) {
        meshinds <- rbind(meshinds, c(meshterms[a], mshs$V1[cual], mshs$V14[cual]))
      }
      if (length(cual) > 1) {
        meshinds <- rbind(
          meshinds,
          c(meshterms[a], paste(mshs$V1[cual], collapse = "-"), paste(mshs$V14[cual], collapse = "-"))
        )
      }
      print(paste(round((a / length(meshterms)) * 100, 4), "%", sep = ""))
    }
  }
  ## Get for each disease their corresponding ICD9 and ICD10 ##
  if (as.character(args[2]) == "2") {
    ## Load umls with only ICDs ##
    umls <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
    setkey(umls, "V1")
    icds <- cbind(meshinds, NA, 0)
    colnames(icds) <- c("MeSH_term", "CUI", "MeSH_id", "ICD10", "NumberICD10")
    nicds <- cbind(meshinds, NA, 0)
    colnames(nicds) <- c("MeSH_term", "CUI", "MeSH_id", "ICD10", "NumberICD10")
    for (a in 1:length(meshinds[, 1])) {
      cual <- which(umls$V1 == meshinds[a, 2])
      if (length(cual) > 0) {
        subumls <- umls[cual]
        ## ICD10 ##
        cualicd10 <- grep("ICD10", subumls$V12)
        if (length(cualicd10) > 1) {
          ## All ##
          icds[a, 4] <- paste(subumls$V14[cualicd10], collapse = "--")
          icds[a, 5] <- length(cualicd10)
          ## Only first 3 elements ##
          if (length(grep("-", subumls$V14[cualicd10])) == 0) {
            nicds[a, 4] <- paste(sort(unique(substr(subumls$V14[cualicd10], 1, 3))), collapse = "--")
            nicds[a, 5] <- length(unique(substr(subumls$V14[cualicd10], 1, 3)))
          }
          if (length(grep("-", subumls$V14[cualicd10])) > 0) {
            whichadd <- sort(unique(substr(c(
              gsub(".+-", "", subumls$V14[cualicd10]),
              gsub("-.+", "", subumls$V14[cualicd10])
            ), 1, 3)))
            nicds[a, 4] <- paste(whichadd, collapse = "--")
            nicds[a, 5] <- length(whichadd)
          }
        }
      }
      print(paste(round((a / length(meshinds[, 1])) * 100, 4), "%", sep = ""))
    }
    write.table(nicds, "Intermediate_data/Symptoms_alldata_whichs.txt", quote = F, sep = "\t", row.names = F)
  }
  ## We finally add a step of manual curation ##
  if (as.character(args[2]) == "3") {
    ## ICD 10 ##
    directlymatched <- fread("Intermediate_data/Symptoms_alldata_whichs.txt",
      stringsAsFactors = F,
      sep = "\t"
    )
    ## remove NAs ##
    if (length(which(is.na(directlymatched$ICD10))) > 0) {
      directlymatched <- directlymatched[-which(is.na(directlymatched$ICD10))]
    }
    diseases <- unique(directlymatched$MeSH_term)
    onetoonedirectlymatched <- c()
    for (a in 1:length(diseases)) {
      cuales <- which(directlymatched$MeSH_term == diseases[a])
      enfs <- directlymatched$ICD10[cuales]
      ## To verify that no . preceeds a - ##
      if (length(intersect(grep("\\.", enfs), grep("-", enfs))) > 0) {
        print(paste(a, ":", sep = ""))
        print(enfs)
      }
      enfs <- unique(gsub("\\..+", "", enfs))
      onetoonedirectlymatched <- rbind(onetoonedirectlymatched, c(diseases[a], paste(enfs, collapse = ";")))
    }
    ## Those having a range of diseases ##
    ## Load previously generated disease-ICD associations ##
    mirna10 <- read.csv2("miRNA_HMDD_20220711/DiseaseNameICD10.txt", stringsAsFactors = F, sep = "\t")
    metab10 <- read.csv2("Metabolome_HMDB_20220712/DiseaseNameICD10.txt", stringsAsFactors = F, sep = "\t")
    drug10 <- read.csv2("Drugs_Ruiz2021/DiseaseNameICD10.txt", stringsAsFactors = F, sep = "\t")
    previousdiseases <- rbind(mirna10, metab10, drug10[, c(1, 2)])
    previousdiseases$Name <- tolower(previousdiseases$Name)
    if (length(which(duplicated(previousdiseases))) > 0) {
      previousdiseases <- previousdiseases[-which(duplicated(previousdiseases)), ]
    }
    ## Those having a range of diseases ##
    dim(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ])
    ## Names already solved in previous approaches ##
    comunes <- intersect(
      tolower(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][, 1]),
      previousdiseases$Name
    )
    for (a in 1:length(comunes)) {
      onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][which(tolower(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][
        ,
        1
      ]) == comunes[a]), 2] <- previousdiseases$ICD10[which(previousdiseases$Name == comunes[a])]
    }
    dim(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ])
    ## Including those with duplicated ICD10 codes ##
    mirna10 <- cbind(read.csv2("Intermediate_data/miRNA_HMDD20220711_beforeremovingdoubleassociations.txt",
      stringsAsFactors = F, sep = "\t"
    ), "miRNA")
    colnames(mirna10)[3] <- "source"
    metab10 <- cbind(read.csv2("Intermediate_data/metabolome_HMDB_20220712_beforeremovingdoubleassociations.txt",
      stringsAsFactors = F, sep = "\t"
    ), "metabolome")
    colnames(metab10)[3] <- "source"
    drug10 <- cbind(read.csv2("Intermediate_data/Drugs_Ruiz2021_beforeremovingdoubleassociations.txt",
      stringsAsFactors = F, sep = "\t"
    ), "drugs")
    colnames(drug10)[3] <- "source"
    previousdiseases <- rbind(mirna10, metab10, drug10)
    previousdiseases$Name <- tolower(previousdiseases$Name)
    if (length(which(duplicated(previousdiseases[, 1:2]))) > 0) {
      previousdiseases <- previousdiseases[-which(duplicated(previousdiseases[, 1:2])), ]
    }
    comunes <- intersect(
      tolower(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][, 1]),
      previousdiseases$Name
    )
    ## Add a column to denote if the ICD10 code has been reviewed or not ##
    denote <- rep("Single", length(onetoonedirectlymatched[, 2]))
    denote[grep("-", onetoonedirectlymatched[, 2])] <- "Double"
    ## Correct them ##
    for (a in 1:length(comunes)) {
      onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][which(tolower(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][
        ,
        1
      ]) == comunes[a]), 2] <- gsub(
        "-", "--",
        previousdiseases$ICD10[which(previousdiseases$Name == comunes[a])]
      )
      denote[intersect(
        grep("-", onetoonedirectlymatched[, 2]),
        which(tolower(onetoonedirectlymatched[, 1]) == comunes[a])
      )] <- "corrected"
    }
    dim(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ])
    ## Print every ten lines for the manual completion ##
    cbind(
      onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ],
      denote[grep("-", onetoonedirectlymatched[, 2])]
    )[81:83, ]

    ## Add the corresponding codes ##
    simplificado <- c(
      "B20", "M45-M48-M49", "M25", "M18-M28", "N05-N08", "I42", "K40-K46", "A15-A19", "A18", "I00",
      "B49", "G93-R53", "B66", "M62", "K76", "F05", "G62", "S00-S09", "D58-D59", "E07",
      "F30-F39", "F48", "A18", "L00-L08", "A88", "B01-B02", "B83", "B64", "L72", "C86",
      "C96", "M94", "M27", "M26", "K66", "J38", "J98", "H20-H30", "G04", "H47",
      "Q00-Q07", "E50", "N49", "N10-N11", "N20-N23", "I27", "I25-Q23", "D69-M31", "D68", "E70",
      "P84", "P15", "N64", "L26", "L40-L45", "E88", "E10--E14", "E40--E46", "R09", "S20--S29",
      "A52", "S00-S09", "T33-T35", "L62-M89", "Q65-Q79", "M26", "G90", "H10-H13", "N43", "E72-R82",
      "S19", "A64", "G70", "K60", "I24-I25", "H27", "J98", "G40", "H81", "F64-F65",
      "F24", "M27", "M25"
    )
    length(simplificado)
    onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), 2] <- simplificado
    together_pre <- onetoonedirectlymatched
    colnames(together_pre) <- c("Name", "ICD10")
    write.table(together_pre, "Intermediate_data/Symptoms_beforeremovingdoubleassociations.txt",
      quote = F,
      sep = "\t", row.names = F
    )

    ## If there are still diseases with more than con ICD10 code remove them ##
    if (length(grep("-", onetoonedirectlymatched[, 2])) > 0) {
      onetoonedirectlymatched <- onetoonedirectlymatched[-grep("-", onetoonedirectlymatched[, 2]), ]
    }
    colnames(onetoonedirectlymatched) <- c("Name", "ICD10")
    ## Save the disease name table ##
    write.table(onetoonedirectlymatched, "Data/Symptoms_Zhou2014_20220712/DiseaseNameICD10.txt",
      quote = F,
      sep = "\t", row.names = F
    )
  }
  ## Now that we have the dictionary, can we add more ICD10 codes? - 2024/05/27 at IGC second week ##
  if (as.character(args[3]) == "4") {
    listofdiseasesymptoms <- read.csv2("Data/Symptoms_Zhou2014_20220712/41467_2014_BFncomms5212_MOESM1045_ESM.txt",
      stringsAsFactors = F, sep = "\t"
    )
    diseases <- unique(listofdiseasesymptoms$MeSH.Disease.Term)
    diseasenames <- fread("Data/Symptoms_Zhou2014_20220712/DiseaseNameICD10.txt",
      stringsAsFactors = F,
      sep = "\t"
    )
    lostdiseases <- cbind(setdiff(diseases, diseasenames$Name), NA)
    colnames(lostdiseases) <- colnames(diseasenames)
    lostdiseases <- as.data.table(lostdiseases)
    diseasenames <- rbind(diseasenames, lostdiseases)
    if (dim(diseasenames)[2] == 2) {
      dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
      dictio <- dictionary$icd10
      names(dictio) <- dictionary$disease
      dictiosource <- dictionary$source
      names(dictiosource) <- dictionary$disease
      newterms <- dictio[intersect(
        dictionary$disease,
        tolower(diseasenames$Name[which(is.na(diseasenames$ICD10))])
      )]
      newsources <- dictiosource[intersect(
        dictionary$disease,
        tolower(diseasenames$Name[which(is.na(diseasenames$ICD10))])
      )]
      indices <- c()
      for (a in 1:length(newterms)) {
        indices <- c(indices, which(tolower(diseasenames$Name) == names(newterms)[a]))
        diseasenames$ICD10[which(tolower(diseasenames$Name) == names(newterms)[a])] <- as.character(newterms[a])
      }
      diseasenames <- cbind(diseasenames, NA)
      diseasenames$V2[indices] <- as.character(newsources)
      colnames(diseasenames)[3] <- "addedfromdictionary"
      write.table(diseasenames, "Data/Symptoms_Zhou2014_20220712/Disease_ICD10_translation.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
  }
}

if (args[1] == "Metabolome") {
  ## First we are going to put the table properly ##
  if (args[2] == "0") {
    metabolome <- read.csv2("Data/Metabolome_HMDB_20220712/diseases-2023-05-12",
      stringsAsFactors = F,
      sep = "\t", header = F
    )
    ## Identify the diseases for which there is information and their position in the table (index) ##
    diseases <- metabolome$V1[-grep(",HMDB", metabolome$V1)]
    disindex <- setdiff(1:length(metabolome$V1), grep(",HMDB", metabolome$V1))
    ## Loop to associate the metabolites to each disease in a table ##
    tabla <- c()
    for (a in 1:(length(disindex) - 1)) {
      inda <- disindex[a]
      indb <- disindex[a + 1]
      indices <- c((inda + 1):(indb - 1))
      metabolome1 <- metabolome$V1[indices]
      nombres <- gsub(",", "", gsub("HMDB.+", "", metabolome1))
      splited <- strsplit(gsub(".+HMDB", "HMDB", metabolome1), ",", fixed = T)
      subtab <- c()
      for (b in 1:length(splited)) {
        subtab <- rbind(subtab, splited[[b]][c(1, 3:7)])
      }
      subtab <- cbind(diseases[a], nombres, subtab)
      tabla <- rbind(tabla, subtab)
      print(paste(round((a / (length(disindex) - 1)) * 100, 2), "%", sep = ""))
    }
    ## Add last one ##
    metabolome1 <- metabolome$V1[[(disindex[length(disindex)] + 1):length(metabolome$V1)]]
    nombres <- gsub(",", "", gsub("HMDB.+", "", metabolome1))
    splited <- strsplit(gsub(".+HMDB", "HMDB", metabolome1), ",", fixed = T)
    subtab <- c()
    for (b in 1:length(splited)) {
      subtab <- rbind(subtab, splited[[b]][c(1, 3:7)])
    }
    subtab <- cbind(diseases[length(diseases)], nombres, subtab)
    tabla <- rbind(tabla, subtab)
    colnames(tabla) <- c(
      "Disease", "Metabolite", "HMDB_ID", "Where", "Concentration", "PatientStatus", "Age",
      "Sex"
    )
    write.table(tabla, "Data/Metabolome_HMDB_20220712/disease_metabolite_table.txt",
      quote = F, sep = "\t",
      row.names = F
    )
  }
  ## Now we transform the disease names into ICD9 and ICD10 codes ##
  if (as.character(args[2]) == "1") {
    umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
    hmdb <- fread("Data/Metabolome_HMDB_20220712/disease_metabolite_table.txt",
      stringsAsFactors = F,
      sep = "\t"
    )
    thediseases <- unique(tolower(hmdb$Disease))
    ## Loop to find, for each disease name, the corresponding CUI in the entire UMLS ##
    for (a in 1:length(thediseases)) {
      thegreps <- unique(umls$V1[grep(thediseases[a], umls$V15)])
      if (length(thegreps) == 0) {
        tablagreps <- cbind(thediseases[a], "")
      }
      if (length(thegreps) > 0) {
        tablagreps <- cbind(thediseases[a], thegreps)
      }
      write.table(tablagreps, "Intermediate_data/HMDB_20220712_alldata_greps.txt",
        quote = F, sep = "\t",
        row.names = F, col.names = F, append = T
      )
      thewhichs <- unique(umls$V1[which(umls$V15 == thediseases[a])])
      if (length(thewhichs) == 0) {
        tablawhichs <- cbind(thediseases[a], "")
      }
      if (length(thewhichs) > 0) {
        tablawhichs <- cbind(thediseases[a], thewhichs)
      }
      write.table(tablawhichs, "Intermediate_data/HMDB_20220712_alldata_whichs.txt",
        quote = F, sep = "\t",
        row.names = F, col.names = F, append = T
      )
      print(paste(round((a / length(thediseases) * 100), 2), "%", sep = ""))
    }
  }
  ## Get for each disease their corresponding ICD10 ##
  if (as.character(args[2]) == "2") {
    mrconsos <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
    ## Work the whichs ##
    thewhichs <- fread("Intermediate_data/HMDB_20220712_alldata_whichs.txt",
      stringsAsFactors = F, sep = "\t",
      header = F
    )
    thewhichs <- thewhichs[which(thewhichs$V2 != "")]
    thediseases <- unique(thewhichs$V1)
    for (a in 1:length(thediseases)) {
      ## We select the CUIs associated with the disease
      cuis <- thewhichs$V2[which(thewhichs$V1 == thediseases[a])]
      ## Get the ICD9 and ICD10, since several cuis can refer to the same disease, we do a loop
      icd10s <- c()
      for (b in 1:length(cuis)) {
        cual <- which(mrconsos$V1 == cuis[b])
        if (length(cual) > 0) {
          submat <- mrconsos[cual]
          ## ICD10 ##
          if (length(which(submat$V12 == "ICD10CM")) == 0) {
            icd10cm <- ""
          }
          if (length(which(submat$V12 == "ICD10CM")) > 0) {
            icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
          }
          if (length(which(submat$V12 == "ICD10")) == 0) {
            icd10 <- ""
          }
          if (length(which(submat$V12 == "ICD10")) > 0) {
            icd10 <- submat$V14[which(submat$V12 == "ICD10")]
          }
          icd10s <- unique(c(icd10s, icd10, icd10cm))
          if (length(which(icd10s == "")) > 0) {
            icd10s <- icd10s[-which(icd10s == "")]
          }
        }
      }
      if (length(icd10s) > 0) {
        icd10tab <- cbind(thediseases[a], icd10s)
        write.table(icd10tab, "Intermediate_data/HMDB_20220712_alldata_whichs_ICD10.txt",
          quote = F,
          sep = "\t", row.names = F, col.names = F, append = T
        )
      }
      print(paste("Whichs --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
    }
    ## Work the greps ##
    thegreps <- fread("Intermediate_data/HMDB_20220712_alldata_greps.txt",
      stringsAsFactors = F, sep = "\t",
      header = F
    )
    thegreps <- thegreps[which(thegreps$V2 != "")]
    thediseases <- unique(thegreps$V1)
    for (a in 1:length(thediseases)) {
      cuis <- thegreps$V2[which(thegreps$V1 == thediseases[a])]
      ## Get the ICD9 and ICD10
      icd10s <- c()
      for (b in 1:length(cuis)) {
        cual <- which(mrconsos$V1 == cuis[b])
        if (length(cual) > 0) {
          submat <- mrconsos[cual]
          ## ICD10 ##
          if (length(which(submat$V12 == "ICD10CM")) == 0) {
            icd10cm <- ""
          }
          if (length(which(submat$V12 == "ICD10CM")) > 0) {
            icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
          }
          if (length(which(submat$V12 == "ICD10")) == 0) {
            icd10 <- ""
          }
          if (length(which(submat$V12 == "ICD10")) > 0) {
            icd10 <- submat$V14[which(submat$V12 == "ICD10")]
          }
          icd10s <- unique(c(icd10s, icd10, icd10cm))
          if (length(which(icd10s == "")) > 0) {
            icd10s <- icd10s[-which(icd10s == "")]
          }
        }
      }
      if (length(icd10s) > 0) {
        icd10tab <- cbind(thediseases[a], icd10s)
        write.table(icd10tab, "Intermediate_data/HMDB_20220712_alldata_greps_ICD10.txt",
          quote = F,
          sep = "\t", row.names = F, col.names = F, append = T
        )
      }
      print(paste("Greps --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
    }
  }
  ## Check if the greps identify associations not found with the whichs ##
  if (as.character(args[2]) == "3") {
    ## Whichs ##
    thewhichs10 <- fread("Intermediate_data/HMDB_20220712_alldata_whichs_ICD10.txt",
      stringsAsFactors = F,
      sep = "\t", header = F
    )
    thewhichs10diseases <- unique(thewhichs10$V1)
    whichs10_1to1 <- c()
    for (a in 1:length(thewhichs10diseases)) {
      qwhich <- thewhichs10$V2[which(thewhichs10$V1 == thewhichs10diseases[a])]
      theqwhich <- unique(substring(qwhich, 1, 3))
      if (length(theqwhich) > 1) {
        theqwhich <- paste(theqwhich, collapse = ";")
      }
      whichs10_1to1 <- rbind(whichs10_1to1, c(thewhichs10diseases[a], theqwhich, "exact"))
    }
    ## Greps ##
    thegreps10 <- fread("Intermediate_data/HMDB_20220712_alldata_greps_ICD10.txt",
      stringsAsFactors = F,
      sep = "\t", header = F
    )
    thegreps10diseases <- unique(thegreps10$V1)
    greps10_1to1 <- c()
    for (a in 1:length(thegreps10diseases)) {
      qwhich <- thegreps10$V2[which(thegreps10$V1 == thegreps10diseases[a])]
      theqwhich <- unique(substring(qwhich, 1, 3))
      if (length(theqwhich) > 1) {
        theqwhich <- paste(theqwhich, collapse = ";")
      }
      greps10_1to1 <- rbind(greps10_1to1, c(thegreps10diseases[a], theqwhich, "not-exact"))
    }
    ## Are the greps adding new diseases?
    newdiseases <- setdiff(greps10_1to1[, 1], whichs10_1to1[, 1])
    greps10_1to1 <- as.data.table(greps10_1to1)
    setkey(greps10_1to1, "V1")
    pnewgreps10 <- greps10_1to1[newdiseases]
    ## Manually curate this set ##
    write.table(pnewgreps10, "Intermediate_data/HMDB_20220712_alldata_new_greps_ICD10.txt",
      quote = F,
      sep = "\t", row.names = F, col.names = F
    )

    ## Load previous tables in case some have already been evaluated and corrected if needed ##
    mirna10 <- fread("Intermediate_data/HMDD20220711_alldata_new_greps_ICD10.txt",
      stringsAsFactors = F,
      sep = "\t", header = F
    )
    setkey(mirna10, "V1")
    yaestan <- intersect(mirna10$V1, pnewgreps10$V1)
    mirna10[yaestan]
    ## Start reviewing the grep results ##
    pnewgreps10[41:50, c(1, 2)]
    dim(pnewgreps10)
    ## How we code the mappings of the codes identified using grep:
    ## If the code identified with grep is correct --> correct
    ## If the code is among the codes identified --> correct-manual selection
    ## If none of the codes is the selected one --> manually-corrected
    codigos <- c(
      "B20", "E71;E72", "G30", "T70;P84;O29", "E03", "O23;N39", "C71;D49", "Z66;Z62", "K73", "N18",
      "D51", "R56;O15;G40", "K50", "G61", "G04", "E71", "D75", "E23", "Z49;Z99", "E78",
      "E78", "E78", "E28;E29;E23", "E83", "Z93;Z43", "K52", "I61", "I25", "G40", "E10;E11;E13",
      "E11;E71;E10", "E75;A81;P91", "C43", "N92;N91;N94", "E79", "C74", "G20", "Z49;Z99", "E70", "Z33;Z34",
      "D46", "J30;J31", "D48;C81", "R65", "Z72", "Z73"
    )
    pnewgreps10$V2 <- codigos
    seleccion <- c(
      "correct-manual selection", "not-exact", "correct-manual selection", "not-exact", "manually-corrected",
      "not-exact", "not-exact", "not-exact", "manually-corrected", "correct-manual selections",
      "correct", "not-exact", "correct", "correct", "correct-manual selection", "correct",
      "manually-corrected", "correct-manual selection", "not-exact", "correct-manual selection",
      "correct", "correct", "not-exact", "correct", "not-exact", "correct-manual selection",
      "correct-manual selection", "correct-manual selection", "correct", "not-exact",
      "not-exact", "not-exact", "correct-manual selection", "not-exact", "correct", "manually-corrected",
      "correct-manual selection", "not-exact", "correct", "not-exact",
      "correct-manual selection", "not-exact", "not-exact", "correct-manual selection", "manually-corrected",
      "correct-manual selection"
    )
    pnewgreps10$V3 <- seleccion
    length(codigos)
    length(seleccion)
    ## Write the table again ##
    write.table(pnewgreps10, "Intermediate_data/HMDB_20220712_alldata_new_greps_ICD10.txt",
      quote = F,
      sep = "\t", row.names = F, col.names = F
    )
  }
  ## We finally add a step of manual curation ##
  if (as.character(args[2]) == "4") {
    directlymatched <- fread("Intermediate_data/HMDB_20220712_alldata_whichs_ICD10.txt",
      stringsAsFactors = F,
      sep = "\t", header = F
    )
    diseases <- unique(directlymatched$V1)
    onetoonedirectlymatched <- c()
    for (a in 1:length(diseases)) {
      cuales <- which(directlymatched$V1 == diseases[a])
      enfs <- directlymatched$V2[cuales]
      ## To verify that no . preceeds a - ##
      if (length(intersect(grep("\\.", enfs), grep("-", enfs))) > 0) {
        print(paste(a, ":", sep = ""))
        print(enfs)
      }
      enfs <- unique(gsub("\\..+", "", enfs))
      onetoonedirectlymatched <- rbind(onetoonedirectlymatched, c(diseases[a], paste(enfs, collapse = ";")))
    }
    ## Those having a range of diseases ##
    dim(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ])
    onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][1:7, ]
    onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), 2] <- c(
      "C50", "S09", "I10", "I25",
      "K76", "M19", "A15-A19"
    )
    ## Those with duplicated codes ##
    dim(onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), ])
    onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), ][1:10, ]
    simplificados <- c("I25", "I25", "E61", "N18-N28", "D47", "G31", "I21", "C85", "I63", "M26")
    length(simplificados)
    onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), 2] <- simplificados
    ## Add the new diseases with grep ##
    newlyadded <- fread("Intermediate_data/HMDB_20220712_alldata_new_greps_ICD10.txt",
      stringsAsFactors = F,
      sep = "\t", header = F
    )[, c(1:3)]
    ## Together before removing the diseases associated to more than con ICD10 code ##
    together_pre <- rbind(onetoonedirectlymatched, newlyadded[grep("correct", newlyadded$V3), 1:2])
    colnames(together_pre) <- c("Name", "ICD10")
    write.table(together_pre,
      "Intermediate_data/metabolome_HMDB_20220712_beforeremovingdoubleassociations.txt",
      quote = F,
      sep = "\t", row.names = F
    )
    ## If there are still diseases with more than con ICD10 code remove them ##
    if (length(grep("-", onetoonedirectlymatched[, 2])) > 0) {
      onetoonedirectlymatched <- onetoonedirectlymatched[-grep("-", onetoonedirectlymatched[, 2]), ]
    }
    ## Add the new diseases with grep ##
    together <- rbind(onetoonedirectlymatched, newlyadded[grep("correct", newlyadded$V3), 1:2])
    colnames(together) <- c("Name", "ICD10")
    ## Save the disease name table ##
    write.table(together, "Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
      quote = F, sep = "\t",
      row.names = F
    )
  }
  ## Try to recover more diseases ##
  if (as.character(args[2]) == "5") {
    hmdb <- fread("Data/Metabolome_HMDB_20220712/disease_metabolite_table.txt",
      stringsAsFactors = F,
      sep = "\t"
    )
    thediseases <- unique(tolower(hmdb$Disease))
    finaltable <- fread("Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
      stringsAsFactors = F,
      sep = "\t"
    )
    if (dim(finaltable)[2] == 2) {
      lostcodes <- setdiff(thediseases, finaltable$Name)
      lostcodes[401:410]
      ## The first ones are extracted from KEGG Diseases, orphanet, MalaCards, or NIH National Library of Medicine
      icd10s <- c(
        "E25.0", "E71.318", "-", "E72.3", "E88.4", "E71.3", "E71.1", "E71.3", "E71.3", "-", "-", "E71.1", "-",
        "-", "E71.1", "E78.71", "E71.1", "E71.1", "E71.1", "-",
        "-", "E72.8", "E72.8", "E70.1", "E83.1", "E23.6", "K72.0", "E80.21", "-", "K72.00", "-", "E72.1",
        "E79.8", "E25.0", "-", "-", "E71.511", "E71.3", "E72.3", "E72.3",
        "E71.3", "E72.8", "Q02", "D64.4", "-", "R09.02", "Q87.8", "E26.8", "E72.22", "-", "E25.8", "E70.81",
        "E79.8", "-", "Q61.2", "E26.8", "E26.8", "E26.8", "E26.8", "E26.8",
        "E26.8", "-", "Z77.021", "E71.1", "E77.1", "E72.1", "E79.8", "K76.8", "-", "C71.9", "E71.1", "G12.1",
        "E70.8", "T56.3", "E75.28", "C79.51", "E72.29", "-", "I46", "E71.3",
        "E71.3", "E71.318", "E70.8", "E72.8", "E72.8", "E72.8", "G31.8", "-", "E75.5", "M50.0", "K76.8",
        "E75.5", "Q77.3", "H49.81", "E72.2", "E72.2", "E72.23", "A04.7", "A89", "C72.9",
        "E71.1", "E72.1", "G11.1", "G11.1", "G11.1", "-", "C18.9", "E71.1", "E88.8", "E88.8", "E88.8",
        "E88.8", "E25.0", "E25.0", "E88.8", "K90.8", "E77.8", "-", "Z99.2", "R56.9",
        "G25.3", "-", "-", "E80.5", "-", "Q82.8", "-", "E88.8", "E72.8", "E72.8", "E71.3", "E74.8", "E74.8",
        "E87.21", "E87.21", "Q87.8", "M51.36", "F48.1", "-", "Q87.8",
        "-", "-", "K58.1", "E72.0", "E71.0", "E79.8", "E79.8", "-", "E72.5", "E34.8", "G90.8", "G25.8",
        "G71.01", "O14.0", "G40.8", "G40.3", "F10.929", "-", "T52.8", "E88.49",
        "-", "G12.24", "E88.1", "E74.0", "T51.1", "G11.11", "E74.12", "E88", "N91.1", "E72.8", "E74.21",
        "E74.21", "E72.8", "E72.8", "N15.8", "-", "E27.1", "E25.8", "-", "E74.810",
        "E70.8", "E72.8", "E72.3", "E71.313", "E72.3", "E72.3", "D55.1", "-", "E74.8", "E72.1", "E74.8",
        "E88.8", "E70.1", "G61.0", "E70.2", "T67.5", "E83.11", "Z49.31", "-", "-",
        "D52.8", "E72.1", "-", "D57.1", "T59.6X1A", "E72.3", "E79.8", "E78.01", "-", "G25.8", "-", "E16.1",
        "E72.8", "E72.3", "-", "-", "-", "E72.4", "E72.4", "-",
        "Q87.8", "-", "E72.5", "E72.5", "E83.2", "-", "-", "E83.4", "Q87.1", "E03.1", "-", "-", "-", "Z93.2",
        "E72.0", "N02", "K72.0", "K90.83", "-", "B37.7",
        "E71.1", "-", "-", "-", "-", "-", "-", "Z94.0", "E70.8", "E72.8", "O14", "Q87.8", "H47.2", "E78.6",
        "G31.8", "G31.8", "E66.8", "G93.49", "E88.8", "-",
        "E88.1", "E25.0", "E88.8", "E71.310", "E71.39", "E71.3", "-", "E72.0", "E72.8", "E34.8", "E71.311",
        "D53.1", "E83.09", "-", "E83.0", "G31.8", "C43.9", "F15.959", "T51.1X1A", "E72.1",
        "-", "-", "E71.1", "E71.1", "D58.8", "G71.3", "E71.1", "E71.1", "E71.1", "E88.8", "E71.3", "-",
        "G71.3", "G71.3", "E74.4", "E71.318", "E88", "E72.1", "E72.1", "E88.8",
        "E76.210", "E71.311", "G23", "A15.0", "E88.42", "E71.3", "G71.3", "G71.3", "E72.2", "-", "Q87.8",
        "A69", "A89", "-", "-", "-", "E83.0", "E83.3", "Q04.8", "D53.0",
        "-", "T60.3X", "G20.A1", "E88.1", "Q25.0", "D64.0", "E75.27", "-", "K05.5", "-", "E71.51", "E71.5",
        "F84.9", "-", "E74.4", "E79.8", "E72.8", "E72.8", "E23", "-",
        "-", "-", "E72.53", "E72.53", "E83.42", "D35.2", "E72.8", "E66.8", "-", "E80", "N25.8", "E71.3",
        "E70.1", "G40.8", "G40.8", "E74.4", "E74.4", "E74.4", "-", "-",
        "G40", "N25.8", "N25.8", "-", "G93.8", "E72.3", "E77.8", "C49", "-", "G24.1", "G40.4", "Q87.8",
        "G24.1", "-", "K90.82", "E71.312", "-", "E71.312", "E77.1", "E78.0",
        "Q87.1", "K63.821", "K90.9", "-", "M51", "Q77.7", "G12", "E72.1", "-", "K03", "-", "-", "E25.0", "-",
        "G71.3", "-", "E74.8", "-", "-", "-",
        "E70.21", "E70.8", "E80.2", "E71.310", "-", "Q87.1", "E34.8", "Q87.5", "E79", "E79"
      )

      length(icd10s)

      finaltable <- cbind(finaltable, NA)
      colnames(finaltable)[3] <- "curation"
      manuallycurated <- cbind(lostcodes, icd10s, "manual")
      colnames(manuallycurated) <- colnames(finaltable)
      newfinal <- rbind(finaltable, manuallycurated)
      newfinal <- cbind(newfinal, substr(newfinal$ICD10, 1, 3))
      colnames(newfinal)[4] <- "threedigits"
      write.table(newfinal, "Data/Metabolome_HMDB_20220712/DiseaseNameICD10.txt",
        quote = F, sep = "\t",
        row.names = F
      )
      write.table(newfinal, "Data/Metabolome_HMDB_20220712/Disease_ICD10_translation.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
  }
}

if (args[1] == "microbiome") {
  if (args[2] == "DISBIOME") {
    if (args[3] == "0") {
      ## Obtain the name of the diseases ##
      ## Remove in the terminal the "[" and "]" characters at the beggining and end of the file that make the file look like having 0 rows
      ## Substitute each "}" by a new line in the terminal ##
      experiment <- read.csv2("Data/Microbiome_disbiome_20220714/experiment4",
        stringsAsFactors = F,
        sep = "\t", header = F
      )
      experiment[, 1] <- gsub(", \\{", "", experiment[, 1])
      experiment[, 1] <- gsub("\\{", "", experiment[, 1])
      texperiment <- c()
      for (a in 1:length(experiment[, 1])) {
        linea <- experiment[a, 1]
        if (length(grep("methodologic\nl_detail_id", linea))) {
          lineas <- c(
            gsub("experiment_id:", "", gsub(",methodologic\nl_detail_id:.+", "", linea)),
            gsub(".+,methodologic\nl_detail_id:", "", gsub(",qualitative_outcome:.+", "", linea)),
            gsub(".+,qualitative_outcome:", "", gsub(",disease_id:.+", "", linea)),
            gsub(".+,disease_id:", "", gsub(",meddra_level:.+", "", linea)),
            gsub(".+,meddra_level:", "", gsub(",meddra_id:.+", "", linea)),
            gsub(".+,meddra_id:", "", gsub(",location_id:.+", "", linea)),
            gsub(".+,location_id:", "", gsub(",disease_name:.+", "", linea)),
            gsub(".+,disease_name:", "", gsub(",organism_id:.+", "", linea)),
            gsub(".+,organism_id:", "", gsub(",organism_name:.+", "", linea)),
            gsub(".+,organism_name:", "", gsub(",organism_ncbi_id:.+", "", linea)),
            gsub(".+,organism_ncbi_id:", "", gsub(",subject_value:.+", "", linea)),
            gsub(".+,subject_value:", "", gsub(",control_value:.+", "", linea)),
            gsub(".+,control_value:", "", gsub(",ratio:.+", "", linea)),
            gsub(".+,ratio:", "", gsub(",method_name:.+", "", linea)),
            gsub(".+,method_name:", "", gsub(",sample_name:.+", "", linea)),
            gsub(".+,sample_name:", "", gsub(",host_type:.+", "", linea)),
            gsub(".+,host_type:", "", gsub(",host_id:.+", "", linea)),
            gsub(".+,host_id:", "", gsub(",publication_id:.+", "", linea)),
            gsub(".+,publication_id:", "", gsub(",control_name:.+", "", linea)),
            gsub(".+,control_name:", "", gsub(",response_name:.+", "", linea)),
            gsub(".+,response_name:", "", gsub(",response_unit:.+", "", linea)),
            gsub(".+,response_unit:", "", linea)
          )
        }
        if (length(grep("methodological_detail_id", linea))) {
          lineas <- c(
            gsub("experiment_id:", "", gsub(",methodological_detail_id:.+", "", linea)),
            gsub(".+,methodological_detail_id:", "", gsub(",qualitative_outcome:.+", "", linea)),
            gsub(".+,qualitative_outcome:", "", gsub(",disease_id:.+", "", linea)),
            gsub(".+,disease_id:", "", gsub(",meddra_level:.+", "", linea)),
            gsub(".+,meddra_level:", "", gsub(",meddra_id:.+", "", linea)),
            gsub(".+,meddra_id:", "", gsub(",location_id:.+", "", linea)),
            gsub(".+,location_id:", "", gsub(",disease_name:.+", "", linea)),
            gsub(".+,disease_name:", "", gsub(",organism_id:.+", "", linea)),
            gsub(".+,organism_id:", "", gsub(",organism_name:.+", "", linea)),
            gsub(".+,organism_name:", "", gsub(",organism_ncbi_id:.+", "", linea)),
            gsub(".+,organism_ncbi_id:", "", gsub(",subject_value:.+", "", linea)),
            gsub(".+,subject_value:", "", gsub(",control_value:.+", "", linea)),
            gsub(".+,control_value:", "", gsub(",ratio:.+", "", linea)),
            gsub(".+,ratio:", "", gsub(",method_name:.+", "", linea)),
            gsub(".+,method_name:", "", gsub(",sample_name:.+", "", linea)),
            gsub(".+,sample_name:", "", gsub(",host_type:.+", "", linea)),
            gsub(".+,host_type:", "", gsub(",host_id:.+", "", linea)),
            gsub(".+,host_id:", "", gsub(",publication_id:.+", "", linea)),
            gsub(".+,publication_id:", "", gsub(",control_name:.+", "", linea)),
            gsub(".+,control_name:", "", gsub(",response_name:.+", "", linea)),
            gsub(".+,response_name:", "", gsub(",response_unit:.+", "", linea)),
            gsub(".+,response_unit:", "", linea)
          )
        }
        texperiment <- rbind(texperiment, lineas)
        print(paste(round((a / length(experiment[, 1])) * 100, 2), "%", sep = ""))
      }
      colnames(texperiment) <- gsub(":.+", "", strsplit(experiment[2, 1], ",")[[1]])
      ## We have realized that in the first row there is a substitution of a letter by \n ##
      texperiment[1, 10] <- "Lactobacillus"
      write.table(texperiment, "Data/Microbiome_disbiome_20220714/DiseaseMicrobeTable.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
    ## Get the CUIs looking for the name of the disease ##
    if (as.character(args[3]) == "1") {
      ## Load UMLS ##
      umls <- fread("MRCONSO.RRF", stringsAsFactors = F, sep = "|")
      umls$V15 <- tolower(umls$V15)
      ## Load disease-microbe association and select the diseases of interest ##
      microbiome <- read.csv2("Data/Microbiome_disbiome_20220714/DiseaseMicrobeTable.txt",
        stringsAsFactors = F, sep = "\t"
      )
      thediseases <- unique(tolower(microbiome$disease_name))
      for (a in 1:length(thediseases)) {
        thegreps <- unique(umls$V1[grep(thediseases[a], umls$V15)])
        if (length(thegreps) == 0) {
          tablagreps <- cbind(thediseases[a], "")
        }
        if (length(thegreps) > 0) {
          tablagreps <- cbind(thediseases[a], thegreps)
        }
        write.table(tablagreps, "Intermediate_data/microbiomedisbiome20220714_alldata_greps.txt",
          quote = F,
          sep = "\t", row.names = F, col.names = F, append = T
        )
        thewhichs <- unique(umls$V1[which(umls$V15 == thediseases[a])])
        if (length(thewhichs) == 0) {
          tablawhichs <- cbind(thediseases[a], "")
        }
        if (length(thewhichs) > 0) {
          tablawhichs <- cbind(thediseases[a], thewhichs)
        }
        write.table(tablawhichs, "Intermediate_data/microbiomedisbiome20220714_alldata_whichs.txt",
          quote = F,
          sep = "\t", row.names = F, col.names = F, append = T
        )
        print(paste(round((a / length(thediseases) * 100), 2), "%", sep = ""))
      }
    }
    ## Get for each disease their corresponding ICD9 and ICD10 ##
    if (as.character(args[3]) == "2") {
      mrconsos <- fread("MRCONSO_ICDs.txt", stringsAsFactors = F, sep = "|")
      ## Work the whichs ##
      thewhichs <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_whichs.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      thewhichs <- thewhichs[which(thewhichs$V2 != "")]
      thediseases <- unique(thewhichs$V1)
      for (a in 1:length(thediseases)) {
        ## We select the CUIs associated with the disease
        cuis <- thewhichs$V2[which(thewhichs$V1 == thediseases[a])]
        ## Get the ICD9 and ICD10, since several cuis can refer to the same disease, we do a loop
        icd9s <- c()
        icd10s <- c()
        for (b in 1:length(cuis)) {
          cual <- which(mrconsos$V1 == cuis[b])
          if (length(cual) > 0) {
            submat <- mrconsos[cual]
            ## ICD9 ##
            if (length(which(submat$V12 == "ICD9CM")) == 0) {
              icd9 <- ""
            }
            if (length(which(submat$V12 == "ICD9CM")) > 0) {
              icd9 <- submat$V14[which(submat$V12 == "ICD9CM")]
            }
            icd9s <- unique(c(icd9s, icd9))
            if (length(which(icd9s == "")) > 0) {
              icd9s <- icd9s[-which(icd9s == "")]
            }
            ## ICD10 ##
            if (length(which(submat$V12 == "ICD10CM")) == 0) {
              icd10cm <- ""
            }
            if (length(which(submat$V12 == "ICD10CM")) > 0) {
              icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
            }
            if (length(which(submat$V12 == "ICD10")) == 0) {
              icd10 <- ""
            }
            if (length(which(submat$V12 == "ICD10")) > 0) {
              icd10 <- submat$V14[which(submat$V12 == "ICD10")]
            }
            icd10s <- unique(c(icd10s, icd10, icd10cm))
            if (length(which(icd10s == "")) > 0) {
              icd10s <- icd10s[-which(icd10s == "")]
            }
          }
        }
        if (length(icd9s) > 0) {
          icd9tab <- cbind(thediseases[a], icd9s)
          write.table(icd9tab, "Intermediate_data/microbiomedisbiome20220714_alldata_whichs_ICD9.txt",
            quote = F, sep = "\t", row.names = F, col.names = F, append = T
          )
        }
        if (length(icd10s) > 0) {
          icd10tab <- cbind(thediseases[a], icd10s)
          write.table(icd10tab, "Intermediate_data/microbiomedisbiome20220714_alldata_whichs_ICD10.txt",
            quote = F, sep = "\t", row.names = F, col.names = F, append = T
          )
        }
        print(paste("Whichs --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
      }
      ## Work the greps ##
      thegreps <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_greps.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      thegreps <- thegreps[which(thegreps$V2 != "")]
      thediseases <- unique(thegreps$V1)
      for (a in 1:length(thediseases)) {
        cuis <- thegreps$V2[which(thegreps$V1 == thediseases[a])]
        ## Get the ICD9 and ICD10
        icd9s <- c()
        icd10s <- c()
        for (b in 1:length(cuis)) {
          cual <- which(mrconsos$V1 == cuis[b])
          if (length(cual) > 0) {
            submat <- mrconsos[cual]
            ## ICD9 ##
            if (length(which(submat$V12 == "ICD9CM")) == 0) {
              icd9 <- ""
            }
            if (length(which(submat$V12 == "ICD9CM")) > 0) {
              icd9 <- submat$V14[which(submat$V12 == "ICD9CM")]
            }
            icd9s <- unique(c(icd9s, icd9))
            if (length(which(icd9s == "")) > 0) {
              icd9s <- icd9s[-which(icd9s == "")]
            }
            ## ICD10 ##
            if (length(which(submat$V12 == "ICD10CM")) == 0) {
              icd10cm <- ""
            }
            if (length(which(submat$V12 == "ICD10CM")) > 0) {
              icd10cm <- submat$V14[which(submat$V12 == "ICD10CM")]
            }
            if (length(which(submat$V12 == "ICD10")) == 0) {
              icd10 <- ""
            }
            if (length(which(submat$V12 == "ICD10")) > 0) {
              icd10 <- submat$V14[which(submat$V12 == "ICD10")]
            }
            icd10s <- unique(c(icd10s, icd10, icd10cm))
            if (length(which(icd10s == "")) > 0) {
              icd10s <- icd10s[-which(icd10s == "")]
            }
          }
        }
        if (length(icd9s) > 0) {
          icd9tab <- cbind(thediseases[a], icd9s)
          write.table(icd9tab, "Intermediate_data/microbiomedisbiome20220714_alldata_greps_ICD9.txt",
            quote = F, sep = "\t", row.names = F, col.names = F, append = T
          )
        }
        if (length(icd10s) > 0) {
          icd10tab <- cbind(thediseases[a], icd10s)
          write.table(icd10tab, "Intermediate_data/microbiomedisbiome20220714_alldata_greps_ICD10.txt",
            quote = F, sep = "\t", row.names = F, col.names = F, append = T
          )
        }
        print(paste("Greps --> ", round((a / length(thediseases)) * 100, 2), "%", sep = ""))
      }
    }
    ## Check if the greps identify associations not found with the whichs ##
    if (as.character(args[3]) == "3") {
      ## ICD 9 ##
      ## Whichs ##
      thewhichs9 <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_whichs_ICD9.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      thewhichs9diseases <- unique(thewhichs9$V1)
      whichs9_1to1 <- c()
      for (a in 1:length(thewhichs9diseases)) {
        qwhich <- thewhichs9$V2[which(thewhichs9$V1 == thewhichs9diseases[a])]
        theqwhich <- unique(substring(qwhich, 1, 3))
        if (length(theqwhich) > 1) {
          theqwhich <- paste(theqwhich, collapse = ";")
        }
        whichs9_1to1 <- rbind(whichs9_1to1, c(thewhichs9diseases[a], theqwhich, "exact"))
      }
      ## Greps ##
      thegreps9 <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_greps_ICD9.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      thegreps9diseases <- unique(thegreps9$V1)
      greps9_1to1 <- c()
      for (a in 1:length(thegreps9diseases)) {
        qwhich <- thegreps9$V2[which(thegreps9$V1 == thegreps9diseases[a])]
        theqwhich <- unique(substring(qwhich, 1, 3))
        if (length(theqwhich) > 1) {
          theqwhich <- paste(theqwhich, collapse = ";")
        }
        greps9_1to1 <- rbind(greps9_1to1, c(thegreps9diseases[a], theqwhich, "not-exact"))
      }
      ## Are the greps adding new diseases?
      newdiseases <- setdiff(greps9_1to1[, 1], whichs9_1to1[, 1])
      greps9_1to1 <- as.data.table(greps9_1to1)
      setkey(greps9_1to1, "V1")
      pnewgreps9 <- greps9_1to1[newdiseases]
      ## Manually curate this set ##
      write.table(pnewgreps9, "Intermediate_data/microbiomedisbiome20220714_alldata_new_greps_ICD9.txt",
        quote = F, sep = "\t", row.names = F, col.names = F
      )
      pnewgreps9[1:10, c(1, 2)]
      dim(pnewgreps9)
      ## How we code the mappings of the codes identified using grep:
      ## If the code identified with grep is correct --> correct
      ## If the code is among the codes identified --> correct-manual selection
      ## If none of the codes is the selected one --> manually-corrected
      codigos <- c("")
      pnewgreps9$V2 <- codigos
      seleccion <- c("")
      pnewgreps9$V3 <- seleccion
      ## Write the table again ##

      ## ICD 10 ##
      ## Whichs ##
      thewhichs10 <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_whichs_ICD10.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      thewhichs10diseases <- unique(thewhichs10$V1)
      whichs10_1to1 <- c()
      for (a in 1:length(thewhichs10diseases)) {
        qwhich <- thewhichs10$V2[which(thewhichs10$V1 == thewhichs10diseases[a])]
        theqwhich <- unique(substring(qwhich, 1, 3))
        if (length(theqwhich) > 1) {
          theqwhich <- paste(theqwhich, collapse = ";")
        }
        whichs10_1to1 <- rbind(whichs10_1to1, c(thewhichs10diseases[a], theqwhich, "exact"))
      }
      ## Greps ##
      thegreps10 <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_greps_ICD10.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      thegreps10diseases <- unique(thegreps10$V1)
      greps10_1to1 <- c()
      for (a in 1:length(thegreps10diseases)) {
        qwhich <- thegreps10$V2[which(thegreps10$V1 == thegreps10diseases[a])]
        theqwhich <- unique(substring(qwhich, 1, 3))
        if (length(theqwhich) > 1) {
          theqwhich <- paste(theqwhich, collapse = ";")
        }
        greps10_1to1 <- rbind(greps10_1to1, c(thegreps10diseases[a], theqwhich, "not-exact"))
      }
      ## Are the greps adding new diseases?
      newdiseases <- setdiff(greps10_1to1[, 1], whichs10_1to1[, 1])
      greps10_1to1 <- as.data.table(greps10_1to1)
      setkey(greps10_1to1, "V1")
      pnewgreps10 <- greps10_1to1[newdiseases]
      ## Manually curate this set ##
      write.table(pnewgreps10, "Intermediate_data/microbiomedisbiome20220714_alldata_new_greps_ICD10.txt",
        quote = F, sep = "\t", row.names = F, col.names = F
      )
      pnewgreps10[21:32, c(1, 2)]
      dim(pnewgreps10)
      ## How we code the mappings of the codes identified using grep:
      ## If the code identified with grep is correct --> correct
      ## If the code is among the codes identified --> correct-manual selection
      ## If none of the codes is the selected one --> manually-corrected
      ## Including those with duplicated ICD10 codes ##
      mirna10 <- cbind(read.csv2("Intermediate_data/miRNA_HMDD20220711_beforeremovingdoubleassociations.txt",
        stringsAsFactors = F, sep = "\t"
      ), "miRNA")
      colnames(mirna10)[3] <- "source"
      metab10 <- cbind(read.csv2("Intermediate_data/metabolome_HMDB_20220712_beforeremovingdoubleassociations.txt",
        stringsAsFactors = F, sep = "\t"
      ), "metabolome")
      colnames(metab10)[3] <- "source"
      drug10 <- cbind(read.csv2("Intermediate_data/Drugs_Ruiz2021_beforeremovingdoubleassociations.txt",
        stringsAsFactors = F, sep = "\t"
      ), "drugs")
      colnames(drug10)[3] <- "source"
      symptom10 <- cbind(read.csv2("Intermediate_data/Symptoms_beforeremovingdoubleassociations.txt",
        stringsAsFactors = F, sep = "\t"
      ), "symptoms")
      colnames(symptom10)[3] <- "source"
      previousdiseases <- rbind(mirna10, metab10, drug10, symptom10)
      previousdiseases$Name <- tolower(previousdiseases$Name)
      if (length(which(duplicated(previousdiseases[, 1:2]))) > 0) {
        previousdiseases <- previousdiseases[-which(duplicated(previousdiseases[, 1:2])), ]
      }
      previousdiseases <- as.data.table(previousdiseases)
      setkey(previousdiseases, "Name")
      ## Check if there are diseases already previously classified ##
      comunes <- intersect(tolower(pnewgreps10$V1), previousdiseases$Name)
      rbind(
        previousdiseases[which(previousdiseases$Name == "inflammatory bowel disease"), ],
        previousdiseases[which(previousdiseases$Name == "smoking"), ],
        previousdiseases[which(previousdiseases$Name == "human papilloma virus infection"), ],
        previousdiseases[which(previousdiseases$Name == "atrial fibrillation"), ]
      )

      codigos <- c(
        "C32", "K52", "L20", "B16;B19", "K12", "J03", "Q39;K23;B57", "C20", "M45", "N34;M80;Z78",
        "K12", "J44", "Z94", "Z72", "O03;N96;O20", "A59", "R87", "C16", "J44", "N31",
        "C17", "J21;J84;J68", "M41", "N97", "C73", "K08", "I48", "J22", "E10;E13", "O21;O21",
        "K12", "F06;G31;R39"
      )
      pnewgreps10$V2 <- codigos
      seleccion <- c(
        "manually-corrected", "correct-manual selection", "correct-manual selection", "not-exact", "correct",
        "correct", "not-exact", "manually-corrected", "correct", "not-exact",
        "correct-manual selection", "manually-corrected", "correct-manual selection", "manually-corrected",
        "not-exact", "correct", "manually-corrected", "manually-corrected", "correct", "correct",
        "correct-manual selection", "not-exact", "correct", "correct", "manually-corrected", "correct",
        "correct", "correct", "not-exact", "not-exact",
        "correct", "not-exact"
      )
      pnewgreps10$V3 <- seleccion
      length(codigos)
      length(seleccion)
      ## Write the table again ##
      write.table(pnewgreps10, "Intermediate_data/microbiomedisbiome20220714_alldata_new_greps_ICD10.txt",
        quote = F, sep = "\t", row.names = F, col.names = F
      )
    }
    ## We finally add a step of manual curation ##
    if (as.character(args[3]) == "4") {
      ## ICD 10 ##
      directlymatched <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_whichs_ICD10.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )
      diseases <- unique(directlymatched$V1)
      onetoonedirectlymatched <- c()
      for (a in 1:length(diseases)) {
        cuales <- which(directlymatched$V1 == diseases[a])
        enfs <- directlymatched$V2[cuales]
        ## To verify that no . preceeds a - ##
        if (length(intersect(grep("\\.", enfs), grep("-", enfs))) > 0) {
          print(paste(a, ":", sep = ""))
          print(enfs)
        }
        enfs <- unique(gsub("\\..+", "", enfs))
        onetoonedirectlymatched <- rbind(onetoonedirectlymatched, c(diseases[a], paste(enfs, collapse = ";")))
      }
      ## Those having a range of diseases ##
      previousdiseases[intersect(
        onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][, 1],
        previousdiseases$Name
      )]
      dim(onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ])
      onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), ][1:7, ]
      onetoonedirectlymatched[grep("-", onetoonedirectlymatched[, 2]), 2] <- c(
        "B20", "A15-A19", "I10", "N73",
        "M19", "C50", "N20-N23"
      )
      ## Those with duplicated codes ##
      previousdiseases[intersect(
        onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), ][, 1],
        previousdiseases$Name
      )]
      dim(onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), ])
      onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), ][1:10, ]
      simplificados <- c("R53", "I70", "K55", "L20", "I25", "A71", "I25", "F50", "L63", "M81")
      length(simplificados)
      onetoonedirectlymatched[grep(";", onetoonedirectlymatched[, 2]), 2] <- simplificados
      ## Add the new diseases with grep ##
      newlyadded <- fread("Intermediate_data/microbiomedisbiome20220714_alldata_new_greps_ICD10.txt",
        stringsAsFactors = F, sep = "\t", header = F
      )[, c(1:3)]
      ## Together before removing the diseases associated to more than con ICD10 code ##
      together_pre <- rbind(onetoonedirectlymatched, newlyadded[grep("correct", newlyadded$V3), 1:2])
      colnames(together_pre) <- c("Name", "ICD10")
      write.table(together_pre,
        "Intermediate_data/microbiomedisbiome20220714_beforeremovingdoubleassociations.txt",
        quote = F,
        sep = "\t", row.names = F
      )
      ## If there are still diseases with more than con ICD10 code remove them ##
      if (length(grep("-", onetoonedirectlymatched[, 2])) > 0) {
        onetoonedirectlymatched <- onetoonedirectlymatched[-grep("-", onetoonedirectlymatched[, 2]), ]
      }
      ## Add the new diseases with grep ##
      together <- rbind(onetoonedirectlymatched, newlyadded[grep("correct", newlyadded$V3), 1:2])
      colnames(together) <- c("Name", "ICD10")
      ## Save the disease name table ##
      write.table(together, "Data/Microbiome_disbiome_20220714/DiseaseNameICD10.txt",
        quote = F, sep = "\t",
        row.names = F
      )
    }
    ## Last manual curations ##
    if (as.character(args[3]) == "5") {
      microbiome <- fread("Data/Microbiome_disbiome_20220714/DiseaseMicrobeTable.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      ## Select only Faeces samples ##
      microbiome <- microbiome[which(microbiome$sample_name == "Faeces")]
      thediseases <- unique(tolower(microbiome$disease_name))
      nametoicd <- fread("Data/Microbiome_disbiome_20220714/DiseaseNameICD10.txt",
        stringsAsFactors = F,
        sep = "\t"
      )
      lostassociations <- setdiff(thediseases, nametoicd$Name)
      ## Load the dictionary ##

      newassociations <- cbind(lostassociations, c(
        "K90", "K90", "B19", NA, "L20", "K50", "A04", "K75", "A15", "G47",
        "Q43", "K83", "M08", "K86", "N04", "B96", "R06", "G23", NA, "E34",
        NA, "Z77", NA, "J21", "P36", NA, NA, NA, "G40", "C22",
        "H06", "G47", "A04", NA, "A07", "E85", "D83", "B96", "O24", "G13",
        "K52", "I63", NA, "N95", "F43", "G40", "H20", "M35", "I63", "D69",
        NA, NA, "R11", "F43", "E30", "N18", "C18", "E66", "U07", "J10", NA
      ))
      colnames(newassociations) <- colnames(nametoicd)
      nametoicd <- rbind(nametoicd, newassociations)
      write.table(nametoicd, "Data/Microbiome_disbiome_20220714/Disease_ICD10_translation.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
  }
  if (args[2] == "GMMAD") {
    ## Load the microbe information ##
    microbes <- fread("Microbiome_GMMAD_20240613/disease_species.csv", stringsAsFactors = F)
    distab <- microbes[, 1:2]
    distab <- distab[-which(duplicated(distab))]
    terms <- c()
    for (a in 1:length(distab$disease)) {
      if (length(which(dictio$disease == tolower(distab$disease)[a])) > 0) {
        terms <- c(terms, dictio$icd10[which(dictio$disease == tolower(distab$disease)[a])])
      }
      if (length(which(dictio$disease == tolower(distab$disease)[a])) == 0) {
        terms <- c(terms, NA)
      }
    }
    distab <- cbind(distab, terms)
    distab <- distab[order(distab$disease)]
    distab$terms[which(is.na(distab$terms))] <- c(
      NA, NA, NA, NA, "A04", NA, NA, NA, "B20", "B20",
      NA, "D89", "P07", "P07", "K52", "E66", "E70", "C91", NA, NA,
      "E43", "B96", "K90", "M45", NA, NA, NA
    )
    distab <- distab[, 2:3]
    colnames(distab)[2] <- "icd10"
    write.table(distab, "Microbiome_GMMAD_20240613/Disease_ICD10_translation.txt",
      quote = F, sep = "\t",
      row.names = F
    )
  }
}

if (args[1] == "methylation") {
  if (args[2] == "EWASdb") {
    ## Open the dictionary ##
    dictio <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
    setkey(dictio, "disease")
    ## Load the table with the phenotype information ##
    tabla <- fread("Data/Methylation_EWASdb_20220701/phenotype.csv", stringsAsFactors = F, sep = ";")
    tabla <- tabla[, c(1, 2, 4, 5, 6, 7)]
    table(tabla$super_class)
    ## Select only those EWAS studying diseases or traits ##
    tabla <- tabla[unique(c(which(tabla$super_class == "disease"), which(tabla$super_class == "trait")))]
    distab <- tabla[which(tabla$super_class == "disease")]
    ## Which of the EWAS have a "control" or "normal" condition for the comparison? ##
    withcons <- unique(c(
      grep("control", distab$group1, ignore.case = T), grep("control", distab$group2, ignore.case = T),
      grep("normal", distab$group1, ignore.case = T), grep("normal", distab$group2, ignore.case = T),
      grep("health", distab$group1, ignore.case = T), grep("health", distab$group2, ignore.case = T)
    ))
    thediseases <- unique(tolower(distab$class[withcons]))
    thediseases <- unique(c(thediseases, setdiff(unique(tolower(distab$class)), thediseases)))
    icd10s <- dictio[thediseases]
    ## Number of diseases without known translation ##
    length(icd10s$disease[which(is.na(icd10s$icd10))])
    icd10s[which(is.na(icd10s$icd10))][111:118]

    codes <- c(
      "C76.0", "Q99.2", "Q92.3", "M32.9", "J30.9", "D48.9", "Z91.01", "C71.9", "M81.0", "G20",
      "Q86.0", "C22", "J30", "M35", NA, "I25", "Q87.19", "O14.90", "B96.81", "H35",
      "C53", "Q89.8", "G93.32", "F17.210", "C34.9", "D13.4", "N87.0", "K76.0", NA, "C15.9",
      "K74", "C92", "C64", "C17", "C11", "M19.90", "D05", "F30", "C64", NA,
      "Q87.3", NA, "E28.2", "C56", "C18", NA, "F10", "Q90", "G93.32", "O31.8",
      "J44.9", "D83.9", "F79", "Q99.2", "M32", "Q86.0", "C34.90", "C72.9", "C10.8", "Q87.8",
      "N02", "C20", "C74", "F41", "G10", "C56", "Q05.7", "I09.9", "C16", "E23.0",
      "C18", "L40", "C73", NA, NA, "C71", "E34", NA, "D36", "D35.2",
      "D84.8", "C92", "C41.9", "B20", "C71.9", "C25.3", "B66", NA, NA, "D44.8",
      NA, NA, NA, NA, NA, NA, NA, "C84", "Q07.9", "C49.9",
      "A15", "C56", NA, "C15.9", "C72.9", "C16", "C71", "O77", NA, NA,
      "O99", "C44", "C71", "M06", NA, NA, "B20", "C95"
    )

    length(codes)

    icd10con <- icd10s[which(is.na(icd10s$icd10) == FALSE)][, 1:2]
    icd10sin <- cbind(icd10s$disease[which(is.na(icd10s$icd10))], codes)
    colnames(icd10sin) <- colnames(icd10con)
    theicd10s <- rbind(icd10con, icd10sin)
    ## Link the phenotype table with the icds
    ficd10 <- theicd10s$icd10
    names(ficd10) <- theicd10s$disease
    distab <- cbind(as.character(ficd10[tolower(distab$class)]), distab)
    ## remove those without a translation to ICD10 ##
    if (length(which(is.na(distab$V1))) > 0) {
      distab <- distab[-which(is.na(distab$V1))]
    }
    ## select those where there is a comparison to a control group ##
    withcons <- unique(c(
      grep("control", distab$group1, ignore.case = T), grep("control", distab$group2, ignore.case = T),
      grep("normal", distab$group1, ignore.case = T), grep("normal", distab$group2, ignore.case = T),
      grep("health", distab$group1, ignore.case = T), grep("health", distab$group2, ignore.case = T)
    ))
    ## Work with those that have controls ##
    withcontrols <- distab[withcons, ]
    withcontrols$V1[c(142, 145)] <- "B18"
    withcontrols$class[c(142, 145)] <- "chronic hepatitis C"
    withcontrols$V1[144] <- "B18"
    withcontrols$class[144] <- "chronic hepatitis B"
    withcontrols[321:323, c(1, 5:7)]
    withcon_ind <- c(
      6:11, 14, 21:24, 26:30, 33:36, 38:59, 61:76, 78, 80:109, 111:113, 115:121, 123:133,
      138:140, 142, 144, 145, 147:164, 166:187, 190:302, 304, 306, 307, 311:323
    )

    ## Work with those that apparently do not have controls ##
    withoutcontrols <- distab[-withcons, ]
    withoutcontrols[321:326, c(1, 5:7)]
    withoutcon_ind <- c(
      7:11, 16, 17, 27, 32, 33, 35, 36, 38, 42, 44, 48:51, 75, 79, 93, 101, 112, 127:129,
      159, 166:168, 185:191, 195, 196, 199, 212:213, 246:249, 260, 266, 269, 270, 280
    )

    ## Put together those with and without controls ##
    distab <- rbind(withcontrols[withcon_ind], withoutcontrols[withoutcon_ind])
    colnames(distab)[1] <- "icd10"
    write.table(distab, "Data/Methylation_EWASdb_20220701/icd10_phenotype.txt",
      quote = F, sep = "\t",
      row.names = F
    )
    ## Add the terms to the dictionary ##
    dictio <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F, sep = "\t")
    distab2 <- distab[, c(1, 5)]
    distab2$class <- tolower(distab2$class)
    distab2$icd10 <- substr(distab2$icd10, 1, 3)
    if (length(which(duplicated(distab2))) > 0) {
      distab2 <- distab2[-which(duplicated(distab2))]
    }
    comunes <- intersect(dictio$disease, distab2$class)
    nuevos <- setdiff(distab2$class, dictio$disease)
    for (a in 1:length(comunes)) {
      dictio$source[which(dictio$disease == comunes[a])] <- paste(dictio$source[which(dictio$disease == comunes[a])],
        "methylome",
        sep = ";"
      )
    }
    ## Load the colors and categories ##
    translation <- fread("Intermediate_data/ICD10_category_colors.txt", stringsAsFactors = F)
    setkey(translation, "icd10")
    newtodictio <- c()
    for (a in 1:length(nuevos)) {
      newtodictio <- rbind(
        newtodictio,
        c(
          as.character(distab2[which(distab2$class == nuevos[a]), 2:1]), "methylome",
          as.character(translation[as.character(distab2[which(distab2$class == nuevos[a]), 1]), c(3, 4, 2)])
        )
      )
    }
    colnames(newtodictio) <- colnames(dictio)
    dictio <- rbind(dictio, newtodictio)
    write.table(dictio, "DiseaseName_ICD10_dictionary.txt", quote = F, sep = "\t", row.names = F)

    ## load icd10 - EWAS association ##
    distab <- fread("Data/Methylation_EWASdb_20220701/icd10_phenotype.txt", stringsAsFactors = F)
    ## transform the disease names into icd10 codes ##
    methylation <- fread("Data/Methylation_EWASdb_20220701/t_result.txt", stringsAsFactors = F, sep = "\t")
    indices <- c()
    icd10 <- c()
    for (a in 1:length(distab$ewas_id)) {
      indices <- c(indices, which(methylation$EWAS_ID == distab$ewas_id[a]))
      icd10 <- c(icd10, rep(
        substr(distab$icd10[a], 1, 3),
        length(which(methylation$EWAS_ID == distab$ewas_id[a]))
      ))
      print(paste(round((a / length(distab$ewas_id)) * 100, 2), "%", sep = ""))
    }
    methylation <- methylation[indices]
    methylation <- cbind(icd10, methylation)
    if (dim(methylation)[2] != 5) {
      ## if we want to work with the t-statistic anotate where is the control,
      ## depending on if it is in group1 or group2 the direction of the t-value will change ##
      distab <- fread("Data/Methylation_EWASdb_20220701/icd10_phenotype.txt", stringsAsFactors = F)
      ## check the platforms used for each ewas ##
      ## get the indexes ##
      one <- unique(c(
        grep("control", distab$group1, ignore.case = T),
        grep("normal", distab$group1, ignore.case = T), grep("health", distab$group1, ignore.case = T)
      ))
      two <- unique(c(
        grep("control", distab$group2, ignore.case = T),
        grep("normal", distab$group2, ignore.case = T), grep("health", distab$group2, ignore.case = T)
      ))
      removelater <- distab$ewas_id[intersect(one, two)]
      distab <- distab[-intersect(one, two)]
      ## remove the ewas from the experiment table ##
      if (length(intersect(methylation$EWAS_ID, removelater)) > 0) {
        for (a in 1:length(removelater)) {
          methylation <- methylation[-which(methylation$EWAS_ID == removelater[a]), ]
        }
      }
      one <- unique(c(
        grep("control", distab$group1, ignore.case = T),
        grep("normal", distab$group1, ignore.case = T), grep("health", distab$group1, ignore.case = T)
      ))
      two <- unique(c(
        grep("control", distab$group2, ignore.case = T),
        grep("normal", distab$group2, ignore.case = T), grep("health", distab$group2, ignore.case = T)
      ))
      ## the comparison is group2 vs. group1, if group1 is higher the tval is negative ##
      ## If the healthy is in group2 multiply by -1
      intwo <- distab$ewas_id[two]
      for (a in 1:length(intwo)) {
        methylation$T_statistics[which(methylation$EWAS_ID == intwo[a])] <- (methylation$T_statistics[which(methylation$EWAS_ID == intwo[a])] *
          (-1))
      }
      ## No those without the term of interest ##
      revisar <- setdiff(1:length(distab$group1), unique(c(one, two)))
      pendientes <- distab[revisar]
      if (length(which(pendientes$ewas_id == "EWAS629")) > 0) {
        pendientes <- pendientes[-which(pendientes$ewas_id == "EWAS629")]
      }
      ensegundo <- c(1:6, 11:15, 17:19, 22, 24:26, 28, 32:36, 38, 39, 41, 43:47, 50, 51)
      intwo <- pendientes$ewas_id[ensegundo]
      for (a in 1:length(intwo)) {
        methylation$T_statistics[which(methylation$EWAS_ID == intwo[a])] <- (methylation$T_statistics[which(methylation$EWAS_ID == intwo[a])] *
          (-1))
      }
      ## remove the ewas that was wrong ##
      if (length(which(methylation$EWAS_ID == "EWAS629")) > 0) {
        methylation <- methylation[-which(methylation$EWAS_ID == "EWAS629"), ]
      }
      methylation2 <- methylation[, c(1:3, 6:8, 11, 12)]
      write.table(methylation,
        "Data/Methylation_EWASdb_20220701/ICD10_methylome_associations_duplicated_associations.txt",
        quote = F, sep = "\t", row.names = F
      )
      ewasbyicd10 <- methylation[, .(.N), by = .(icd10, EWAS_ID)]
      ewasbyicd10 <- ewasbyicd10[order(ewasbyicd10$N, decreasing = T)]
      hist(table(ewasbyicd10$icd10))
      ## get the used platforms ##
      methylation <- methylation[, 1:2]
      if (length(which(duplicated(methylation))) > 0) {
        methylation <- methylation[-which(duplicated(methylation)), ]
      }
      phenotype <- fread("Data/Methylation_EWASdb_20220701/phenotype.csv", stringsAsFactors = F)
      setkey(phenotype, "ewas_id")
      methylation <- cbind(methylation, gsub("_.+", "", phenotype[methylation$EWAS_ID]$gse))
      ewasgse <- cbind(methylation, NA, NA)
      colnames(ewasgse) <- c("icd10", "ewas", "gse", "platform", "size")
      ## Load all the GSE for each platform ##
      gpl13534 <- fread("Data/Methylation_EWASdb_20220701/GPL13534.txt",
        stringsAsFactors = F, sep = "F",
        header = F
      )
      gpl13534 <- gsub(".+ ", "", gpl13534$V1[grep("Platform_series_id", gpl13534$V1)])
      gpl21145 <- fread("Data/Methylation_EWASdb_20220701/GPL21145.txt",
        stringsAsFactors = F, sep = "F",
        header = F
      )
      gpl21145 <- gsub(".+ ", "", gpl21145$V1[grep("Platform_series_id", gpl21145$V1)])
      ## get the numbers ##
      smallone <- intersect(gpl13534, unique(ewasgse$gse))
      for (a in 1:length(smallone)) {
        ewasgse$platform[which(ewasgse$gse == smallone[a])] <- "GPL13534"
        ewasgse$size[which(ewasgse$gse == smallone[a])] <- 450000
      }
      bigone <- intersect(gpl21145, unique(ewasgse$gse))
      for (a in 1:length(bigone)) {
        ewasgse$platform[which(ewasgse$gse == bigone[a])] <- "GPL21145"
        ewasgse$size[which(ewasgse$gse == bigone[a])] <- 850000
      }
      tamano <- c()
      for (a in 1:length(ewasgse$ewas)) {
        if (length(which(phenotype$ewas_id == ewasgse$ewas[a])) == 0) {
          print(ewasgse$ewas[a])
        }
        tamano <- rbind(tamano, phenotype[which(phenotype$ewas_id == ewasgse$ewas[a]), c(9:10)])
      }
      ewasgse <- cbind(ewasgse, tamano)
      write.table(ewasgse, "Data/Methylation_EWASdb_20220701/EWAS_platform_associations.txt",
        quote = F,
        sep = "\t", row.names = F
      )
    }
  }
  if (args[2] == "EWASAtlas") {
    ## Load the dictionary ##
    dictio <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
    setkey(dictio, "disease")
    ## Load the metadata ##
    studies <- fread("Data/Methylation_EWASAtlas_20240624/EWAS_Atlas_associations.tsv", stringsAsFactors = F)
    studies$Trait <- tolower(studies$Trait)
    intersect(dictio$disease, studies$Trait)
    unique(studies$Trait)
  }

  if (args[2] == "TheEWASCatalog") {
    ## Load the dictionary ##
    dictio <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
    setkey(dictio, "disease")
    ## Load the metadata ##
    studies <- fread("Data/Methylation_TheEWASCatalog_20240624/studies.txt", stringsAsFactors = F)
    studies$Trait <- tolower(studies$Trait)
    intersect(dictio$disease, studies$Trait)
    unique(studies$Trait)
  }
}
