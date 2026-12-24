## Disease-variable association tables of each layer.
##
## Builds one table per layer (symptoms from PubMed co-mentions, miRNAs from HMDD, genes from
## DisGeNET, drugs from CTD and ChEMBL, metabolites from HMDB, microbes from Disbiome, CpGs from
## EWASdb), with the frequency score (fs), inverse frequency score (ifs) and, for symptoms, tf-idf
## weights, and the corresponding disease x variable matrices.
##
## Usage: Rscript 02_disease_variable_tables.R <step> [...]
## Steps: get_icd10_names, get_icd_variable_associations, generate_omic_icd_matrixes
## Output: WorkFiles/ICD10_Omics/, WorkFiles/ICD10_Omics_Matrix/

library(data.table)
library(ggplot2)

args = commandArgs(trailingOnly = TRUE)

if (args[1] == "get_icd10_names") {
  tabla <- fread("Data/icd10cm-order-April-2025.txt", stringsAsFactors = F, sep = "\t", header = F)
  codigo <- substring(tabla$V1, 7, 13)
  codigos <- gsub(" .+", "", codigo)
  icd10names <- substring(tabla$V1, 17, 283)
  icd10names <- gsub("  .+", "", icd10names)
  cual <- which(nchar(codigos) == 3)

  newtab <- cbind(codigos[cual], icd10names[cual])
  newtab[which(newtab[, 1] == "U07"), 2] <- "COVID-19"
  newtab[, 2] <- tolower(newtab[, 2])
  colnames(newtab) <- c("Code", "Name")
  write.table(newtab, "ICD10_three_digits_names.txt", quote = F, sep = "\t", row.names = F)
}

if (args[1] == "get_icd_variable_associations") {
  #### symptoms - 2025 version ####
  if (args[2] == "get_icd10_symptom_pmid_tables") {
    ## load the dictionary ##
    dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
    setkey(dictionary, "disease")
    ## Select the significant associations between diseases and symptoms ##
    ## Calculate chi-squares to select significant disease-symptom associations ##
    ## Read disease-symptom associations ##
    listofdiseasesymptoms <- fread("Data/Symptoms_Zhou2014_20220712/41467_2014_BFncomms5212_MOESM1045_ESM.txt",
      stringsAsFactors = F, sep = "\t"
    )

    ## Diseases ##
    ## 16,749,657 manuscripts
    ## Create a list with the list of papers in which each MeSH term has been indexed ##
    diseasefiles <- list.files("Data/Symptoms_MK_31032025/mesh_pmids_043/")
    disl <- list("covid-19" = fread("Data/Symptoms_MK_31032025/mesh_pmids_covid/covid-19_covid.txt",
      stringsAsFactors = F, sep = "\t"
    )$V1)
    disnumbers <- c("covid-19", length(disl$`covid-19`))
    for (a in 1:length(diseasefiles)) {
      codes <- unique(fread(paste("Data/Symptoms_MK_31032025/mesh_pmids_043/", diseasefiles[a], sep = ""),
        stringsAsFactors = F, sep = "\t"
      )$V1)
      term <- tolower(gsub("_", " ", gsub("_043.txt", "", diseasefiles[a])))
      disl[[term]] <- codes
      disnumbers <- rbind(disnumbers, c(term, length(codes)))
      print(paste(round((a / length(diseasefiles)) * 100, 2), "%", sep = ""))
    }
    disnumbers <- as.data.table(disnumbers)
    disnumbers$V2 <- as.numeric(disnumbers$V2)
    disnumbers <- disnumbers[order(disnumbers$V2, decreasing = T)]
    colnames(disnumbers) <- c("Disease", "PMIDs")

    ## Symptoms ##
    ## 2,181,093 manuscripts
    symptomfiles <- list.files("Data/Symptoms_MK_31032025/mesh_pmids_044/")
    sympnumbers <- c()
    for (a in 1:length(symptomfiles)) {
      codes <- unique(fread(paste("Data/Symptoms_MK_31032025/mesh_pmids_044/", symptomfiles[a], sep = ""),
        stringsAsFactors = F, sep = "\t"
      )$V1)
      term <- tolower(gsub("_", " ", gsub("_044.txt", "", symptomfiles[a])))
      if (length(codes) > 0) {
        tabla <- cbind(term, codes)
        write.table(tabla, "Data/Symptoms_MK_31032025/Symptom_PMIDs.txt",
          quote = F, sep = "\t",
          row.names = F, col.names = F, append = T
        )
      }
      sympnumbers <- rbind(sympnumbers, c(term, length(codes)))
      print(paste(round((a / length(symptomfiles)) * 100, 2), "%", sep = ""))
    }
    sympnumbers <- as.data.table(sympnumbers)
    sympnumbers$V2 <- as.numeric(sympnumbers$V2)
    sympnumbers <- sympnumbers[order(sympnumbers$V2, decreasing = T)]
    colnames(sympnumbers) <- c("Symptom", "PMIDs")

    if (length(which(sympnumbers$PMIDs == 0)) > 0) {
      sympnumbers <- sympnumbers[-which(sympnumbers$PMIDs == 0)]
    }
    if (length(which(disnumbers$PMIDs == 0)) > 0) {
      disnumbers <- disnumbers[-which(disnumbers$PMIDs == 0)]
    }

    ## transform the disease name to ICD10 codes ##
    common_dictio <- dictionary[intersect(dictionary$disease, disnumbers$Disease)]
    icds <- unique(common_dictio$icd10)
    icdnumbers <- c()
    for (a in 1:length(icds)) {
      cuales <- common_dictio$disease[which(common_dictio$icd10 == icds[a])]
      terminos <- c()
      for (b in 1:length(cuales)) {
        terminos <- c(terminos, disl[[cuales[b]]])
      }
      terminos <- unique(terminos)
      tabla <- cbind(icds[a], terminos)
      write.table(tabla, "Data/Symptoms_MK_31032025/ICD10_PMIDs.txt",
        quote = F, sep = "\t", row.names = F,
        col.names = F, append = T
      )
      icdnumbers <- rbind(icdnumbers, c(icds[a], length(terminos)))
      print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
    }
    colnames(icdnumbers) <- c("icd10", "PMIDs")
    icdnumbers <- as.data.table(icdnumbers)
    icdnumbers$PMIDs <- as.numeric(icdnumbers$PMIDs)
    ## Write the numbers ##
    write.table(icdnumbers, "Data/Symptoms_MK_31032025/PubMedIdsByICD10.txt",
      quote = F, sep = "\t",
      row.names = F
    )
    write.table(sympnumbers, "Data/Symptoms_MK_31032025/PubMedIdsBySymptom.txt",
      quote = F, sep = "\t",
      row.names = F
    )
  }
  ## Define the function for calculating the TF-IDF ##
  tfidf <- function(occurrence, diseaseswithsymptom, numberdiseases) {
    rtfidf <- occurrence * log(numberdiseases / diseaseswithsymptom)
    return(rtfidf)
  }
  ## Calculate the number of shared symptoms ##
  ini <- Sys.time()
  icdpmid <- fread("Data/Symptoms_MK_31032025/ICD10_PMIDs.txt", stringsAsFactors = F, sep = "\t", header = F)
  colnames(icdpmid) <- c("icd10", "pubmedid")
  setkey(icdpmid, "icd10")
  sympmid <- fread("Data/Symptoms_MK_31032025/Symptom_PMIDs.txt",
    stringsAsFactors = F, sep = "\t",
    header = F
  )
  colnames(sympmid) <- c("symptom", "pubmedid")
  setkey(sympmid, "symptom")
  icds <- unique(icdpmid$icd10)
  symptoms <- unique(sympmid$symptom)
  icduniverse <- unique(icdpmid$pubmedid)
  sympuniverse <- unique(sympmid$pubmedid)
  cooccurrences <- matrix(nrow = length(icds) * length(symptoms), ncol = 5, NA)
  counter <- 0
  for (a in 1:length(icds)) {
    for (b in 1:length(symptoms)) {
      counter <- counter + 1
      idicds <- icdpmid[icds[a]]$pubmedid
      idsymp <- sympmid[symptoms[b]]$pubmedid
      cooccurrences[counter, ] <- c(
        icds[a], symptoms[b], length(intersect(idicds, idsymp)), length(idicds),
        length(idsymp)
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
      thevalue <- tfidf(thedisease$occurrence[b], Ndiseasesbysymptom[thedisease$symptom[b]], length(theicds))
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
  write.table(icdswithtfidf, "WorkFiles/ICD10_Omics/ICD10_mksymptom.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  fin <- Sys.time()

  #### miRNAs ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-mirna association file
  diseasemirna <- fread("Data/miRNA_HMDD_20240523/alldata_v4.txt", stringsAsFactors = F, sep = "\t")
  diseasemirna <- diseasemirna[, c(4, 3, 1, 2)]
  diseasemirna$disease <- tolower(diseasemirna$disease)
  ## For the future calculation of the TF-IDF remove if a paper associates a disease to a miRNA twice ##
  if (length(which(duplicated(diseasemirna[, c(1, 2, 4)]))) > 0) {
    diseasemirna <- diseasemirna[-which(duplicated(diseasemirna[, c(1, 2, 4)]))]
  }
  write.table(diseasemirna, "WorkFiles/DiseaseName_Omics/DiseaseName_miRNA.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Each paper referencing the association between a disease and a mirna, in this case focused on Alzheimer's disease ##
  ## Select common diseases ##
  common_dictio <- dictionary[intersect(dictionary$disease, diseasemirna$disease)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - mirna association table ##
  icdmirna <- c()
  for (a in 1:length(icds)) {
    diseases <- common_dictio$disease[which(common_dictio$icd10 == icds[a])]
    icdtab <- c()
    for (b in 1:length(diseases)) {
      icdtab <- rbind(icdtab, diseasemirna[which(diseasemirna$disease == diseases[b])])
    }
    icdtab <- cbind(icds[a], icdtab)
    colnames(icdtab) <- c("icd10", "disease", "mirna", "code", "pmid")
    icdmirna <- rbind(icdmirna, icdtab)
    print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
  }
  ## Calculate the number of papers associating each icd10 to a miRNA ##
  icdtab <- icdmirna[, .(.N), by = .(icd10, mirna)]
  colnames(icdtab) <- c("icd10", "mirna", "occurrence")
  ## Write the table containing the number of ICD10 - mirna occurrences ##
  write.table(icdtab, "Omics/ICD10_mirna_associations.txt", quote = F, sep = "\t", row.names = F)
  ## Calculate the TF-IDF ##
  ## First get the number of ICD10 associated to each symptom ##
  Ndiseasesbymirna <- table(icdtab$mirna)
  ## Now go disease by disease ##
  theicds <- unique(icdtab$icd10)
  icdswithtfidf <- c()
  for (a in 1:length(theicds)) {
    thedisease <- icdtab[which(icdtab$icd10 == theicds[a])]
    thetfidfs <- c()
    for (b in 1:length(thedisease$icd10)) {
      thevalue <- tfidf(thedisease$occurrence[b], Ndiseasesbymirna[thedisease$mirna[b]], length(theicds))
      thetfidfs <- c(thetfidfs, as.numeric(thevalue))
    }
    thedisease <- cbind(thedisease, thetfidfs)
    icdswithtfidf <- rbind(icdswithtfidf, thedisease)
    print(paste(round((a / length(theicds)) * 100, 2), "%", sep = ""))
  }
  icdswithtfidf <- icdswithtfidf[, c(1, 2, 4)]
  ifs_f <- 1 / table(icdswithtfidf$mirna)
  fs_f <- table(icdswithtfidf$mirna) / max(table(icdswithtfidf$mirna))
  icdswithtfidf <- cbind(
    icdswithtfidf, as.numeric(ifs_f[icdswithtfidf$mirna]),
    as.numeric(fs_f[icdswithtfidf$mirna])
  )
  colnames(icdswithtfidf)[3:5] <- c("tfidf", "ifs", "fs")
  ## Write the table containing the number of ICD10 - mirna occurrences with the associated TF-IDF ##
  write.table(icdswithtfidf, "Omics/ICD10_mirna_associations.txt", quote = F, sep = "\t", row.names = F)
  write.table(icdswithtfidf, "WorkFiles/ICD10_Omics/ICD10_miRNA.txt", quote = F, sep = "\t", row.names = F)

  #### genes ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-symptom association file
  diseasegene <- fread("Data/Genes_DisGeNET_20230113/curated_gene_disease_associations.tsv",
    stringsAsFactors = F, sep = "\t"
  )
  diseasegene <- diseasegene[, c(2, 6)]
  diseasegene$diseaseName <- tolower(diseasegene$diseaseName)
  diseasegene2 <- diseasegene[, 2:1]
  colnames(diseasegene2) <- c("disease", "gene")
  ## We are going to add COVID-19 genes from CTD on 2025/01/30
  covid <- fread("Data/Genes_DisGeNET_20230113/CTD_D000086382_genes_20250130134713.csv", stringsAsFactors = F)
  covid <- covid[grep("marker", covid$`Direct Evidence`), c(3, 1)]
  covid$`Disease Name` <- tolower(covid$`Disease Name`)
  colnames(covid) <- c("disease", "gene")
  diseasegene2 <- rbind(diseasegene2, covid)
  write.table(diseasegene2, "WorkFiles/DiseaseName_Omics/DiseaseName_gene.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Select common diseases ##
  covid <- covid[, 2:1]
  colnames(covid) <- colnames(diseasegene)
  diseasegene <- rbind(diseasegene, covid)
  common_dictio <- dictionary[intersect(dictionary$disease, diseasegene$diseaseName)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - gene association table ##
  icdgene <- c()
  for (a in 1:length(icds)) {
    diseases <- dictionary$disease[which(dictionary$icd10 == icds[a])]
    icdtab <- c()
    for (b in 1:length(diseases)) {
      icdtab <- rbind(icdtab, diseasegene[which(diseasegene$diseaseName == diseases[b])])
    }
    if (length(which(duplicated(icdtab$geneSymbol))) > 0) {
      icdtab <- icdtab[-which(duplicated(icdtab$geneSymbol))]
    }
    icdtab <- cbind(icds[a], icdtab$geneSymbol)
    colnames(icdtab) <- c("icd10", "gene")
    icdgene <- rbind(icdgene, icdtab)
    print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
  }
  icdgene <- as.data.table(icdgene)
  ## remove miRNAs ##
  icdgene <- icdgene[-grep("mir", icdgene$gene, ignore.case = T)]
  ## calculate ifs and fs ##
  ifs_f <- 1 / table(icdgene$gene)
  fs_f <- table(icdgene$gene) / max(table(icdgene$gene))
  icdgene <- cbind(icdgene, as.numeric(ifs_f[icdgene$gene]), as.numeric(fs_f[icdgene$gene]))
  colnames(icdgene)[3:4] <- c("ifs", "fs")
  ## Write the table containing the number of ICD10 - gene occurrences ##
  write.table(icdgene, "Omics/ICD10_gene_associations.txt", quote = F, sep = "\t", row.names = F)
  write.table(icdgene, "WorkFiles/ICD10_Omics/ICD10_gene.txt", quote = F, sep = "\t", row.names = F)

  #### drugs ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-drug association file
  ## downloaded on 20250130 ##
  diseasedrug <- fread("Data/Drugs_CTD_20220712/CTD_chemicals_diseases.tsv", stringsAsFactors = F, sep = "\t")
  diseasedrug <- diseasedrug[unique(c(
    which(diseasedrug$DirectEvidence == "marker/mechanism"),
    which(diseasedrug$DirectEvidence == "therapeutic")
  )), c(1, 2, 4:6, 10)]
  write.table(diseasedrug, "Data/Drugs_CTD_20220712/Disease_drug_direct_evidence.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Select only the drugs with a therapeutic association with the disease ##
  diseasedrug <- diseasedrug[which(diseasedrug$DirectEvidence == "therapeutic")]
  diseasedrug$DiseaseName <- tolower(diseasedrug$DiseaseName)
  diseasedrug2 <- diseasedrug[, c(3, 1, 6, 4, 2)]
  colnames(diseasedrug2) <- c("disease", "drug", "PMID", "mesh_disease", "mesh_drug")
  write.table(diseasedrug2, "WorkFiles/DiseaseName_Omics/DiseaseName_drug.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Select common diseases ##
  common_dictio <- dictionary[intersect(dictionary$disease, diseasedrug$DiseaseName)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - drug association table ##
  icddrug <- c()
  for (a in 1:length(icds)) {
    diseases <- dictionary$disease[which(dictionary$icd10 == icds[a])]
    icdtab <- c()
    for (b in 1:length(diseases)) {
      icdtab <- rbind(icdtab, diseasedrug[which(diseasedrug$DiseaseName == diseases[b])][, c(1, 3)])
    }
    if (length(which(duplicated(icdtab$drugSymbol))) > 0) {
      icdtab <- icdtab[-which(duplicated(icdtab$drugSymbol))]
    }
    icdtab <- cbind(icds[a], icdtab)
    icddrug <- rbind(icddrug, icdtab)
    print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
  }
  icddrug <- icddrug[, 1:2]
  icddrug <- as.data.table(icddrug)
  colnames(icddrug) <- c("icd10", "drug")
  ## calculate ifs and fs ##
  ifs_f <- 1 / table(icddrug$drug)
  fs_f <- table(icddrug$drug) / max(table(icddrug$drug))
  icddrug <- cbind(icddrug, as.numeric(ifs_f[icddrug$drug]), as.numeric(fs_f[icddrug$drug]))
  colnames(icddrug)[3:4] <- c("ifs", "fs")
  ## Write the table containing the number of ICD10 - drug occurrences ##
  write.table(icddrug, "Omics/ICD10_drug_associations.txt", quote = F, sep = "\t", row.names = F)
  write.table(icddrug, "WorkFiles/ICD10_Omics/ICD10_drug.txt", quote = F, sep = "\t", row.names = F)

  #### drugs Chembl ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-drug association file
  ## downloaded on 20250130 ##
  diseasedrug <- fread("Data/Drugs_ChemBL_20240326/approved_indication.csv", stringsAsFactors = F, sep = ";")
  diseasedrug <- diseasedrug[, c(2, 7, 6, 5)]
  colnames(diseasedrug) <- c("drug", "disease", "mesh_disease", "year")
  ## Remove the drugs that have been withdrawn ##
  withdrawn <- fread("Data/Drugs_ChemBL_20240326/ChEMBL_withdrawn drugs.csv", stringsAsFactors = F, sep = ";")
  removethem <- unique(withdrawn$"Parent Molecule Name")
  removeind <- c()
  for (a in 1:length(removethem)) {
    removeind <- c(removeind, which(diseasedrug$drug == removethem[a]))
  }
  diseasedrug <- diseasedrug[-removeind, ]
  ## put disease names into lower case
  diseasedrug$disease <- tolower(diseasedrug$disease)
  diseasedrug$drug <- tolower(diseasedrug$drug)
  diseasedrug <- diseasedrug[, c(2, 1, 3, 4)]
  write.table(diseasedrug, "WorkFiles/DiseaseName_Omics/DiseaseName_drugchembl.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Select common diseases ##
  common_dictio <- dictionary[intersect(dictionary$disease, diseasedrug$disease)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - drug association table ##
  icddrug <- c()
  for (a in 1:length(icds)) {
    diseases <- dictionary$disease[which(dictionary$icd10 == icds[a])]
    icdtab <- c()
    for (b in 1:length(diseases)) {
      icdtab <- rbind(icdtab, diseasedrug[which(diseasedrug$disease == diseases[b])][, c(1, 2)])
    }
    if (length(which(duplicated(icdtab$drug))) > 0) {
      icdtab <- icdtab[-which(duplicated(icdtab$drug))]
    }
    icdtab <- cbind(icds[a], icdtab)
    icddrug <- rbind(icddrug, icdtab)
    print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
  }
  icddrug <- icddrug[, c(1, 3)]
  icddrug <- as.data.table(icddrug)
  colnames(icddrug) <- c("icd10", "drug")
  ## calculate ifs and fs ##
  ifs_f <- 1 / table(icddrug$drug)
  fs_f <- table(icddrug$drug) / max(table(icddrug$drug))
  icddrug <- cbind(icddrug, as.numeric(ifs_f[icddrug$drug]), as.numeric(fs_f[icddrug$drug]))
  colnames(icddrug)[3:4] <- c("ifs", "fs")
  ## Write the table containing the number of ICD10 - drug occurrences ##
  write.table(icddrug, "WorkFiles/ICD10_Omics/ICD10_drugchembl.txt", quote = F, sep = "\t", row.names = F)

  #### drugs Chembl 2 ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-drug association file
  ## downloaded on 20250130 ##
  diseasedrug <- fread("Data/Drugs_ChemBL_20240326/all_drug_indications_ChEMBL2905.csv",
    stringsAsFactors = F,
    sep = ";"
  )
  diseasedrug <- diseasedrug[, c(2:7)]
  colnames(diseasedrug) <- c("drug", "type", "phase", "year", "mesh_disease", "disease")
  ## put disease names into lower case
  diseasedrug$disease <- tolower(diseasedrug$disease)
  diseasedrug$drug <- tolower(diseasedrug$drug)
  diseasedrug <- diseasedrug[, c(6, 1, 2:5)]
  write.table(diseasedrug, "WorkFiles/DiseaseName_Omics/DiseaseName_drugchembl2.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Select common diseases ##
  common_dictio <- dictionary[intersect(dictionary$disease, diseasedrug$disease)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - drug association table ##
  icddrug <- c()
  for (a in 1:length(icds)) {
    diseases <- dictionary$disease[which(dictionary$icd10 == icds[a])]
    icdtab <- c()
    for (b in 1:length(diseases)) {
      icdtab <- rbind(icdtab, diseasedrug[which(diseasedrug$disease == diseases[b])][, c(1, 2)])
    }
    if (length(which(duplicated(icdtab$drug))) > 0) {
      icdtab <- icdtab[-which(duplicated(icdtab$drug))]
    }
    icdtab <- cbind(icds[a], icdtab)
    icddrug <- rbind(icddrug, icdtab)
    print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
  }
  icddrug <- icddrug[, c(1, 3)]
  icddrug <- as.data.table(icddrug)
  colnames(icddrug) <- c("icd10", "drug")
  ## calculate ifs and fs ##
  ifs_f <- 1 / table(icddrug$drug)
  fs_f <- table(icddrug$drug) / max(table(icddrug$drug))
  icddrug <- cbind(icddrug, as.numeric(ifs_f[icddrug$drug]), as.numeric(fs_f[icddrug$drug]))
  colnames(icddrug)[3:4] <- c("ifs", "fs")
  ## Write the table containing the number of ICD10 - drug occurrences ##
  write.table(icddrug, "WorkFiles/ICD10_Omics/ICD10_drugchembl2.txt", quote = F, sep = "\t", row.names = F)

  #### metabolome ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-symptom association file
  diseasemetabolite <- fread("Data/Metabolome_HMDB_20220712/disease_metabolite_table.txt",
    stringsAsFactors = F, sep = "\t"
  )
  diseasemetabolite$Disease <- tolower(diseasemetabolite$Disease)
  ## For simplicity we focus only on blood levels ##
  diseasemetabolite <- diseasemetabolite[which(diseasemetabolite$Where == "Blood"), ]
  diseasemetabolite$Metabolite <- tolower(diseasemetabolite$Metabolite)
  ## load COVID-19 metabolites ##
  covid <- fread("Data/Metabolome_HMDB_20220712/COVID_datasets/MetaboliteCOVID_Serum Metabolites.tsv",
    stringsAsFactors = F
  )
  covid <- covid[which(covid$Indication == "Disease biomarker")]
  colnames(covid)[2] <- "metabolite"
  covid$metabolite <- tolower(covid$metabolite)
  setkey(covid, "metabolite")
  covid <- covid[intersect(unique(diseasemetabolite$Metabolite), unique(covid$metabolite))]
  diseasemetabolite <- diseasemetabolite[, 1:2]
  covid <- cbind("covid-19", covid$metabolite)
  colnames(covid) <- c("Disease", "Metabolite")
  diseasemetabolite <- rbind(diseasemetabolite, covid)
  colnames(diseasemetabolite) <- c("disease", "metabolite")
  write.table(diseasemetabolite, "WorkFiles/DiseaseName_Omics/DiseaseName_metabolome.txt",
    quote = F,
    sep = "\t", row.names = F
  )
  ## Select common diseases ##
  common_dictio <- dictionary[intersect(dictionary$disease, diseasemetabolite$disease)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - metabolite association table ##
  icdmetabolite <- c()
  for (a in 1:length(icds)) {
    diseases <- common_dictio$disease[which(common_dictio$icd10 == icds[a])]
    diseases <- intersect(diseasemetabolite$disease, diseases)
    if (length(diseases) > 0) {
      icdtab <- c()
      for (b in 1:length(diseases)) {
        icdtab <- rbind(icdtab, diseasemetabolite[which(diseasemetabolite$disease == diseases[b])])
      }
      if (length(which(duplicated(icdtab$HMDB_ID))) > 0) {
        icdtab <- icdtab[-which(duplicated(icdtab$HMDB_ID))]
      }
      icdtab <- cbind(icds[a], icdtab)
      icdmetabolite <- rbind(icdmetabolite, icdtab)
      print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
    }
  }
  icdmetabolite <- icdmetabolite[, -2]
  icdmetabolite <- as.data.table(icdmetabolite)
  colnames(icdmetabolite) <- c("icd10", "metabolome")
  ## calculate ifs and fs ##
  ifs_f <- 1 / table(icdmetabolite$metabolome)
  fs_f <- table(icdmetabolite$metabolome) / max(table(icdmetabolite$metabolome))
  icdmetabolite <- cbind(
    icdmetabolite, as.numeric(ifs_f[icdmetabolite$metabolome]),
    as.numeric(fs_f[icdmetabolite$metabolome])
  )
  colnames(icdmetabolite)[3:4] <- c("ifs", "fs")
  ## Write the table containing the number of ICD10 - metabolome occurrences ##
  write.table(icdmetabolite, "Omics/ICD10_metabolome_associations.txt", quote = F, sep = "\t", row.names = F)
  write.table(icdmetabolite, "WorkFiles/ICD10_Omics/ICD10_metabolome.txt",
    quote = F, sep = "\t",
    row.names = F
  )

  #### microbiome ####
  ## load the dictionary ##
  dictionary <- fread("DiseaseName_ICD10_dictionary.txt", stringsAsFactors = F)
  setkey(dictionary, "disease")
  ## Load the disease-symptom association file
  diseasemicrobiome <- fread("Data/microbiome_disbiome_20220714/DiseaseMicrobeTable.txt",
    stringsAsFactors = F, sep = "\t"
  )
  ## For simplicity we focus only on gut microbiome ##
  diseasemicrobiome <- diseasemicrobiome[which(diseasemicrobiome$sample_name == "Faeces")]
  diseasemicrobiome$disease_name <- tolower(diseasemicrobiome$disease_name)
  diseasemicrobiome <- diseasemicrobiome[, c(8, 10, 3)]
  write.table(diseasemicrobiome, "WorkFiles/DiseaseName_Omics/DiseaseName_microbiome.txt",
    quote = F,
    sep = "\t", row.names = F
  )
  ## Select common diseases ##
  common_dictio <- dictionary[intersect(dictionary$disease, diseasemicrobiome$disease_name)]
  icds <- unique(common_dictio$icd10)
  ## Build an ICD10 - microbiome association table ##
  icdmicrobiome <- c()
  for (a in 1:length(icds)) {
    diseases <- common_dictio$disease[which(common_dictio$icd10 == icds[a])]
    if (length(diseases) > 0) {
      icdtab <- c()
      for (b in 1:length(diseases)) {
        icdtab <- rbind(icdtab, diseasemicrobiome[which(diseasemicrobiome$disease_name == diseases[b]), ])
      }
      icdtab <- cbind(icds[a], icdtab)
      icdmicrobiome <- rbind(icdmicrobiome, icdtab)
      print(paste(round((a / length(icds)) * 100, 2), "%", sep = ""))
    }
  }
  icdmicrobiome <- icdmicrobiome[, -2]
  icdmicrobiome <- as.data.table(icdmicrobiome)
  colnames(icdmicrobiome) <- c("icd10", "microbiome", "direction")
  ## If it has been described both an increase and a decrease in the disease do the following:
  ## if there are more associations in one direction than the other select it
  ## if there are the same number of elevated and reduced associations remove them ##
  if (length(which(duplicated(icdmicrobiome[, 1:2]))) > 0) {
    duplis <- icdmicrobiome[which(duplicated(icdmicrobiome[, 1:2])), 1:2]
    ## we just need the duplicated pair once, so if they appear more times we remove them ##
    if (length(which(duplicated(duplis))) > 0) {
      duplis <- duplis[-which(duplicated(duplis))]
    }
    removethem <- c()
    for (a in 1:length(duplis$icd10)) {
      theindex <- intersect(
        which(icdmicrobiome$icd10 == duplis$icd10[a]),
        which(icdmicrobiome$microbiome == duplis$microbiome[a])
      )
      subtab <- table(icdmicrobiome[theindex, 3])
      if (length(subtab) == 2) {
        if (as.numeric(subtab["Elevated"]) == as.numeric(subtab["Reduced"])) {
          removethem <- c(removethem, theindex)
        }
        if (as.numeric(subtab["Elevated"]) > as.numeric(subtab["Reduced"])) {
          remove_r <- theindex[which(icdmicrobiome$direction[theindex] == "Reduced")]
          remove_e <- setdiff(theindex, remove_r)[-1]
          removethem <- c(removethem, remove_r, remove_e)
        }
        if (as.numeric(subtab["Elevated"]) < as.numeric(subtab["Reduced"])) {
          remove_e <- theindex[which(icdmicrobiome$direction[theindex] == "Elevated")]
          remove_r <- setdiff(theindex, remove_e)[-1]
          removethem <- c(removethem, remove_r, remove_e)
        }
      }
      if (length(subtab) == 1) {
        removethem <- c(removethem, theindex[-1])
      }
    }
    icdmicrobiome <- icdmicrobiome[-removethem]
  }
  ## calculate ifs and fs ##
  ifs_f <- 1 / table(icdmicrobiome$microbiome)
  fs_f <- table(icdmicrobiome$microbiome) / max(table(icdmicrobiome$microbiome))
  icdmicrobiome <- cbind(
    icdmicrobiome, as.numeric(ifs_f[icdmicrobiome$microbiome]),
    as.numeric(fs_f[icdmicrobiome$microbiome])
  )
  colnames(icdmicrobiome)[4:5] <- c("ifs", "fs")
  icdmicrobiome <- icdmicrobiome[, c(1, 2, 4, 5, 3)]
  icdmicrobiome <- cbind(icdmicrobiome, icdmicrobiome$ifs, icdmicrobiome$fs)
  ## give a positive or negative value depending on if its elevated or reduced ##
  icdmicrobiome$V2[which(icdmicrobiome$direction == "Reduced")] <- icdmicrobiome$V2[which(icdmicrobiome$direction == "Reduced")] *
    (-1)
  icdmicrobiome$V3[which(icdmicrobiome$direction == "Reduced")] <- icdmicrobiome$V3[which(icdmicrobiome$direction == "Reduced")] *
    (-1)
  icdmicrobiome <- icdmicrobiome[, c(1:4, 6, 7)]
  colnames(icdmicrobiome)[5:6] <- c("ifsd", "fsd")
  ## Write the table containing the number of ICD10 - microorganism associations ##
  write.table(icdmicrobiome, "Omics/ICD10_microbiome_associations.txt", quote = F, sep = "\t", row.names = F)
  write.table(icdmicrobiome, "WorkFiles/ICD10_Omics/ICD10_microbiome.txt",
    quote = F, sep = "\t",
    row.names = F
  )

  #### methylome ####
  distab <- fread("Data/Methylation_EWASdb_20220701/icd10_phenotype.txt", stringsAsFactors = F, sep = "\t")
  fdistab <- distab$class
  names(fdistab) <- distab$ewas_id
  methylation <- fread("Data/Methylation_EWASdb_20220701/ICD10_methylome_associations_duplicated_associations.txt",
    stringsAsFactors = F
  )
  ewassize <- fread("Data/Methylation_EWASdb_20220701/EWAS_platform_associations.txt", stringsAsFactors = F)
  ## To avoid problems we remove the EWAS analyzing the big platform ##
  remove_ewas <- ewassize$ewas[which(ewassize$size == 850000)]
  for (a in 1:length(remove_ewas)) {
    if (length(which(methylation$EWAS_ID == remove_ewas[a])) > 0) {
      print(length(which(methylation$EWAS_ID == remove_ewas[a])))
      methylation <- methylation[-which(methylation$EWAS_ID == remove_ewas[a]), ]
    }
  }
  if (args[2] == "plot") {
    thresholds <- c(1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8)
    thethresholdscgs <- c()
    thethresholdsgenes <- c()
    thethresholdscggenes <- c()
    for (a in 1:length(thresholds)) {
      methyl <- methylation[which(methylation$T_Pvalue <= thresholds[a])]
      ## check the number of cg significantly associated to the diseases with varying thresholds ##
      ## working at the level of cg ##
      methylcgs <- methyl[, lapply(.SD, mean), by = .(icd10, ID_REF), .SDcols = c("T_statistics")]
      thethresholdscgs <- rbind(thethresholdscgs, cbind(thresholds[a], as.data.frame(table(methylcgs$icd10))))
      ## working at the gene level - focused on cg ##
      methylcggenes <- methyl[which(methyl$Gene_symbol != "-")]
      methylcggenes <- methylcggenes[, lapply(.SD, mean), by = .(icd10, ID_REF), .SDcols = c("T_statistics")]
      thethresholdscggenes <- rbind(
        thethresholdscggenes,
        cbind(thresholds[a], as.data.frame(table(methylcggenes$icd10)))
      )
      ## working at the gene level - focused on gene ##
      methylgenes <- methyl[which(methyl$Gene_symbol != "-")]
      methylgenes <- methylgenes[, lapply(.SD, mean), by = .(icd10, Gene_symbol), .SDcols = c("T_statistics")]
      thethresholdsgenes <- rbind(
        thethresholdsgenes,
        cbind(thresholds[a], as.data.frame(table(methylgenes$icd10)))
      )
    }
    ## cgs level ##
    colnames(thethresholdscgs) <- c("thresholds", "icd10", "cg")
    thethresholdscgs$thresholds <- as.factor(thethresholdscgs$thresholds)
    dcgs <- ggplot(thethresholdscgs, aes(x = thresholds, y = cg, fill = thresholds)) +
      geom_violin(trim = FALSE) +
      theme_minimal() +
      geom_boxplot(width = 0.1, fill = "white") +
      labs(x = "p-values", y = "significant cgs") +
      ggtitle("number of significant cgs by disease \n(with different p-value thresholds)") +
      theme(plot.title = element_text(hjust = 0.5)) +
      scale_fill_brewer(palette = "Blues")
    ## gene level - cgs ##
    colnames(thethresholdscggenes) <- c("thresholds", "icd10", "cg")
    thethresholdscggenes$thresholds <- as.factor(thethresholdscggenes$thresholds)
    dgenescg <- ggplot(thethresholdscggenes, aes(x = thresholds, y = cg, fill = thresholds)) +
      geom_violin(trim = FALSE) +
      theme_minimal() +
      geom_boxplot(width = 0.1, fill = "white") +
      labs(x = "p-values", y = "significant cgs (genes)") +
      ggtitle("number of significant cgs (genes) by disease \n(with different p-value thresholds)") +
      theme(plot.title = element_text(hjust = 0.5)) +
      scale_fill_brewer(palette = "Blues")
    ## gene level ##
    colnames(thethresholdsgenes) <- c("thresholds", "icd10", "cg")
    thethresholdsgenes$thresholds <- as.factor(thethresholdsgenes$thresholds)
    dgenes <- ggplot(thethresholdsgenes, aes(x = thresholds, y = cg, fill = thresholds)) +
      geom_violin(trim = FALSE) +
      theme_minimal() +
      geom_boxplot(width = 0.1, fill = "white") +
      labs(x = "p-values", y = "significant cgs (genes)") +
      ggtitle("number of significant genes by disease \n(with different p-value thresholds)") +
      theme(plot.title = element_text(hjust = 0.5)) +
      scale_fill_brewer(palette = "Blues")
    pdf(file = "Plots/Violin_cgs_by_threshold.pdf")
    print(dcgs)
    print(dgenescg)
    print(dgenes)
    dev.off()
  }
  ## Select only those cgs associated to a gene ##
  methylation <- methylation[which(methylation$Gene_symbol != "-")]
  methyldis <- methylation
  methyldis$icd10 <- as.character(fdistab[methylation$EWAS_ID])
  methyldis <- methyldis[, c(1:6, 11, 12)]
  colnames(methyldis) <- c("disease", "ewas_id", "cpg", "chr", "position", "gene", "t-value", "p-value")
  methyldis <- methyldis[which(methyldis$`p-value` <= 1e-7)]
  write.table(methyldis, "WorkFiles/DiseaseName_Omics/DiseaseName_methylome.txt",
    quote = F, sep = "\t",
    row.names = F
  )
  ## Filter disease-cg associations by a p-value 1e-7
  methylation <- methylation[which(methylation$T_Pvalue <= 1e-7)]
  methyl <- methylation[, lapply(.SD, mean), by = .(icd10, ID_REF), .SDcols = c("T_statistics")]
  ifs_f <- 1 / table(methyl$ID_REF)
  fs_f <- table(methyl$ID_REF) / max(table(methyl$ID_REF))
  methyl <- cbind(methyl, as.numeric(ifs_f[methyl$ID_REF]), as.numeric(fs_f[methyl$ID_REF]))
  colnames(methyl) <- c("icd10", "methylome", "tvalue", "ifs", "fs")
  methyl <- methyl[, c(1, 2, 4, 5, 3)]
  cpgene <- methylation[, c(3, 6)]
  if (length(which(duplicated(cpgene))) > 0) {
    cpgene <- cpgene[-which(duplicated(cpgene)), ]
  }
  addgenes <- cpgene$Gene_symbol
  names(addgenes) <- cpgene$ID_REF
  methyl <- cbind(methyl, as.character(addgenes[methyl$methylome1e7]))
  colnames(methyl)[6] <- "gene"
  write.table(methyl, "Omics/ICD10_methylome1e7_associations.txt", quote = F, sep = "\t", row.names = F)
  write.table(methyl, "WorkFiles/ICD10_Omics/ICD10_methylome.txt", quote = F, sep = "\t", row.names = F)
}

if (args[1] == "generate_omic_icd_matrixes") {
  icd_omic_matrix_generator <- function(classification, input, valor) {
    ini <- Sys.time()
    associations <- fread(paste("WorkFiles/", classification, "_Omics/", classification, "_", input, ".txt",
      sep = ""
    ), stringsAsFactors = F)
    assocs <- as.data.table(cbind(
      associations[[1]], associations[[2]],
      associations[[which(colnames(associations) == valor)]]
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
      paste("WorkFiles/", classification, "_Omics_Matrix/", classification, "_", input, "_", valor, ".txt",
        sep = ""
      ),
      quote = F, sep = "\t"
    )
    fin <- Sys.time()
    print(paste("generation of the matrix for:", classification, input, valor, "done in:", fin - ini))
  }
  ## Create the matrixes ##
  ## mirna ##
  icd_omic_matrix_generator("ICD10", "miRNA", "tfidf")
  icd_omic_matrix_generator("ICD10", "miRNA", "ifs")
  icd_omic_matrix_generator("ICD10", "miRNA", "fs")
  ## mksymptom ##
  icd_omic_matrix_generator("ICD10", "mksymptom", "tfidf")
  icd_omic_matrix_generator("ICD10", "mksymptom", "ifs")
  icd_omic_matrix_generator("ICD10", "mksymptom", "fs")
  ## gene ##
  icd_omic_matrix_generator("ICD10", "gene", "ifs")
  icd_omic_matrix_generator("ICD10", "gene", "fs")
  ## drug ##
  icd_omic_matrix_generator("ICD10", "drug", "ifs")
  icd_omic_matrix_generator("ICD10", "drug", "fs")
  ## drugchembl ##
  icd_omic_matrix_generator("ICD10", "drugchembl", "ifs")
  icd_omic_matrix_generator("ICD10", "drugchembl", "fs")
  ## drugchembl2 ##
  icd_omic_matrix_generator("ICD10", "drugchembl2", "ifs")
  icd_omic_matrix_generator("ICD10", "drugchembl2", "fs")
  ## metabolome ##
  icd_omic_matrix_generator("ICD10", "metabolome", "ifs")
  icd_omic_matrix_generator("ICD10", "metabolome", "fs")
  ## methylome ##
  icd_omic_matrix_generator("ICD10", "methylome", "tvalue")
  icd_omic_matrix_generator("ICD10", "methylome", "ifs")
  icd_omic_matrix_generator("ICD10", "methylome", "fs")
  ## microbiome ##
  icd_omic_matrix_generator("ICD10", "microbiome", "ifs")
  icd_omic_matrix_generator("ICD10", "microbiome", "fs")
  icd_omic_matrix_generator("ICD10", "microbiome", "ifsd")
  icd_omic_matrix_generator("ICD10", "microbiome", "fsd")
}
