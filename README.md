# Human Disease Multilayer Network (HDML)

Code to build a disease multilayer network and to evaluate it against comorbidity and genetic
correlation. Diseases are ICD-10 three-character codes and each of the eight layers links two
diseases that are similar in one kind of evidence: symptoms, drugs, genes, miRNAs, transcriptome,
metabolome, methylome and microbiome.

The layers are compared with comorbidity networks from Denmark, Catalonia and Austria, and with
genetic correlations estimated from FinnGen and UK Biobank summary statistics.

## Folders

| Folder | Content |
|---|---|
| `01_layers/` | disease names to ICD-10, disease-variable tables, similarities, permutation thresholds, controls of the layers |
| `01_layers/transcriptome/` | transcriptome layer from patient subgroups |
| `02_comorbidity/` | recovery of comorbid pairs by the layers: two and three populations, controls, age |
| `03_genetics/` | GWAS summary statistics, LD score regression, genetic layer |
| `04_multiplex/` | multiplex, random walk, modules, links between variables |
| `05_applications/` | missing annotations, disease trajectories, paths from COVID-19 |
| `06_figures/` | one script per figure |

Every script starts with a short description, its usage and its options. Run them from the project
folder (the one that holds `Data/`, `EHR/`, ...), for example:

```bash
Rscript /path/to/HDML/02_comorbidity/02_layer_recovery.R chembl_noleak EHR/comorbidity_denmark.txt,EHR/comorbidity_cat_0_5.txt
```

Options are passed as environment variables, all with the prefix `HDML_`.

## Run order

1. `01_layers/00` to `07`: layers (the permutations were run as job arrays on MareNostrum 5).
2. `04_multiplex/01_random_walk.R chembl`: writes `MultiplexAnalysis/layer_list_chembl.tsv`.
3. `01_layers/08`: symptom layer without the articles that mention both diseases. Its layer list,
   `chembl_noleak`, is the one used in the rest of the analyses.
4. `02_comorbidity/`, `03_genetics/`, `04_multiplex/`, `05_applications/`.
5. `06_figures/`.

The options used for the main analyses:

```bash
HDML_NULL=10000 HDML_CLEAN=1 Rscript 02_comorbidity/02_layer_recovery.R chembl_noleak $DK,$CAT05
HDML_NULL=10000 HDML_CLEAN=1 HDML_OUT_TAG=cat01 Rscript 02_comorbidity/02_layer_recovery.R chembl_noleak $DK,$CAT01
HDML_RG_Q=0.001 HDML_OUT_TAG=q001 Rscript 03_genetics/06_genetic_layer.R chembl_noleak $DK,$CAT05,$AT finngen=GWAS/LDSC/rg.tsv,ukb=GWAS/LDSC_UKB/rg.tsv
HDML_OUT_TAG=austria Rscript 02_comorbidity/07_age_groups.R chembl_noleak <Austrian age networks>
HDML_OUT_TAG=catalonia Rscript 02_comorbidity/07_age_groups.R chembl_noleak <Catalan age networks>
```

(paths of the scripts shortened; `DK`, `CAT05`, `CAT01` and `AT` are the comorbidity files).

## Figures and tables

| Item | Figure script | Analysis |
|---|---|---|
| Fig. 1 | `06_figures/figure1.R` | |
| Fig. 2 | `06_figures/figure2.R` | `02_comorbidity/02` |
| Fig. 3 | `06_figures/figure3.R` | `02_comorbidity/02` |
| Fig. 4 | `06_figures/figure4.R` | `02_comorbidity/03` |
| Fig. 5 | `06_figures/figure5.R` | `02_comorbidity/02` |
| Fig. 6 | `06_figures/figure6.R` | `03_genetics/06`, `07` |
| Fig. 7 | `06_figures/figure7.R` | `05_applications/01` |
| Fig. 8 | `06_figures/figure8.R` | `05_applications/02`, `03` |
| Table 1 | | `01_layers/05`, `06_figures/figure1.R` |
| Table 2 | | `03_genetics/08` |
| Supp. Fig. 1 | `06_figures/supp_figure01.R` | `02_comorbidity/02` with `chembl` and `ctd` |
| Supp. Fig. 2 | `06_figures/supp_figure02.R` | `01_layers/transcriptome/01`, `02` |
| Supp. Fig. 3 | `06_figures/supp_figure03.R` | `02_comorbidity/02` |
| Supp. Fig. 4 | `06_figures/supp_figure04.R` | `02_comorbidity/08`, `09`, `02` |
| Supp. Fig. 5 | `06_figures/supp_figure05.R` | `02_comorbidity/04` |
| Supp. Fig. 6 | | `02_comorbidity/05` (`forest.pdf`) |
| Supp. Fig. 7 | `06_figures/supp_figure07.R` | `02_comorbidity/07` |
| Supp. Fig. 8 | `06_figures/supp_figure08.R` | `03_genetics/06` |
| Supp. Fig. 9 | `06_figures/supp_figure09.R` | `04_multiplex/05`, `06` |
| Supp. Fig. 10 | `06_figures/supp_figure10.R` | `02_comorbidity/08`, `09` |
| Supp. Fig. 11 | `06_figures/supp_figure11.R` | `05_applications/03` |
| Supp. Table 1 | | `01_layers/08` |
| Supp. Tables 2, 4 | | `02_comorbidity/03` |
| Supp. Table 3 | | `01_layers/09` |
| Supp. Table 5 | | `02_comorbidity/02` |
| Supp. Table 6 | | `02_comorbidity/04` |
| Supp. Tables 7, 9 | | `02_comorbidity/06` |
| Supp. Table 8 | | `03_genetics/05` |
| Supp. Table 10 | | `03_genetics/07`, `06` |
| Supp. Table 11 | | `04_multiplex/03` |
| Supp. Table 12 | | `02_comorbidity/09` |
| Supp. Tables 13, 14 | | compiled by hand |

## Inputs

Source databases have to be downloaded from their providers, under their own terms of use.
Versions and download dates are given in the supplementary information of the paper.

| Input | Used for |
|---|---|
| UMLS `MRCONSO.RRF` | disease names to ICD-10 |
| DisGeNET, ChEMBL, CTD, HMDD, HMDB, Disbiome, EWASdb | layers |
| PubMed co-mentions of diseases and symptoms (`Data/Symptoms_MK_31032025/`) | symptom layer, literature controls |
| `Data/Transcriptomics_JSV/` (Sánchez-Valle et al.) | transcriptome layer |
| SIDER, MASI, CTD chemical-gene, BioGRID, Reactome | links between variables, gene modules |
| Westergaard et al. 2019 (Denmark), Sánchez-Valle et al. (Catalonia), Dervic et al. 2025 (Austria) | comorbidity |
| Jensen et al. 2014 | disease trajectories |
| FinnGen R13, Neale Lab UK Biobank round 2, LD scores `eur_w_ld_chr` | genetic correlations |

Comorbidity files are tables with one pair of diseases per row (`disease_a`, `disease_b`). The
dictionary of disease names, `DiseaseName_ICD10_dictionary.txt`, has to be in the project folder.

## Requirements

R 4.3 or later (the analyses used R 4.3.2 and 4.5.3).

```r
install.packages(c(
  "data.table", "igraph", "Matrix", "lsa", "cluster", "ggplot2", "gtable", "gridExtra", "ggrepel",
  "scales", "RColorBrewer", "VennDiagram", "readxl", "xgboost", "DBI", "RSQLite", "remotes"
))
BiocManager::install("limma")
remotes::install_github("dkainer/RWRtoolkit")
remotes::install_github("GenomicSEM/GenomicSEM")  # only to validate the LD score regression
```

Also needed: [MolTi-DREAM](https://github.com/gilles-didier/MolTi-DREAM) for the modules, and
`curl`, `gzip` and `awk` to stream the GWAS files.

## Funding

Spanish Ministry of Economics and Competitiveness (PID2022-141809OB-I00, PID2022-141920NB-I00),
Fundação para a Ciência e a Tecnologia (2022.09122.PTDC) and the European Union's Horizon Europe
project COMMUTE (grant agreement No. 101136957).

## Contact

Jon Sánchez-Valle, Barcelona Supercomputing Center.

## License

GPL-3.0, see `LICENSE`.
