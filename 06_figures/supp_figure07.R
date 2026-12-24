## Supplementary Figure 7: support of the layers for comorbidity by age group, in Austria
## (co-occurrence) and Catalonia (directed design). Filled points, BH q <= 0.05.
##
## Usage: Rscript supp_figure07.R [AgeLayers_Austria_dir] [AgeLayers_Catalonia_dir]
## Input : A_fold_by_age.txt of 02_comorbidity/07_age_groups.R
## Output: MultiplexAnalysis/Figures/SupplementaryFigure7.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
dir_at <- if (length(args) >= 1) args[1] else "MultiplexAnalysis/AgeLayers_chembl_noleak_austria"
dir_cat <- if (length(args) >= 2) args[2] else "MultiplexAnalysis/AgeLayers_chembl_noleak_catalonia"
out_dir <- "MultiplexAnalysis/Figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

LAYER <- c(
  symptom = "Symptoms", drugs = "Drugs", gene = "Genes", miRNA = "miRNA",
  microbiome = "Microbiome", metabolome = "Metabolome", transcriptome = "Transcriptome"
)
read_age <- function(dir, net, country) {
  d <- fread(file.path(dir, "A_fold_by_age.txt"))
  d <- d[network == net & variant == "all" & layer %in% names(LAYER) & fold > 0]
  d[, `:=`(country = country, age = as.integer(sub("[^0-9].*", "", age_band)))]
}
d <- rbind(read_age(dir_at, "Co-occurrence", "Austria"), read_age(dir_cat, "Directed", "Catalonia"))
d[, `:=`(name = factor(LAYER[layer], LAYER), sig = ifelse(q <= 0.05, "q <= 0.05", "not significant"))]
d[, point := ifelse(q <= 0.05, c(Austria = "#5A9BD5", Catalonia = "#E59A63")[country], "#FFFFFF")]
setorder(d, country, layer, age)

p <- ggplot(d, aes(age, fold, colour = country, group = country)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#8A8A8A", linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(shape = country), fill = d$point, size = 1.7) +
  facet_wrap(~name, nrow = 2, scales = "free_x") +
  scale_colour_manual(values = c(Austria = "#5A9BD5", Catalonia = "#E59A63")) +
  scale_shape_manual(values = c(Austria = 21, Catalonia = 24)) +
  scale_x_continuous(breaks = seq(0, 80, 20), limits = c(0, 80)) +
  scale_y_log10(breaks = c(0.5, 1, 2, 4)) +
  labs(x = "Age group (first year of the 10-year group)", y = "Fold over rewired layer (log scale)") +
  theme_classic(base_size = 8) +
  theme(
    axis.text = element_text(colour = "black"), strip.background = element_blank(),
    strip.text = element_text(face = "bold"), legend.title = element_blank(), legend.position = c(0.87, 0.22)
  )
ggsave(file.path(out_dir, "SupplementaryFigure7.pdf"), p, width = 7.2, height = 3.9)
