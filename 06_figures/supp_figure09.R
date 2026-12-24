## Supplementary Figure 9: effect of removing layers on the modules.
##
## Usage: Rscript supp_figure09.R [ml=chembl_noleak] [tag=clean] [res_from=1.5]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
args <- commandArgs(trailingOnly = TRUE)
ml <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "chembl_noleak"
tag <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "clean"
r_from <- if (length(args) >= 3 && nzchar(args[3])) as.numeric(args[3]) else 1.5
BASE <- Sys.getenv("HDML_BASE", getwd())
setwd(BASE)
d <- paste0("MultiplexAnalysis/MolTi_", ml, "/variant_comparison", if (nzchar(tag)) paste0("_", tag), "/")
need <- function(f) {
  if (!file.exists(f)) stop("missing ", f, " (run the layer removal script first)")
  fread(f)
}
A <- need(paste0(d, "A_ari.txt"))
B <- need(paste0(d, "B_epidemiology_by_variant.txt"))
C <- need(paste0(d, "C_module_retention.txt"))
out_dir <- "MultiplexAnalysis/Figures/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
VL <- c(
  all = "All layers", "drop-drugs" = "No drugs", "drop-gene" = "No genes",
  "drop-symptom" = "No symptoms", "drop-symptom,drugs" = "Omics only"
)
PASTEL <- Sys.getenv("HDML_PALETTE", "pastel") != "okabe" # HDML_PALETTE=okabe gives the previous colours
VC <- if (PASTEL) c(
  "All layers" = "#9DB4E0", "No drugs" = "#A9D4EE", "No genes" = "#9FD8B7",
  "No symptoms" = "#F6C28B", "Omics only" = "#EFA9A0"
) else c(
  "All layers" = "#0072B2",
  "No drugs" = "#56B4E9", "No genes" = "#009E73", "No symptoms" = "#E69F00", "Omics only" = "#D55E00"
)
vlab <- function(x) factor(
  ifelse(x %in% names(VL), VL[x], x),
  intersect(VL, ifelse(x %in% names(VL), VL[x], x))
)
th <- theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0), plot.title.position = "plot",
    legend.position = "none"
  )
SRC <- list()
## a
Aa <- A[resolution >= r_from, .(ari = mean(ARI_vs_all, na.rm = TRUE)), by = variant]
Aa[, v := vlab(variant)]
SRC$a <- Aa
pa <- ggplot(Aa, aes(v, ari, fill = v)) +
  geom_col(width = 0.7, colour = "grey35", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", ari)), vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = VC) +
  scale_y_continuous(limits = c(min(0, min(Aa$ari) - 0.1), 1), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "a", x = NULL, y = "Adjusted Rand index\nagainst the full multiplex") +
  th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
## b
nm <- c(denmark = "Denmark", cat_0_1 = "Catalonia 0-1", cat_0_5 = "Catalonia 0-5")
Bs <- B[resolution >= r_from, .(
  fold = mean(fold_rewired, na.rm = TRUE),
  frac = mean(p_rewired <= 0.05, na.rm = TRUE)
), by = .(network, variant)]
Bs[, net := vapply(network, function(x) {
  k <- which(sapply(names(nm), function(z) grepl(z, x)))
  if (length(k)) nm[k[1]] else x
}, "")]
Bs[, net := factor(net, unique(c(intersect(nm, net), net)))]
Bs[, excess := fold - 1]
Bs[, kept := excess / excess[variant == "all"], by = network]
Bs[, v := vlab(variant)]
SRC$b <- Bs
pb <- ggplot(Bs, aes(v, fold, fill = v)) +
  geom_col(width = 0.7, colour = "grey35", linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30", linewidth = 0.3) +
  geom_text(aes(label = ifelse(variant == "all", "", sprintf("%.0f%%", 100 * kept))),
    vjust = -0.4,
    size = 2.5
  ) +
  facet_wrap(~net, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = VC) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "b", x = NULL,
    y = "Within-cluster comorbid pairs, fold over\ndegree-preserving rewired networks"
  ) +
  th +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    strip.background = element_rect(fill = "grey93", colour = NA),
    strip.text = element_text(size = 8, face = "bold")
  )
## c
vc <- setdiff(names(C), c(
  "module", "n_nodes", "top_chapters", "has_focus", "ndd_members", "weakest_variant",
  "retention_min", "members"
))
Cc <- rbindlist(lapply(vc, function(v) data.table(
  variant = v, below = sum(C[[v]] < 0.5, na.rm = TRUE),
  n_modules = nrow(C)
)))
Cc[, v := vlab(variant)]
SRC$c <- Cc
pc <- ggplot(Cc, aes(v, below / n_modules * 100, fill = v)) +
  geom_col(width = 0.7, colour = "grey35", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%d of %d", below, n_modules)), vjust = -0.4, size = 2.6) +
  scale_fill_manual(values = VC) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "c", x = NULL, y = "Modules of the full multiplex\nbelow 50% retention (%)") +
  th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
f <- paste0(out_dir, "SupplementaryFigure9.pdf")
pdf(f, width = 7.2, height = 6.6, useDingbats = FALSE)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2,
  widths = unit(c(1, 1.8), "null"),
  heights = unit(c(1.15, 1), "null")
)))
pp <- function(p, i, j, jj = j) print(p, vp = viewport(layout.pos.row = i, layout.pos.col = j:jj))
pp(pa, 1, 1)
pp(pb, 1, 2)
pp(pc, 2, 1, 2)
invisible(dev.off())
fwrite(rbindlist(lapply(names(SRC), function(k) {
  x <- copy(SRC[[k]])
  x[, panel := k]
  x[, v := NULL]
  x
}), fill = TRUE), paste0(out_dir, "SupplementaryFigure9_source_data.txt"), sep = "\t")
cat("Outputs in", out_dir, "\n")
