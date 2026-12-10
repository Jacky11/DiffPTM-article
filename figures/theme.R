# Shared figure style: colour-blind-safe categorical slots (validated with the dataviz palette checker)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
method_levels <- c(limma_fixed = "Per-site paired single model (DiffPTM default)", limma = "Consensus single model",
                   msstatsptm = "MSstatsPTM (harmonised)", msqrob2ptm = "msqrob2PTM (harmonised)",
                   msstatsptm_published = "MSstatsPTM (published)", no_correction = "No correction", limma_unpaired = "Single model, unpaired")
method_cols <- c("Per-site paired single model (DiffPTM default)" = "#0b3d7a", "Consensus single model" = "#7fb0ea",
                 "MSstatsPTM (harmonised)" = "#eb6834", "msqrob2PTM (harmonised)" = "#1baf7a",
                 "MSstatsPTM (published)" = "#6250d6", "No correction" = "#8c8c8c", "Single model, unpaired" = "#2a78d6")
theme_paper <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          strip.text = element_text(face = "bold", size = base_size), legend.position = "bottom",
          legend.title = element_blank(), plot.title = element_text(face = "bold", size = base_size + 1),
          axis.title = element_text(size = base_size), plot.tag = element_text(face = "bold", size = base_size + 3))
}
relabel <- function(d) { d$method <- factor(method_levels[d$method], levels = unname(method_levels)); d }
