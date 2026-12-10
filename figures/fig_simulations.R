# Figure 4: simulations over the range of effective correlations of the real datasets.
# Seven analyses on the same simulated site and protein summaries (20 % missing PTM values, no imputation; usage at a
# nominal FDR of 5 %; untested sites count as missed), for six correlations of the biological sample effects
# (rho_bio = 0, 0.1, 0.2, 0.3, 0.5, 0.9), placed on the x-axis at the effective correlation observed in the simulated
# datasets (median over sites, mean over datasets; pairing_advice()). Rows: variances equal over sites (main benchmark) and
# variances that differ from site to site. (A) Sensitivity; (B) mean false discovery proportion.
# The band is the range of the median effective correlation of the 14 real datasets.
# Input: results/review28/sim_by_setting.tsv (scripts/review28_summary.R). Run from the draft folder: Rscript scripts/fig_simulations.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
D <- fread("results/review28/sim_by_setting.tsv")[method != "unpaired"]; band <- range(fread("results/motrpac/effective_correlation_14_datasets.tsv")$median_r)
lab <- c(per_site = "per-site (DiffPTM default)", consensus = "consensus", msqrob2PTM = "msqrob2PTM", prophosqua_correct_first = "prophosqua correct-first",
         unpaired_complete_pairs = "unpaired", prophosqua_model_first = "prophosqua model-first", MSstatsPTM = "MSstatsPTM")
cols <- c("per-site (DiffPTM default)" = "#0b3d7a", "consensus" = "#5b9be6", "msqrob2PTM" = "#1baf7a", "prophosqua correct-first" = "#5a2d91", "unpaired" = "#2a78d6", "prophosqua model-first" = "#8e5bc4", "MSstatsPTM" = "#eb6834")
ltys <- c("per-site (DiffPTM default)" = "solid", "consensus" = "solid", "msqrob2PTM" = "solid", "prophosqua correct-first" = "solid", "unpaired" = "22", "prophosqua model-first" = "22", "MSstatsPTM" = "22")
shps <- c("per-site (DiffPTM default)" = 16, "consensus" = 17, "msqrob2PTM" = 15, "prophosqua correct-first" = 18, "unpaired" = 1, "prophosqua model-first" = 2, "MSstatsPTM" = 0)
D[, form := factor(lab[method], levels = lab)]
D[, structure := factor(scenario, levels = c("grid", "hetero"), labels = c("variances equal\nover sites", "variances different\nfrom site to site"))]
D[, size := factor(n_rep, levels = c(3, 5), labels = c("3 samples per condition", "5 samples per condition"))]
stopifnot(!anyNA(D$r_setting)); D0 <- D
# the mean FDP is not drawn where an analysis called fewer than five sites per dataset on average (FDP of almost no call)
Df <- D[calls >= 5]; cat("settings without FDP point (fewer than five calls per dataset):\n"); print(D[calls < 5, .(scenario, n_rep, rho, method, calls = round(calls, 1), mean_fdp = round(mean_fdp, 3))])
base <- function(y, lo, hi, ylab, tag, D = D0) ggplot(D, aes(r_setting, .data[[y]], colour = form, linetype = form, shape = form)) +
  annotate("rect", xmin = band[1], xmax = band[2], ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_errorbar(aes(ymin = pmax(0, .data[[y]] - .data[[lo]]), ymax = .data[[y]] + .data[[hi]]), width = 0, linewidth = 0.3, linetype = "solid", alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.25, stroke = 0.5) + facet_grid(structure ~ size) +
  scale_colour_manual(values = cols, name = NULL) + scale_linetype_manual(values = ltys, name = NULL) + scale_shape_manual(values = shps, name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.8, 0.2)) + labs(x = "effective correlation of the simulated datasets", y = ylab, tag = tag) + theme_paper(9) +
  theme(strip.text = element_text(size = 7.2, face = "plain"), strip.text.y = element_text(angle = 270, lineheight = 0.9), panel.spacing = unit(2.2, "mm"), axis.title.x = element_text(size = 8), legend.key.width = unit(8, "mm"), legend.text = element_text(size = 7))
bl <- data.table(structure = factor(levels(D$structure)[1], levels = levels(D$structure)), size = factor(levels(D$size)[1], levels = levels(D$size)), x = mean(band), y = 0.905)
pA <- base("sensitivity", "sens_ci", "sens_ci", "sensitivity (true usage changes called)", "A") + geom_text(data = bl, aes(x, y, label = "real\ndatasets"), inherit.aes = FALSE, size = 2.1, lineheight = 0.85, colour = "grey30") + scale_y_continuous(breaks = seq(0, 1, 0.2)) + coord_cartesian(ylim = c(0, 0.95)) + theme(strip.text.y = element_blank())
pB <- base("mean_fdp", "fdp_ci", "fdp_ci", "mean false discovery proportion", "B", Df) + geom_hline(yintercept = 0.05, colour = "grey25", linetype = "dotted", linewidth = 0.35) +
  scale_y_continuous(breaks = c(0, 0.05, 0.10, 0.15)) + coord_cartesian(ylim = c(0, 0.155))
fig <- (pA + pB) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)) & guides(colour = guide_legend(nrow = 2, byrow = TRUE))
ggsave("figures/Fig_simulations.pdf", fig, width = 177, height = 112, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros"); ggsave("figures/Fig_simulations.png", fig, width = 177, height = 112, units = "mm", dpi = 300, bg = "white")
print(unique(D[, .(scenario, n_rep, rho, r = round(r_setting, 3), d0 = round(d0_setting, 1), thr = round(threshold_setting, 2))])[order(scenario, n_rep, rho)])
