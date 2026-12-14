# Figure 4: simulations with variances that differ from site to site, at the effective correlations of the real datasets.
# (A, B) Sensitivity and mean false discovery proportion against the effective correlation r of the simulated datasets, with
#     three and five samples per condition (site-to-protein variance ratio of 1.2). Coloured: the per-site model, the unpaired
#     model and the unpaired model with corrected degrees of freedom. Thin grey lines: the five other analyses (values in
#     Table 2 and Table S13). The band is the range of the medians of r of the 14 real datasets.
# (C, D) The same two measures against the number of samples per condition, at the correlations of the real datasets, for a
#     variance ratio of 1.2 (rho_bio = 0 to 0.3) and of 5 (rho_bio = 0 and 0.2).
# Usage at a nominal FDR of 5 %; untested sites count as missed; no mean FDP is drawn where an analysis called fewer than five
# sites per dataset on average.
# Inputs: results/low_correlation/sim_by_setting.tsv (tables/low_correlation_summary.R), results/corrected_by_setting.tsv and results/corrected_views.tsv
# (sheets corrected_by_setting and corrected_views of Table S13, additional_checks/corrected_all_sims_summary.R), results/motrpac/effective_correlation_14_datasets.tsv.
# Run from the draft folder: Rscript scripts/fig_simulations.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
band <- range(fread("results/motrpac/effective_correlation_14_datasets.tsv")$median_r)
A <- fread("results/low_correlation/sim_by_setting.tsv")[method != "unpaired" & scenario == "hetero"]
C <- fread("results/corrected_by_setting.tsv")[level == 0.05]
xr <- A[method == "per_site", .(n_rep, rho, r_setting)]
cc <- merge(C[series == "hetero" & method == "unpaired_corrected"], xr, by = c("n_rep", "rho"))
A <- rbind(A[, .(n_rep, rho, method, datasets, sensitivity, sens_ci, mean_fdp, fdp_ci, calls, r_setting)],
           cc[, .(n_rep, rho, method, datasets, sensitivity, sens_ci = NA_real_, mean_fdp, fdp_ci = 1.96 * fdp_se, calls = mean_calls, r_setting)])
main <- c(per_site = "per-site model (DiffPTM default)", unpaired_complete_pairs = "unpaired model", unpaired_corrected = "unpaired model, corrected degrees of freedom")
cols <- c("per-site model (DiffPTM default)" = "#0b3d7a", "unpaired model" = "#2a78d6", "unpaired model, corrected degrees of freedom" = "#b0307a")
ltys <- c("per-site model (DiffPTM default)" = "solid", "unpaired model" = "22", "unpaired model, corrected degrees of freedom" = "42")
shps <- c("per-site model (DiffPTM default)" = 16, "unpaired model" = 1, "unpaired model, corrected degrees of freedom" = 17)
A[, size := factor(n_rep, levels = c(3, 5), labels = c("3 samples per condition", "5 samples per condition"))]
M <- A[method %in% names(main)]; M[, form := factor(main[method], levels = main)]; O <- A[!method %in% names(main)]
cat("other analyses drawn in grey:", paste(unique(O$method), collapse = ", "), "\n")
sc <- list(scale_colour_manual(values = cols, name = NULL), scale_linetype_manual(values = ltys, name = NULL), scale_shape_manual(values = shps, name = NULL))
top <- function(y, ci, ylab, tag, Mx = M, Ox = O) ggplot(Mx, aes(r_setting, .data[[y]])) +
  annotate("rect", xmin = band[1], xmax = band[2], ymin = -Inf, ymax = Inf, fill = "grey91") +
  geom_line(data = Ox, aes(group = method), colour = "grey62", linewidth = 0.3) +
  geom_errorbar(aes(ymin = pmax(0, .data[[y]] - .data[[ci]]), ymax = .data[[y]] + .data[[ci]], colour = form), width = 0, linewidth = 0.3, show.legend = FALSE, na.rm = TRUE) +
  geom_line(aes(colour = form, linetype = form), linewidth = 0.9) + geom_point(aes(colour = form, shape = form), size = 1.9, stroke = 0.6) +
  facet_wrap(~ size, nrow = 1) + sc + scale_x_continuous(breaks = seq(0, 0.6, 0.2)) +
  labs(x = "effective correlation r of the simulated datasets", y = ylab, tag = tag) + theme_paper(9) + theme(strip.text = element_text(size = 8), axis.title = element_text(size = 8))
pA <- top("sensitivity", "sens_ci", "sensitivity", "A") + scale_y_continuous(breaks = seq(0, 0.8, 0.2)) + coord_cartesian(ylim = c(0, 0.8))
pB <- top("mean_fdp", "fdp_ci", "mean FDP", "B", M[calls >= 5], O[calls >= 5]) + geom_hline(yintercept = 0.05, colour = "grey30", linewidth = 0.3, linetype = "dotted") +
  coord_cartesian(ylim = c(0, 0.15))
# by number of samples -------------------------------------------------------------------------------------------------------
V <- fread("results/corrected_views.tsv")[level == 0.05]
N <- rbind(V[grepl("^hetero|^design", view)][, ratio := "variance ratio of 1.2"], V[grepl("^site variance five", view)][, ratio := "variance ratio of 5"])
N[, `:=`(fdp_ci = 1.96 * fdp_se, calls = mean_calls)]
N[, form := factor(main[sub("^unpaired$", "unpaired_complete_pairs", method)], levels = main)]; 
bot <- function(y, ylab, tag, Nx = N) ggplot(Nx, aes(n_rep, .data[[y]], colour = form, linetype = form, shape = form)) +
  geom_blank(data = N) + geom_line(linewidth = 0.9) + geom_point(size = 1.9, stroke = 0.6) + facet_wrap(~ ratio, nrow = 1, scales = "free_x") + sc +
  scale_x_continuous(breaks = c(3, 4, 5, 6, 8, 10)) + labs(x = "samples per condition", y = ylab, tag = tag) + theme_paper(9) + theme(strip.text = element_text(size = 8), axis.title = element_text(size = 8))
pC <- bot("sensitivity", "sensitivity", "C") + scale_y_continuous(breaks = seq(0, 0.8, 0.2)) + coord_cartesian(ylim = c(0, 0.8))
pD <- bot("mean_fdp", "mean FDP", "D", N[calls >= 5]) + geom_errorbar(aes(ymin = pmax(0, mean_fdp - fdp_ci), ymax = mean_fdp + fdp_ci), width = 0, linewidth = 0.3, linetype = "solid", show.legend = FALSE) +
  geom_hline(yintercept = 0.05, colour = "grey30", linewidth = 0.3, linetype = "dotted") + coord_cartesian(ylim = c(0, 0.15))
fig <- (pA + pB) / (pC + pD) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.text = element_text(size = 7.6), legend.key.width = unit(9, "mm"))
out <- Sys.getenv("FIGOUT", "figures")
ggsave(file.path(out, "Fig_simulations.pdf"), fig, width = 177, height = 130, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros"); ggsave(file.path(out, "Fig_simulations.png"), fig, width = 177, height = 130, units = "mm", dpi = 300, bg = "white")
