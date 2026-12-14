# Fig. S18: the calibration factor of Supplementary Note 1 (point 6) against Monte Carlo and limma
# (inputs written by scripts/theory_check.R)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
a <- fread("results/calibration_factor/theory_check_fixed.tsv"); b <- fread("results/calibration_factor/theory_check_limma.tsv")[structure == "heterogeneous"]
a[, form := fifelse(c == 0, "unpaired (c = 0)", paste0("working correlation c = ", c))]
pA <- ggplot(a, aes(predicted_05, observed_05, colour = form, shape = factor(n))) + geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = 0.05, linetype = 3, colour = "grey50", linewidth = 0.3) + geom_point(size = 1.8, alpha = 0.9) +
  scale_colour_manual(values = c("#0b3d7a", "#c8553d", "#6a8d3a"), name = NULL) + scale_shape_manual(values = c(16, 17), name = "samples per condition") +
  scale_x_continuous(trans = "sqrt", breaks = c(0.01, 0.05, 0.1, 0.2)) + scale_y_continuous(trans = "sqrt", breaks = c(0.01, 0.05, 0.1, 0.2)) +
  labs(x = "predicted rejection rate of null sites (Eq. 9)", y = "observed (Monte Carlo, 200,000 draws)", title = "Fixed variance ratio k, correlation and working correlation c", tag = "A",
       subtitle = "54 settings: k = 1, 3, 6; correlation 0, 0.3, 0.6; nominal level 0.05") + theme_paper(9) + theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))
m <- melt(b, id.vars = c("n", "class", "mean_r", "consensus_correlation"), measure.vars = c("predicted_05", "observed_05_ordinary_t", "observed_05_moderated_t"))
m[, variable := factor(c(predicted_05 = "predicted (Eq. 9)", observed_05_ordinary_t = "limma, ordinary t", observed_05_moderated_t = "limma, moderated t")[as.character(variable)],
                       levels = c("predicted (Eq. 9)", "limma, ordinary t", "limma, moderated t"))]
m[, panel := paste0(n, " samples per condition")]
pB <- ggplot(m, aes(mean_r, value, colour = variable, shape = variable)) + geom_hline(yintercept = 0.05, linetype = 3, colour = "grey50", linewidth = 0.3) +
  geom_vline(aes(xintercept = consensus_correlation), colour = "grey70", linewidth = 0.3) + geom_line(linewidth = 0.4) + geom_point(size = 1.8) + facet_wrap(~ panel) +
  scale_colour_manual(values = c("black", "#0b3d7a", "#c8553d"), name = NULL) + scale_shape_manual(values = c(4, 16, 17), name = NULL) +
  labs(x = "effective correlation r of the sites (mean of each fifth)", y = "null sites with p < 0.05", title = "Consensus model, 12,000 null sites, heterogeneous variance ratios", tag = "B",
       subtitle = "correlation 0.5 at every site; variance ratio log-normal around 6; vertical line: consensus correlation") + theme_paper(9) + theme(legend.position = "bottom")
g <- pA / pB + plot_layout(heights = c(1.15, 1))
ggsave("figures/FigS_theory_check.pdf", g, width = 180, height = 200, units = "mm"); ggsave("figures/FigS_theory_check.png", g, width = 180, height = 200, units = "mm", dpi = 200, bg = "white")
