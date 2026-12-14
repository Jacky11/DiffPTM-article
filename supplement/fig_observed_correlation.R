# Fig. S15 redrawn with the primary definition of the observed correlation of the real datasets
# (data: Table S8, sheet rho_observed_per_dataset, written by scripts/additional_analyses.R)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) }); source("scripts/theme.R")
C <- as.data.table(read.xlsx("source_data/Table_S8_factorial_sensitivity.xlsx", sheet = "rho_observed_per_dataset"))
Cl <- melt(C[, .(seed, n_rep, rho_simulated, `per-site observed, median over sites` = observed_median, `limma consensus (duplicateCorrelation)` = consensus_limma)],
           id.vars = c("seed", "n_rep", "rho_simulated"), variable.name = "estimate")
Cl[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
real <- data.table(label = c("spike-in (0.03)", "Atg16l1 (0.27)"), y = c(0.03, 0.27))
pS15 <- ggplot(Cl, aes(rho_simulated, value, colour = estimate, shape = estimate)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey60") +
  geom_hline(data = real, aes(yintercept = y), colour = "grey45", linewidth = 0.4) +
  geom_text(data = real, aes(x = 0.02, y = y + 0.035, label = paste("observed in real data:", label)), inherit.aes = FALSE, hjust = 0, size = 2.6, colour = "grey30") +
  geom_errorbar(data = C[, .(rho_simulated, n_rep, observed_q25, observed_q75, rep_lab = paste(n_rep, "vs", n_rep, "samples"))],
                aes(x = rho_simulated, ymin = observed_q25, ymax = observed_q75), inherit.aes = FALSE, width = 0.03, colour = "#2a78d6", alpha = 0.35, linewidth = 0.4) +
  geom_point(size = 2.2, position = position_dodge(width = 0.06)) + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = c("#2a78d6", "#eb6834")) + scale_x_continuous(breaks = c(0, 0.5, 0.9)) + coord_cartesian(ylim = c(-0.5, 1)) +
  labs(x = expression("simulated correlation of biological sample effects, " * rho[bio]), y = expression("correlation estimated from the observed values, " * hat(rho)[obs]),
       title = "Simulated vs observed within-sample correlation", subtitle = "three simulated datasets per point, 20 % missing PTM values; bars: interquartile range over sites") +
  theme_paper(8) + theme(legend.position = "bottom")
ggsave("figures/FigS_rho_observed.pdf", pS15, width = 170, height = 100, units = "mm"); ggsave("figures/FigS_rho_observed.png", pS15, width = 170, height = 100, units = "mm", dpi = 200)
