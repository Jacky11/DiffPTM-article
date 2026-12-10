# Distribution of the per-dataset false discovery proportion and of the number of calls in the
# simulations (review request), and verification of the numbers quoted in Table 1 / main text.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("scripts/theme.R")
out <- "results/review"; dir.create(out, showWarnings = FALSE)
m <- fread("results/sim2/sim2_metrics.tsv")
d <- m[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" &
       method %in% c("limma", "limma_fixed", "limma_allobs", "limma_unpaired", "msqrob2ptm", "msstatsptm", "msstatsptm_native", "no_correction")]
d[, arm := method]
d[, no_call := n_called == 0]; d[is.na(observed_fdr), observed_fdr := 0]     # FDP = 0 when nothing is called (BH convention)

# --- Check Table 1 / text: 3 samples, 20 % missing, rho fixed, pooled over the three MCAR fractions ---
chk <- d[n_rep == 3 & rate == 0.2, .(n_datasets = .N, sensitivity = round(mean(sensitivity), 3), mean_fdp = round(mean(observed_fdr), 3),
                                     median_calls = as.numeric(median(n_called))), by = .(method, rho)][order(method, rho)]
cat("\n== Table 1 check (3 vs 3, 20 % missing, pooled over MCAR fractions) ==\n"); print(chk)
chk5 <- d[n_rep == 5 & rate == 0.2, .(n_datasets = .N, sensitivity = round(mean(sensitivity), 3), mean_fdp = round(mean(observed_fdr), 3)), by = .(method, rho)][order(method, rho)]
cat("\n== 5 vs 5 ==\n"); print(chk5)
cat("\n== all simulations, mean FDP ==\n"); print(d[, .(n = .N, n_no_call = sum(is.na(observed_fdr) | n_called == 0), mean_fdp_na_rm = round(mean(observed_fdr, na.rm = TRUE), 3), mean_fdp_zero_if_no_call = round(mean(fifelse(is.na(observed_fdr), 0, observed_fdr)), 3)), by = method])
comb <- d[, .(mean_fdp = mean(observed_fdr, na.rm = TRUE), n = .N), by = .(method, n_rep, rate, pi_mcar, rho)]
cat("\n== worst combination per method ==\n"); print(comb[, .SD[which.max(mean_fdp)], by = method])
cat("\n== compensated / class numbers are in sim2_by_class ==\n")

# --- Distribution of FDP per dataset -----------------------------------------------------------------
summ <- d[, { f <- observed_fdr; .(n_datasets = .N, mean_fdp = mean(f), sd_fdp = sd(f), mean_fdp_given_calls = mean(f[!no_call]),
              ci_lo = mean(f) - 1.96 * sd(f) / sqrt(.N), ci_hi = mean(f) + 1.96 * sd(f) / sqrt(.N),
              median_fdp = median(f), q10 = quantile(f, 0.1), q90 = quantile(f, 0.9),
              frac_fdp_above_0.05 = mean(f > 0.05), frac_fdp_above_0.10 = mean(f > 0.10),
              median_calls = as.numeric(median(n_called)), min_calls = as.numeric(min(n_called)), max_calls = as.numeric(max(n_called)),
              median_tp = as.numeric(median(TP)), median_fp = as.numeric(median(FP)), n_no_call = sum(no_call),
              sensitivity = mean(sensitivity)) },
          by = .(method, n_rep, rate, rho)][order(method, n_rep, rate, rho)]
fwrite(summ, file.path(out, "fdp_distribution_summary.tsv"), sep = "\t")
# by missingness mechanism (share of values missing completely at random), 20 % missing values
mech <- d[rate == 0.2, .(n_datasets = .N, sensitivity = mean(sensitivity), sens_ci = 1.96 * sd(sensitivity) / sqrt(.N), mean_fdp = mean(observed_fdr),
                         fdp_ci = 1.96 * sd(observed_fdr) / sqrt(.N), median_calls = as.numeric(median(n_called))), by = .(method, n_rep, rho, pi_mcar)][order(method, n_rep, rho, -pi_mcar)]
fwrite(mech, file.path(out, "fdp_by_missingness_mechanism.tsv"), sep = "\t")
cat("\n== by MCAR share (3 vs 3, 20 % missing) ==\n"); print(dcast(mech[n_rep == 3 & method %in% c("limma", "limma_fixed", "msqrob2ptm", "msstatsptm")], method + rho ~ pi_mcar, value.var = "mean_fdp"), digits = 3)
cat("\n== FDP distribution, 20 % missing ==\n")
print(summ[rate == 0.2, .(method, n_rep, rho, n_datasets, mean = round(mean_fdp, 3), median = round(median_fdp, 3), q10 = round(q10, 3), q90 = round(q90, 3),
                          above5 = round(frac_fdp_above_0.05, 2), calls = median_calls, fp = median_fp)])

# Bootstrap CI of the mean FDP for the headline numbers (compare with normal-theory CI)
set.seed(1)
boot <- d[rate == 0.2 & !is.na(observed_fdr), { b <- replicate(2000, mean(sample(observed_fdr, replace = TRUE)))
  .(mean_fdp = mean(observed_fdr), boot_lo = quantile(b, 0.025), boot_hi = quantile(b, 0.975),
    norm_lo = mean(observed_fdr) - 1.96 * sd(observed_fdr) / sqrt(.N), norm_hi = mean(observed_fdr) + 1.96 * sd(observed_fdr) / sqrt(.N)) },
  by = .(method, n_rep, rho)]
fwrite(boot, file.path(out, "fdp_bootstrap_ci.tsv"), sep = "\t")
cat("\n== bootstrap vs normal CI (20 % missing) ==\n"); print(boot[method %in% c("limma", "msqrob2ptm", "msstatsptm"), lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])

# --- Figure: FDP per dataset (boxplots) and number of calls ----------------------------------------
dd <- d[rate == 0.2 & method != "no_correction"]
dd <- dd[method != "limma_allobs"]
levels_m <- c("Per-site paired single model (default)", "Consensus single model", "Unpaired single model", "msqrob2PTM (harmonised)", "MSstatsPTM (harmonised)", "MSstatsPTM native")
dd[, method := factor(c(limma_fixed = levels_m[1], limma = levels_m[2], limma_unpaired = levels_m[3], msqrob2ptm = levels_m[4], msstatsptm = levels_m[5], msstatsptm_native = levels_m[6])[method], levels = levels_m)]
dd[, rho_lab := factor(paste0("rho[bio] == ", rho))]; dd[, rep_lab := paste0(n_rep, " vs ", n_rep, " samples")]
cols <- setNames(c("#0b3d7a", "#2a78d6", "#9ec3ec", "#1baf7a", "#eb6834", "#f6c3a6"), levels_m)
pA <- ggplot(dd, aes(method, observed_fdr, fill = method)) +
  geom_hline(yintercept = 0.05, linetype = 3) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.3, width = 0.7) +
  facet_grid(rep_lab ~ rho_lab, labeller = labeller(rho_lab = label_parsed)) + scale_fill_manual(values = cols) +
  labs(x = NULL, y = "False discovery proportion per simulated dataset (nominal 5 %)") + coord_cartesian(ylim = c(0, 0.25)) +
  theme_paper() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
pB <- ggplot(dd, aes(method, n_called, fill = method)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.3, width = 0.7) +
  geom_hline(yintercept = 225, linetype = 3) +
  facet_grid(rep_lab ~ rho_lab, labeller = labeller(rho_lab = label_parsed)) + scale_fill_manual(values = cols) +
  labs(x = NULL, y = "Sites called at 5 % FDR per dataset (dotted line: 225 true usage changes)") +
  theme_paper() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
g <- (pA / pB) + patchwork::plot_layout(guides = "collect", heights = c(1, 1)) + patchwork::plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave("figures/FigS_fdp_distribution.pdf", g, width = 8, height = 9)
ggsave("figures/FigS_fdp_distribution.png", g, width = 8, height = 9, dpi = 200, bg = "white")

# How many true usage changes per dataset?
cat("\n== positives per dataset ==\n"); print(d[, .(pos = median(TP + FN)), by = .(n_rep)])
