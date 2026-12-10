# Review 5, minor point 4: null behaviour of the spread diagnostic of dpu_diagnostics(). When every site has the
# same site-to-protein variance ratio (sd_heterogeneity = 0), the excess variance of the observed log variance ratio
# over its sampling expectation (log_var_ratio_excess) should be centred on 0 and the estimated spread of the log SD
# ratio (log_sd_ratio_sd) close to 0, whatever the correlation; with heterogeneous ratios it should grow with the
# simulated heterogeneity. 10 datasets per setting.
# Run from the draft folder: Rscript scripts/review5_diagnostic_null.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table)); options(width = 200)
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
grid <- CJ(seed = 1:10, n_rep = c(3, 5), rho = c(0, 0.5, 0.9), k = c(1, 2.5), h = c(0, 0.5, 1))
R <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { g <- grid[i]
  sim <- q(simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, seed = g$seed, site_sd_factor = g$k, sd_heterogeneity = g$h))
  x <- q(match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id"))
  d <- q(dpu_diagnostics(x)); cbind(g, d[, c("rho_obs_pooled", "log_var_ratio_median", "log_var_ratio_excess", "log_sd_ratio_sd", "recommended")]) }))
fwrite(R, "results/review/diagnostic_null_per_dataset.tsv", sep = "\t")
S <- R[, .(datasets = .N, excess_mean = round(mean(log_var_ratio_excess), 3), excess_sd = round(sd(log_var_ratio_excess), 3),
           spread_mean = round(mean(log_sd_ratio_sd), 3), spread_max = round(max(log_sd_ratio_sd), 3), above_0.3 = sum(log_sd_ratio_sd > 0.3),
           rho_pooled = round(mean(rho_obs_pooled), 2)), by = .(site_sd_factor = k, sd_heterogeneity = h, n_rep, rho)][order(site_sd_factor, sd_heterogeneity, n_rep, rho)]
fwrite(S, "results/review/diagnostic_null_summary.tsv", sep = "\t"); print(S)
