# Missingness linked to the condition. Per-site paired single model; 20 datasets per setting.
#   baseline          : 20 % missing PTM values, half at random, half intensity-dependent
#   intensity80       : 80 % of the missing values intensity-dependent (a site lowered in a condition is more often
#                       missing there, so missingness depends on the condition through the effect)
#   unequal_rates     : missing rate of condition B twice that of condition A
#   unequal_intensity : both
# Reported: mean FDP at nominal 5 %, sensitivity (untested true changes missed), fraction of true changes tested,
# sensitivity among tested true changes, bias of the usage estimates of the tested sites.
args <- commandArgs(TRUE); pkg <- if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM")
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
scen <- list(baseline = list(pi_mcar = 0.5), intensity80 = list(pi_mcar = 0.2), unequal_rates = list(pi_mcar = 0.5, rate_B_factor = 2),
             unequal_intensity = list(pi_mcar = 0.2, rate_B_factor = 2))
one <- function(sc, n_rep, seed) {
  p <- scen[[sc]]
  sim <- q(do.call(simulate_ptm_features, c(list(n_rep = n_rep, rho = 0.5, rate = c(0.1, 0.2), seed = seed), p)))
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  r <- q(method_limma(x, make_contrasts(x), analyses = "ptm_DPU", pi0_method = "bh"))
  tr <- as.data.table(truth_table(x))[analysis == "ptm_DPU"]; ev <- evaluate_against_truth(r, truth_table(x), fdr = 0.05)
  m <- merge(tr, as.data.table(r)[, .(feature_id, log2FC, adj_pvalue)], by = "feature_id", all.x = TRUE)
  pos <- m[positive == TRUE]; tested <- !is.na(pos$adj_pvalue)
  data.table(scenario = sc, n_rep = n_rep, seed = seed, fdp = ifelse(is.na(ev$observed_fdr), 0, ev$observed_fdr), sensitivity = ev$sensitivity,
             true_changes_tested = mean(tested), sensitivity_among_tested = mean(pos$adj_pvalue[tested] < 0.05),
             bias = m[!is.na(log2FC), mean(log2FC - true_log2fc)], bias_true_changes = pos[tested, mean(abs(log2FC) - abs(true_log2fc))])
}
g <- CJ(sc = names(scen), n_rep = c(3, 5), seed = 1:20)
R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$sc[i], g$n_rep[i], g$seed[i]), mc.cores = 2))
dir.create("results/testability_checks", showWarnings = FALSE); fwrite(R, "results/testability_checks/missingness_per_dataset.tsv", sep = "\t")
S <- R[, .(datasets = .N, mean_fdp = round(mean(fdp), 3), fdp_ci = round(1.96 * sd(fdp) / sqrt(.N), 3), sensitivity = round(mean(sensitivity), 3),
           true_changes_tested = round(mean(true_changes_tested), 3), sensitivity_among_tested = round(mean(sensitivity_among_tested), 3),
           bias = round(mean(bias), 3), bias_true_changes = round(mean(bias_true_changes), 3)), by = .(scenario, n_rep)]
fwrite(S, "results/testability_checks/missingness_summary.tsv", sep = "\t"); print(S)
