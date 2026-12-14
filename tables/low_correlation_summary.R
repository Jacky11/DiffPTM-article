# The seven analyses over the correlation of the biological sample effects, rho_bio = 0, 0.1, 0.2, 0.3, 0.5 and
# 0.9, in two variance structures: the main benchmark (variances homogeneous over sites; 20 % missing PTM values; three shares
# of values missing at random pooled) and variances heterogeneous over sites (20 % missing values, half missing at random).
# Every simulated dataset is placed on the scale of the real datasets by its median per-site effective correlation
# (pairing_advice()).
# Sources (same data-generating seeds everywhere):
#   rho_bio 0, 0.5, 0.9 : main benchmark, results/calibration_factor/latest_versions_per_dataset.tsv (per-site, consensus, msqrob2PTM,
#                         unpaired model on every observed value), results/sim2/sim2_metrics.tsv (MSstatsPTM),
#                         results/pairing_other_datasets/prophosqua_all_per_dataset.tsv (prophosqua);
#                         heterogeneous variances, bench324/additional/additional_hetero_metrics.tsv and the same prophosqua file;
#                         unpaired model on complete pairs and diagnostics, results/low_correlation/unpaired (inst/benchmark/run_low_correlation.R of the package)
#   rho_bio 0.1-0.3     : results/low_correlation/rho, msstats, rho_hetero, msstats_hetero (inst/benchmark/run_low_correlation.R of the package)
# Outputs: results/low_correlation/sim_per_dataset.tsv, sim_by_setting.tsv (Fig. 4), sim_table3.tsv (numbers of Table 3),
#          sim_all_settings.tsv (every setting of the main benchmark), sim_text_numbers.txt
# Run from the draft folder: Rscript scripts/low_correlation_summary.R [bench324 folder]
suppressPackageStartupMessages(library(data.table)); options(width = 230); set.seed(8)
B <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else Sys.getenv("DIFFPTM_BENCH", "benchmark/results"); out <- "results/low_correlation"
rdp <- function(part) { f <- list.files(file.path(out, part), full.names = TRUE); if (!length(f)) return(NULL); rbindlist(lapply(f, readRDS), fill = TRUE) }
keep <- c("scenario", "seed", "n_rep", "rate", "pi_mcar", "rho", "method", "n_tested", "n_called", "TP", "FP", "sensitivity", "observed_fdr", "auc", "compensated_called")
std <- function(d, map = NULL) { d <- as.data.table(d); if ("engine" %in% names(d)) setnames(d, "engine", "method"); if ("analysis" %in% names(d)) d <- d[analysis == "ptm_DPU"]; if ("fdr" %in% names(d)) d <- d[fdr == 0.05]
  if (!is.null(map)) { d <- d[method %in% names(map)]; d[, method := map[method]] }; if (!"compensated_called" %in% names(d)) d[, compensated_called := NA_real_]; d[, intersect(keep, names(d)), with = FALSE] }
# ---- new runs ---------------------------------------------------------------------------------------------------------
new <- rbind(rdp("rho"), rdp("msstats"), rdp("rho_hetero"), rdp("msstats_hetero"), fill = TRUE)
U <- rdp("unpaired"); diag <- unique(rbind(new, U, fill = TRUE)[, .(scenario, seed, n_rep, rate, pi_mcar, rho, r_median, residual_df, d0, threshold, rho_obs_median, var_ratio_median)])
diag <- diag[, lapply(.SD, mean), by = .(scenario, seed, n_rep, rate, pi_mcar, rho)]
new <- std(new, c(per_site = "per_site", consensus = "consensus", unpaired = "unpaired_complete_pairs", unpaired_all_values = "unpaired", MSstatsPTM = "MSstatsPTM", msqrob2PTM = "msqrob2PTM",
                  prophosqua_model_first = "prophosqua_model_first", prophosqua_correct_first = "prophosqua_correct_first"))
Uc <- std(U, c(unpaired = "unpaired_complete_pairs"))
# ---- earlier runs -----------------------------------------------------------------------------------------------------
L <- std(fread("results/calibration_factor/latest_versions_per_dataset.tsv")[scenario == "grid"], c(per_site = "per_site", consensus = "consensus", unpaired = "unpaired", msqrob2PTM = "msqrob2PTM"))
M <- fread("results/sim2/sim2_metrics.tsv"); if ("engine" %in% names(M)) setnames(M, "engine", "method"); M <- std(M[imputation == "none"][, scenario := "grid"], c(msstatsptm = "MSstatsPTM"))
P <- std(fread("results/pairing_other_datasets/prophosqua_all_per_dataset.tsv"), c(prophosqua_model_first = "prophosqua_model_first", prophosqua_correct_first = "prophosqua_correct_first"))
H <- std(fread(file.path(B, "additional/additional_hetero_metrics.tsv"))[n_rep %in% c(3, 5)][, scenario := "hetero"],
         c(per_site = "per_site", consensus_complete = "consensus", unpaired = "unpaired", msqrob2ptm = "msqrob2PTM", msstatsptm = "MSstatsPTM"))
V <- std(fread(file.path(B, "additional/additional_variance_metrics.tsv"))[n_rep %in% c(3, 5)],
         c(per_site = "per_site", consensus_complete = "consensus", unpaired = "unpaired", msqrob2ptm = "msqrob2PTM", msstatsptm = "MSstatsPTM"))
# The datasets of inst/benchmark/run_fdr_levels.R of the package at the nominal 5 % (variances different from site to site, seeds 1 to 20 at
# the six correlations; the earlier runs had 10 seeds at rho_bio 0.1 to 0.3 and 10 for prophosqua). Identical to the earlier runs on
# the seeds in common (checked in scripts/levels_summary.R), so they only add the missing seeds.
X <- fread("results/nominal_levels/levels_sims_per_dataset.tsv")[level == 0.05]
X[, `:=`(scenario = "hetero", rate = 0.2, pi_mcar = 0.5, observed_fdr = fdp, auc = NA_real_, compensated_called = NA_real_, rho_obs_median = NA_real_)]; X[method == "unpaired", method := "unpaired_complete_pairs"]
diag <- rbind(diag, unique(X[, .(scenario, seed, n_rep, rate, pi_mcar, rho, r_median, residual_df = NA_real_, d0, threshold, rho_obs_median, var_ratio_median)]), fill = TRUE)
diag <- diag[, lapply(.SD, function(z) if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE)), by = .(scenario, seed, n_rep, rate, pi_mcar, rho)]
A <- rbind(new, Uc, L, M, P, H, V, X[, intersect(keep, names(X)), with = FALSE], fill = TRUE); A[is.na(observed_fdr), observed_fdr := 0]                 # FDP = 0 when nothing is called
A <- unique(A, by = c("scenario", "seed", "n_rep", "rate", "pi_mcar", "rho", "method"))
A <- merge(A, diag, by = c("scenario", "seed", "n_rep", "rate", "pi_mcar", "rho"), all.x = TRUE)
fwrite(A, file.path(out, "sim_per_dataset.tsv"), sep = "\t")
cat("datasets per scenario, method and rho (20 % missing values):\n"); print(dcast(A[rate == 0.2], scenario + method ~ rho, value.var = "seed", fun.aggregate = length))
half <- function(v) if (length(v) > 1) 1.96 * sd(v) / sqrt(length(v)) else NA_real_
S <- function(d, by) d[, .(datasets = .N, sensitivity = mean(sensitivity), sens_ci = half(sensitivity), mean_fdp = mean(observed_fdr), fdp_ci = half(observed_fdr), calls = mean(n_called), compensated = mean(compensated_called, na.rm = TRUE),
                           r = mean(r_median, na.rm = TRUE), rho_obs = mean(rho_obs_median, na.rm = TRUE), d0 = median(d0, na.rm = TRUE), threshold = mean(threshold, na.rm = TRUE), var_ratio = mean(var_ratio_median, na.rm = TRUE)), by = by]
# ---- Fig. 4: by setting -----------------------------------------------------------------------------------------------
F4 <- S(A[rate == 0.2 & scenario %in% c("grid", "hetero")], c("scenario", "n_rep", "rho", "method"))
rr <- A[rate == 0.2 & scenario %in% c("grid", "hetero") & !is.na(r_median), .(r_setting = mean(r_median), rho_obs_setting = mean(rho_obs_median, na.rm = TRUE), d0_setting = median(d0), threshold_setting = mean(threshold)), by = .(scenario, n_rep, rho)]
F4 <- merge(F4[, !c("r", "rho_obs", "d0", "threshold", "var_ratio")], rr, by = c("scenario", "n_rep", "rho"), all.x = TRUE); setorder(F4, scenario, n_rep, method, rho)
fwrite(F4, file.path(out, "sim_by_setting.tsv"), sep = "\t")
w <- function(d, v, dg) dcast(d[, .(x = sprintf(paste0("%.", dg, "f"), get(v))), by = .(scenario, n_rep, rho, method)], scenario + n_rep + method ~ rho, value.var = "x")
cat("\nsensitivity:\n"); print(w(F4, "sensitivity", 2)); cat("\nmean FDP:\n"); print(w(F4, "mean_fdp", 3)); cat("\nhalf-width of the 95 % interval of the mean FDP:\n"); print(w(F4, "fdp_ci", 3))
cat("\ndatasets:\n"); print(dcast(F4, scenario + n_rep + method ~ rho, value.var = "datasets"))
cat("\nobserved effective correlation, prior df and threshold of the settings:\n"); print(rr[order(scenario, n_rep, rho), lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
# ---- all settings of the main benchmark, and the variance structures ----------------------------------------------------
G <- A[scenario == "grid"]; bs <- S(G, c("method", "n_rep", "rate", "pi_mcar", "rho")); fwrite(bs, file.path(out, "sim_all_settings.tsv"), sep = "\t")
T3 <- rbind(
  cbind(block = "main benchmark, all settings (rho_bio 0, 0.5, 0.9)", S(G[rho %in% c(0, 0.5, 0.9)], "method")),
  cbind(block = "main benchmark, 20 % missing, rho_bio 0 to 0.3", S(G[rate == 0.2 & rho <= 0.3], "method")),
  cbind(block = "main benchmark, 20 % missing, all six rho_bio", S(G[rate == 0.2], "method")),
  cbind(block = "highest mean FDP among the settings (rho_bio 0, 0.5, 0.9; 54 settings)", bs[rho %in% c(0, 0.5, 0.9), .(datasets = .N, mean_fdp = max(mean_fdp), setting = paste(n_rep[which.max(mean_fdp)], rate[which.max(mean_fdp)], pi_mcar[which.max(mean_fdp)], rho[which.max(mean_fdp)])), by = method]),
  cbind(block = "lowest and highest mean FDP among the 72 settings at 20 % missing values or rho_bio 0, 0.5, 0.9", bs[, .(datasets = .N, mean_fdp = max(mean_fdp), lowest = min(mean_fdp)), by = method]),
  cbind(block = "heterogeneous variances, rho_bio 0 to 0.3", S(A[scenario == "hetero" & rho <= 0.3], c("method", "n_rep"))),
  cbind(block = "heterogeneous variances, rho_bio 0, 0.5, 0.9 (as in the earlier table)", S(A[scenario == "hetero" & rho %in% c(0, 0.5, 0.9)], "method")),
  cbind(block = "site variance 6 x protein", S(A[scenario == "site_var" & rho %in% c(0, 0.5, 0.9)], "method")),
  cbind(block = "site variance 6 x protein, heterogeneous", S(A[scenario == "site_var_hetero" & rho %in% c(0, 0.5, 0.9)], "method")), fill = TRUE)
fwrite(T3, file.path(out, "sim_table3.tsv"), sep = "\t")
print(T3[, .(block = substr(block, 1, 60), method, n_rep, datasets, sens = round(sensitivity, 3), fdp = round(mean_fdp, 3), ci = round(fdp_ci, 3), lowest = round(lowest, 3), setting)], nrows = 300)
# settings (variance structure x samples x rho_bio) in which the mean FDP exceeds 0.06, or 0.075, per method
ex <- F4[, .(settings = .N, above_0.06 = sum(mean_fdp > 0.06), above_0.075 = sum(mean_fdp > 0.075), highest = max(mean_fdp), lowest = min(mean_fdp)), by = method]
cat("\nsettings of Fig. 4 (2 structures x 2 sizes x 6 correlations) with a mean FDP above 0.06 and 0.075:\n"); print(ex)
