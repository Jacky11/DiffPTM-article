# Review 29: summary of scripts/review29_levels_sims.R, review29_levels_motrpac.R and review29_levels_yeast.R.
# For each analysis and nominal FDR level: sensitivity, mean false discovery proportion (FDP) and share of datasets whose
# FDP exceeds 0.10 in the simulations with site-specific variances; nominal level at which the mean FDP is 5 % and sensitivity
# at that level (linear interpolation between the levels of the grid); rat and yeast comparisons at each level.
# Outputs in results/review29: levels_sims_per_dataset.tsv, levels_sims_by_setting.tsv, levels_sims_real_range.tsv,
# levels_sims_matched.tsv, levels_rat.tsv, levels_yeast.tsv, levels_summary.log
# Run from the draft folder: Rscript scripts/review29_levels_summary.R
suppressPackageStartupMessages(library(data.table)); options(width = 220); out <- "results/review29"
lev <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30)
ff <- list.files(file.path(out, "levels_sims"), full.names = TRUE)
P <- rbindlist(lapply(ff, function(f) { z <- readRDS(f); s <- z$sites; g <- z$setting
  r <- s[, { ap <- adj_pvalue; pos <- positive == 1; rbindlist(lapply(lev, function(a) { cl <- !is.na(ap) & ap < a
        data.table(level = a, n_tested = sum(!is.na(ap)), n_called = sum(cl), TP = sum(cl & pos), FP = sum(cl & !pos), n_true = sum(pos)) })) }, by = method]
  cbind(g[, .(seed, rho, n_rep, r_median, d0, threshold, var_ratio_median)], r) }))
P[, `:=`(sensitivity = TP / n_true, fdp = fifelse(n_called > 0, FP / n_called, 0))]
fwrite(P, file.path(out, "levels_sims_per_dataset.tsv"), sep = "\t")
half <- function(v) if (length(v) > 1) 1.96 * sd(v) / sqrt(length(v)) else NA_real_
S <- function(d, by) d[, .(datasets = .N, sensitivity = mean(sensitivity), sens_ci = half(sensitivity), mean_fdp = mean(fdp), fdp_ci = half(fdp), share_fdp_above_10 = mean(fdp > 0.10),
                           calls = mean(n_called), r = mean(r_median), d0 = median(d0), threshold = mean(threshold), var_ratio = median(var_ratio_median)), by = by]
B <- S(P, c("n_rep", "rho", "method", "level")); fwrite(B, file.path(out, "levels_sims_by_setting.tsv"), sep = "\t")
R <- S(P[rho <= 0.3], c("n_rep", "method", "level")); fwrite(R, file.path(out, "levels_sims_real_range.tsv"), sep = "\t")
# nominal level at which the mean FDP reaches 5 %, and sensitivity there
ip <- function(x, y, x0) if (min(x) > x0 || max(x) < x0) NA_real_ else approx(x, y, x0, ties = "ordered")$y
M <- function(d, by) d[order(level), { ok <- calls >= 1                                   # levels at which an analysis calls less than one site per dataset are left out
    .(level_for_fdp_05 = if (sum(ok) > 1) ip(mean_fdp[ok], level[ok], 0.05) else NA_real_, sensitivity_at_fdp_05 = if (sum(ok) > 1) ip(mean_fdp[ok], sensitivity[ok], 0.05) else NA_real_,
      sensitivity_nominal_05 = sensitivity[level == 0.05], fdp_nominal_05 = mean_fdp[level == 0.05], sensitivity_nominal_10 = sensitivity[level == 0.10], fdp_nominal_10 = mean_fdp[level == 0.10],
      sensitivity_nominal_02 = sensitivity[level == 0.02], fdp_nominal_02 = mean_fdp[level == 0.02]) }, by = by]
MM <- rbind(cbind(range = "r of the real datasets (rho_bio 0 to 0.3)", rho = NA_real_, M(R, c("n_rep", "method"))), cbind(range = "one correlation", M(B, c("rho", "n_rep", "method"))), fill = TRUE)
fwrite(MM, file.path(out, "levels_sims_matched.tsv"), sep = "\t")
sink(file.path(out, "levels_summary.log"), split = TRUE)
cat("datasets:", length(ff), "\n"); print(dcast(P[level == 0.05], n_rep + method ~ rho, value.var = "seed", fun.aggregate = length))
cat("\nSettings: observed effective correlation, prior df, threshold, variance ratio\n"); print(unique(B[, .(n_rep, rho, r = round(r, 3), d0 = round(d0, 2), threshold = round(threshold, 2), var_ratio = round(var_ratio, 1))]))
f3 <- function(x) sprintf("%.3f", x); f2 <- function(x) sprintf("%.2f", x)
cat("\nRange of the real datasets (rho_bio 0 to 0.3, 80 datasets per sample size): mean FDP by nominal level\n"); print(dcast(R[, .(n_rep, method, level, x = f3(mean_fdp))], n_rep + method ~ level, value.var = "x"))
cat("\nsensitivity\n"); print(dcast(R[, .(n_rep, method, level, x = f2(sensitivity))], n_rep + method ~ level, value.var = "x"))
cat("\nmean number of calls\n"); print(dcast(R[, .(n_rep, method, level, x = round(calls))], n_rep + method ~ level, value.var = "x"))
cat("\nshare of datasets with FDP > 0.10\n"); print(dcast(R[, .(n_rep, method, level, x = f2(share_fdp_above_10))], n_rep + method ~ level, value.var = "x"))
cat("\nratio of the mean FDP to the nominal level\n"); print(dcast(R[, .(n_rep, method, level, x = f2(mean_fdp / level))], n_rep + method ~ level, value.var = "x"))
cat("\nAt the same observed error: nominal level giving a mean FDP of 5 %, and sensitivity there\n"); print(MM[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
cat("\nBy correlation, nominal 5 %: sensitivity and mean FDP\n"); print(dcast(B[level == 0.05, .(n_rep, method, rho, x = paste(f2(sensitivity), f3(mean_fdp)))], n_rep + method ~ rho, value.var = "x"))
# ---- cross-check with the earlier runs at the nominal 5 % (same seeds) ------------------------------------------------------
old <- fread("results/review28/sim_per_dataset.tsv")[scenario == "hetero" & rate == 0.2]; old[method == "unpaired_complete_pairs", method := "unpaired_cp"]; new <- copy(P[level == 0.05]); new[method == "unpaired", method := "unpaired_cp"]
ck <- merge(old[, .(seed, n_rep, rho, method, n_called_old = n_called, FP_old = FP)], new[, .(seed, n_rep, rho, method, n_called, FP)], by = c("seed", "n_rep", "rho", "method"))
cat("\nCross-check with the earlier runs (same seeds, nominal 5 %): datasets compared and identical, by analysis\n"); print(ck[, .(compared = .N, identical = sum(n_called == n_called_old & FP == FP_old), max_diff_calls = max(abs(n_called - n_called_old))), by = method])
# ---- rat and yeast ----------------------------------------------------------------------------------------------------------
m <- fread("results/motrpac/motrpac_models_per_test_levels.tsv")
rat <- rbind(m[kind == "null", .(what = "comparisons without change (3 vs 3)", comparisons = .N, with_calls = sum(calls > 0), calls = sum(calls), confirmed = NA_real_), by = .(method, level)],
             m[kind == "six" & group == "SED", .(what = "females vs males, sedentary (6 vs 6)", comparisons = .N, with_calls = sum(calls > 0), calls = sum(calls), confirmed = sum(concordant) / sum(evaluable)), by = .(method, level)],
             m[kind == "six", .(what = "females vs males, five groups (6 vs 6)", comparisons = .N, with_calls = sum(calls > 0), calls = sum(calls), confirmed = sum(concordant) / sum(evaluable)), by = .(method, level)])
fwrite(rat, file.path(out, "levels_rat.tsv"), sep = "\t"); cat("\nRat\n"); print(rat[order(what, method, level), lapply(.SD, function(z) if (is.double(z)) round(z, 3) else z)])
y <- fread("results/yeast/yeast_per_split_levels.tsv")
ye <- rbind(y[kind == "null", .(what = "comparisons without change (3 vs 3)", strain = "all", comparisons = .N, with_calls = sum(calls > 0), calls_mean = mean(calls), calls_median = as.numeric(median(calls)), confirmed = NA_real_), by = .(method, level)],
            y[kind == "holdout", .(what = "mutant vs control (3 vs 3)", comparisons = .N, with_calls = sum(calls > 0), calls_mean = mean(calls), calls_median = as.numeric(median(calls)), confirmed = sum(concordant) / sum(evaluable)), by = .(strain, method, level)], fill = TRUE)
fwrite(ye, file.path(out, "levels_yeast.tsv"), sep = "\t"); cat("\nYeast\n"); print(ye[order(what, strain, method, level), lapply(.SD, function(z) if (is.double(z)) round(z, 3) else z)])
sink()
