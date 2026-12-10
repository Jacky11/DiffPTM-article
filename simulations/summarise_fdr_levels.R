# Summary of run_fdr_levels.R: sensitivity and false discovery proportion (FDP) of each analysis at several nominal FDR
# levels, in the simulations whose variances differ from site to site.
# Reads every folder benchmark/results/fdr_levels* (one file per dataset; folders written with a tag hold further analyses
# of the same datasets) and writes, in benchmark/results/fdr_levels_summary:
#   fdr_levels_per_dataset.tsv   one row per dataset, analysis and nominal level
#   fdr_levels_by_setting.tsv    means by sample size, correlation, analysis and level
#   fdr_levels_real_range.tsv    the same, pooled over the correlations of the real datasets (rho_bio 0 to 0.3)
#   fdr_levels_matched.tsv       nominal level at which the mean FDP is 5 %, and sensitivity at that level
# An analysis is summarised on its complete seeds only (seeds for which every sample size and correlation up to 0.3 was
# run), so that an interrupted run gives balanced means. Same definitions as the article: FDP = 0 when no site is called;
# untested sites count as missed.
# Usage, from the folder that contains benchmark/: Rscript summarise_fdr_levels.R
suppressPackageStartupMessages(library(data.table)); options(width = 200)
root <- file.path("benchmark", "results"); out <- file.path(root, "fdr_levels_summary"); dir.create(out, showWarnings = FALSE)
lev <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30)
dirs <- setdiff(list.files(root, pattern = "^fdr_levels", full.names = TRUE), out)
P <- rbindlist(lapply(list.files(dirs, pattern = "[.]rds$", full.names = TRUE), function(f) { z <- readRDS(f); s <- z$sites; g <- z$setting
  if (is.null(s) || !nrow(s)) return(NULL)
  r <- s[, { ap <- adj_pvalue; pos <- positive == 1; rbindlist(lapply(lev, function(a) { cl <- !is.na(ap) & ap < a
        data.table(level = a, n_tested = sum(!is.na(ap)), n_called = sum(cl), TP = sum(cl & pos), FP = sum(cl & !pos), n_true = sum(pos)) })) }, by = method]
  cbind(g[, .(seed, rho, n_rep, r_median, d0, threshold, var_ratio_median)], r) }), fill = TRUE)
P[, `:=`(sensitivity = TP / n_true, fdp = fifelse(n_called > 0, FP / n_called, 0))]
# complete seeds of each analysis in the range of the real datasets
need <- uniqueN(P[rho <= 0.3, .(n_rep, rho)])
ok <- P[rho <= 0.3 & level == 0.05, .(settings = uniqueN(paste(n_rep, rho))), by = .(method, seed)][settings == need]
P <- P[rho > 0.3 | paste(method, seed) %in% ok[, paste(method, seed)]]
fwrite(P, file.path(out, "fdr_levels_per_dataset.tsv"), sep = "\t")
half <- function(v) if (length(v) > 1) 1.96 * sd(v) / sqrt(length(v)) else NA_real_
S <- function(d, by) d[, .(datasets = .N, sensitivity = mean(sensitivity), sens_ci = half(sensitivity), mean_fdp = mean(fdp), fdp_ci = half(fdp), share_fdp_above_10 = mean(fdp > 0.10),
                           calls = mean(n_called), r = mean(r_median), d0 = median(d0), threshold = mean(threshold), var_ratio = median(var_ratio_median)), by = by]
B <- S(P, c("n_rep", "rho", "method", "level")); fwrite(B, file.path(out, "fdr_levels_by_setting.tsv"), sep = "\t")
R <- S(P[rho <= 0.3], c("n_rep", "method", "level")); fwrite(R, file.path(out, "fdr_levels_real_range.tsv"), sep = "\t")
ip <- function(x, y, x0) if (min(x) > x0 || max(x) < x0) NA_real_ else approx(x, y, x0, ties = "ordered")$y
M <- R[order(level), { k <- calls >= 1                          # levels at which an analysis calls less than one site per dataset are left out
    .(datasets = datasets[1], level_for_fdp_05 = if (sum(k) > 1) ip(mean_fdp[k], level[k], 0.05) else NA_real_, sensitivity_at_fdp_05 = if (sum(k) > 1) ip(mean_fdp[k], sensitivity[k], 0.05) else NA_real_,
      sensitivity_nominal_05 = sensitivity[level == 0.05], fdp_nominal_05 = mean_fdp[level == 0.05]) }, by = .(n_rep, method)]
fwrite(M, file.path(out, "fdr_levels_matched.tsv"), sep = "\t")
cat("Complete seeds per analysis (range of the real datasets)\n"); print(ok[, .(seeds = .N, first = min(seed), last = max(seed)), by = method])
cat("\nMean FDP by nominal level\n"); print(dcast(R[level %in% c(0.01, 0.02, 0.05, 0.10, 0.20), .(n_rep, method, datasets, level, x = sprintf("%.3f", mean_fdp))], n_rep + method + datasets ~ level, value.var = "x"))
cat("\nSensitivity by nominal level\n"); print(dcast(R[level %in% c(0.01, 0.02, 0.05, 0.10, 0.20), .(n_rep, method, level, x = sprintf("%.3f", sensitivity))], n_rep + method ~ level, value.var = "x"))
cat("\nMean number of calls\n"); print(dcast(R[level %in% c(0.01, 0.02, 0.05, 0.10, 0.20), .(n_rep, method, level, x = round(calls, 1))], n_rep + method ~ level, value.var = "x"))
cat("\nAt the same observed error (mean FDP of 5 %)\n"); print(M[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
