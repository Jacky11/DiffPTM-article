# Levels and per-setting summaries of the simulations with variances that differ from site to site, on 40
# datasets per correlation and sample size instead of 20. Seeds 1-20: rows of Table S13 (sheet levels_sims_per_dataset, from
# levels_summary.R); seeds 21-40: run_fdr_levels_more_seeds.R (same five analyses, same settings). The per-dataset
# rows of the new seeds are computed exactly as in levels_summary.R, and the summaries with its functions.
# The unpaired test with two moderated variances (run_two_variance_sims.R, seeds 1-40, rho_bio up to 0.5, 3 to 5 samples) is
# summarised in the same way, separately.
# Usage, from the folder that contains results/two_variances: Rscript levels_merge_hetero.R <levels_sims_per_dataset.tsv (seeds 1-20)> <folder of the new fdr_levels files>
suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE); out <- "results/two_variances"
lev <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30)
per_dataset <- function(ff) rbindlist(lapply(ff, function(f) { z <- readRDS(f); s <- data.table::as.data.table(z$sites); g <- data.table::as.data.table(z$setting)
  if (!"d0" %in% names(g)) g[, `:=`(d0 = NA_real_, var_ratio_median = NA_real_)]
  r <- s[, { ap <- adj_pvalue; pos <- positive == 1; rbindlist(lapply(lev, function(l) { cl <- !is.na(ap) & ap < l
        data.table(level = l, n_tested = sum(!is.na(ap)), n_called = sum(cl), TP = sum(cl & pos), FP = sum(cl & !pos), n_true = sum(pos)) })) }, by = method]
  cbind(g[, .(seed, rho, n_rep, r_median, d0, threshold, var_ratio_median)], r) }))
P1 <- fread(a[1]); P2 <- per_dataset(list.files(a[2], full.names = TRUE))
P2[, `:=`(sensitivity = TP / n_true, fdp = fifelse(n_called > 0, FP / n_called, 0))]
stopifnot(!nrow(merge(unique(P1[, .(seed, rho, n_rep)]), unique(P2[, .(seed, rho, n_rep)]))))
P <- rbind(P1, P2, fill = TRUE)
half <- function(v) if (length(v) > 1) 1.96 * sd(v) / sqrt(length(v)) else NA_real_
S <- function(d, by) d[, .(datasets = .N, sensitivity = mean(sensitivity), sens_ci = half(sensitivity), mean_fdp = mean(fdp), fdp_ci = half(fdp), share_fdp_above_10 = mean(fdp > 0.10),
                           calls = mean(n_called), pooled_fdp = sum(FP) / pmax(sum(n_called), 1), no_call = mean(n_called == 0), r = mean(r_median), d0 = median(d0), threshold = mean(threshold),
                           var_ratio = median(var_ratio_median)), by = by]
ip <- function(x, y, x0) if (min(x) > x0 || max(x) < x0) NA_real_ else approx(x, y, x0, ties = "ordered")$y
M <- function(d, by) d[order(level), { ok <- calls >= 1
    .(level_for_fdp_05 = if (sum(ok) > 1) ip(mean_fdp[ok], level[ok], 0.05) else NA_real_, sensitivity_at_fdp_05 = if (sum(ok) > 1) ip(mean_fdp[ok], sensitivity[ok], 0.05) else NA_real_,
      sensitivity_nominal_05 = sensitivity[level == 0.05], fdp_nominal_05 = mean_fdp[level == 0.05], sensitivity_nominal_10 = sensitivity[level == 0.10], fdp_nominal_10 = mean_fdp[level == 0.10],
      sensitivity_nominal_02 = sensitivity[level == 0.02], fdp_nominal_02 = mean_fdp[level == 0.02]) }, by = by]
summ <- function(P, tag) {
  B <- S(P, c("n_rep", "rho", "method", "level")); R <- S(P[rho <= 0.3], c("n_rep", "method", "level"))
  MM <- rbind(cbind(range = "r of the real datasets (rho_bio 0 to 0.3)", rho = NA_real_, M(R, c("n_rep", "method"))), cbind(range = "one correlation", M(B, c("rho", "n_rep", "method"))), fill = TRUE)
  fwrite(P, file.path(out, paste0(tag, "_per_dataset.tsv.gz")), sep = "\t"); fwrite(B, file.path(out, paste0(tag, "_by_setting.tsv")), sep = "\t")
  fwrite(R, file.path(out, paste0(tag, "_real_range.tsv")), sep = "\t"); fwrite(MM, file.path(out, paste0(tag, "_matched.tsv")), sep = "\t")
  list(B = B, R = R, M = MM)
}
L <- summ(P, "levels40")
# seeds 1-20 against 21-40, real range, nominal 5 %
P[, half := fifelse(seed <= 20, "seeds 1-20", "seeds 21-40")]
Hh <- P[rho <= 0.3 & level == 0.05, .(datasets = .N, mean_fdp = mean(fdp), fdp_ci = half(fdp), pooled_fdp = sum(FP) / pmax(sum(n_called), 1), no_call = mean(n_called == 0), sensitivity = mean(sensitivity)), by = .(n_rep, method, half)]
fwrite(Hh, file.path(out, "levels40_halves.tsv"), sep = "\t")
# two moderated variances
T2 <- per_dataset(list.files("results/two_variances/sims", full.names = TRUE)); T2[, `:=`(sensitivity = TP / n_true, fdp = fifelse(n_called > 0, FP / n_called, 0))]
L2 <- summ(T2, "two_variances")
options(width = 220)
print(L$R[level == 0.05, .(n_rep, method, datasets, mean_fdp = round(mean_fdp, 3), fdp_ci = round(fdp_ci, 3), sens = round(sensitivity, 3), pooled = round(pooled_fdp, 3), no_call = round(no_call, 2))])
print(L$M[range != "one correlation", .(n_rep, method, level_for_fdp_05 = round(level_for_fdp_05, 3), sens_at_05 = round(sensitivity_at_fdp_05, 3), s10 = round(sensitivity_nominal_10, 3), f10 = round(fdp_nominal_10, 3))])
print(Hh[order(n_rep, method, half)])
print(L2$R[level == 0.05, .(n_rep, method, datasets, mean_fdp = round(mean_fdp, 3), fdp_ci = round(fdp_ci, 3), sens = round(sensitivity, 3), pooled = round(pooled_fdp, 3))])
print(L2$M[range != "one correlation", .(n_rep, method, level_for_fdp_05 = round(level_for_fdp_05, 3), sens_at_05 = round(sensitivity_at_fdp_05, 3))])
