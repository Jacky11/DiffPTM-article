# Summaries of run_two_variance_sims.R. For each dataset, analysis and nominal FDR level: calls, false calls, FDP
# (0 without calls) and sensitivity (true usage changes called / all true usage changes, untested ones counting as missed);
# share of null sites with p < 0.001 among the tested ones. Then means over the datasets of each setting with percentile
# bootstrap 95 % intervals, pooled FDP, share of datasets without calls, and the sensitivity of each analysis at a mean FDP
# of 0.05 (linear interpolation between nominal levels), over the range of the medians of the real datasets (rho_bio 0 to 0.3).
# Usage, from the folder that contains results/two_variances/sims: Rscript summarise_two_variance_sims.R
suppressPackageStartupMessages(library(data.table)); set.seed(31)
f <- list.files("results/two_variances/sims", full.names = TRUE)
levels <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2)
D <- rbindlist(lapply(f, function(p) { z <- readRDS(p); s <- z$sites; g <- z$setting; npos <- sum(s$positive[s$method == s$method[1]] == 1)
  rbindlist(lapply(split(s, s$method), function(m) rbindlist(lapply(levels, function(l) { cl <- !is.na(m$adj_pvalue) & m$adj_pvalue < l
    data.table(id = g$id, n_rep = g$n_rep, rho = g$rho, seed = g$seed, r_median = g$r_median, method = m$method[1], level = l, tested = sum(!is.na(m$pvalue)),
               calls = sum(cl), false = sum(cl & m$positive == 0), true = sum(cl & m$positive == 1), positives = npos,
               null_p001 = mean(m$pvalue[m$positive == 0 & !is.na(m$pvalue)] < 0.001)) })))) }))
D[, fdp := ifelse(calls > 0, false / calls, 0)][, sens := true / positives]
fwrite(D, "results/two_variances/two_variances_per_dataset.tsv.gz", sep = "\t")
ci <- function(v) { b <- replicate(2000, mean(sample(v, replace = TRUE))); sprintf("%.3f (%.3f-%.3f)", mean(v), quantile(b, 0.025), quantile(b, 0.975)) }
S <- D[, .(datasets = .N, r_median = median(r_median, na.rm = TRUE), mean_fdp = mean(fdp), mean_fdp_ci = ci(fdp), sensitivity = mean(sens), sensitivity_ci = ci(sens),
           pooled_fdp = sum(false) / max(sum(calls), 1), no_call = mean(calls == 0), null_p001_ratio = mean(null_p001) / 0.001), by = .(n_rep, rho, method, level)]
fwrite(S, "results/two_variances/two_variances_by_setting.tsv", sep = "\t")
R <- D[rho <= 0.3, .(datasets = .N, mean_fdp = mean(fdp), mean_fdp_ci = ci(fdp), sensitivity = mean(sens), sensitivity_ci = ci(sens), pooled_fdp = sum(false) / max(sum(calls), 1),
                     no_call = mean(calls == 0), null_p001_ratio = mean(null_p001) / 0.001), by = .(n_rep, method, level)]
fwrite(R, "results/two_variances/two_variances_real_range.tsv", sep = "\t")
M <- R[, { o <- order(mean_fdp); x <- mean_fdp[o]; y <- sensitivity[o]
  .(sensitivity_at_fdp_005 = if (min(x) <= 0.05 && max(x) >= 0.05) approx(x, y, 0.05, ties = mean)$y else NA_real_, lowest_mean_fdp = min(x), highest_mean_fdp = max(x)) }, by = .(n_rep, method)]
fwrite(M, "results/two_variances/two_variances_matched.tsv", sep = "\t")
options(width = 220); print(R[level == 0.05][order(n_rep, method)]); print(M[order(n_rep, method)])
print(S[level == 0.05 & n_rep == 3, .(rho, method, mean_fdp, sensitivity, null_p001_ratio)][order(rho, method)])
