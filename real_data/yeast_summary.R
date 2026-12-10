# Yeast data: summaries of the hold-out splits and of the comparisons without expected change (sheets yeast_per_split,
# yeast_holdout_summary and yeast_null_summary of Table S5; Figure 5C-D).
# Reads every results/yeast/yeast_per_split_<tag>.tsv written by scripts/yeast_holdout.R (a split and analysis present in
# several files is taken once) and writes results/yeast/yeast_per_split.tsv, yeast_holdout_summary.tsv, yeast_null_summary.tsv.
#   sign_concordance             calls whose held-out estimate has the sign of the call / calls with a held-out estimate,
#                                pooled over the splits; 95 % interval by resampling the splits (2,000 draws)
#   concordance_all_tested_sites the same agreement over every tested site (the background)
#   confirmed_excess             (2 x sign_concordance - 1) x mean number of calls: calls confirmed beyond chance
#   null_calibrated_fdp          mean calls of the comparisons without change / mean calls of the hold-out comparison (at most 1)
# Usage, from the folder that contains results/yeast: Rscript scripts/yeast_summary.R
suppressPackageStartupMessages(library(data.table)); out <- "results/yeast"
files <- setdiff(list.files(out, pattern = "^yeast_per_split_.*[.]tsv$", full.names = TRUE), file.path(out, "yeast_per_split_test.tsv"))
P <- unique(rbindlist(lapply(files, fread, na.strings = ""), fill = TRUE), by = c("id", "method")); fwrite(P, file.path(out, "yeast_per_split.tsv"), sep = "\t")
N <- P[kind == "null", .(splits = .N, sites_tested = mean(tested), calls_mean = mean(calls), calls_median = median(calls), calls_max = max(calls), splits_with_calls = sum(calls > 0),
                         share_p_below_05 = mean(p_below_05)), by = method]
set.seed(3)
H <- P[kind == "holdout", { b <- replicate(2000, { i <- sample.int(.N, replace = TRUE); sum(concordant[i]) / sum(evaluable[i]) })
  .(splits = .N, sites_tested = mean(tested), calls = mean(calls), calls_median = median(calls), calls_with_heldout_estimate = mean(evaluable), sign_concordance = sum(concordant) / sum(evaluable),
    concordance_lo = quantile(b, 0.025, na.rm = TRUE), concordance_hi = quantile(b, 0.975, na.rm = TRUE), concordance_all_tested_sites = sum(all_tested_concordant) / sum(all_tested_evaluable),
    median_abs_change_test = median(median_abs_test, na.rm = TRUE), median_abs_change_heldout = median(median_abs_heldout, na.rm = TRUE)) }, by = .(method, strain)]
H[, confirmed_excess := (2 * sign_concordance - 1) * calls]
H <- merge(H, N[, .(method, null_calls_mean = calls_mean)], by = "method", all.x = TRUE); H[, null_calibrated_fdp := pmin(1, null_calls_mean / calls)]
setcolorder(H, c("method", "strain", "splits", "sites_tested", "calls", "calls_median", "calls_with_heldout_estimate", "sign_concordance", "concordance_lo", "concordance_hi",
                 "concordance_all_tested_sites", "confirmed_excess", "median_abs_change_test", "median_abs_change_heldout", "null_calls_mean", "null_calibrated_fdp"))
fwrite(H[order(strain, -calls)], file.path(out, "yeast_holdout_summary.tsv"), sep = "\t"); fwrite(N, file.path(out, "yeast_null_summary.tsv"), sep = "\t")
print(H[order(strain, -calls), .(method, strain, splits, calls = round(calls, 1), confirmed = round(sign_concordance, 3), lo = round(concordance_lo, 3), hi = round(concordance_hi, 3))]); print(N)
