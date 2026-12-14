# Summary of the correct-first analysis of prophosqua (scripts/prophosqua_correct_first.R): mean FDP and
# sensitivity at nominal 5 % FDR, paired differences from the per-site model on the same datasets (percentile bootstrap
# 95 % intervals over datasets), and the calls split by type of fit (observed values, refit at the limit of detection).
suppressPackageStartupMessages(library(data.table)); set.seed(26); out <- "results/prophosqua_correct_first"
N <- rbindlist(lapply(list.files(file.path(out, "rds"), full.names = TRUE), readRDS), fill = TRUE); N[is.na(observed_fdr), observed_fdr := 0]
fwrite(N, file.path(out, "prophosqua_cf_per_dataset.tsv"), sep = "\t")
half <- function(v) 1.96 * sd(v) / sqrt(length(v)); div <- function(a, b) ifelse(b > 0, a / b, 0)
ci <- function(v) { m <- replicate(2000, mean(sample(v, replace = TRUE))); sprintf("%.3f [%.3f, %.3f]", mean(v), quantile(m, 0.025), quantile(m, 0.975)) }
N[, `:=`(fdp_observed_fit = div(FP_observed_fit, n_called_observed_fit), fdp_lod_refit = div(FP_lod_refit, n_called_lod_refit))]
S <- function(d, by) d[, .(datasets = .N, mean_fdp = mean(observed_fdr), fdp_half_width = half(observed_fdr), sensitivity = mean(sensitivity), sens_half_width = half(sensitivity),
                           sites_tested = mean(n_tested), calls = mean(n_called), sites_refit_at_lod = mean(n_tested_lod_refit), calls_on_lod_refit = mean(n_called_lod_refit),
                           false_calls_on_lod_refit = mean(FP_lod_refit), false_calls_on_observed_fit = mean(FP_observed_fit),
                           pooled_fdp_observed_fit = sum(FP_observed_fit) / sum(n_called_observed_fit), pooled_fdp_lod_refit = sum(FP_lod_refit) / max(1, sum(n_called_lod_refit)),
                           mean_fdp_observed_fit = mean(fdp_observed_fit)), by = by]
T1 <- rbind(cbind(set = "all", S(N, c("scenario", "method"))), cbind(set = "by samples", S(N, c("scenario", "n_rep", "method"))), cbind(set = "by MCAR share", S(N, c("scenario", "pi_mcar", "method"))),
            cbind(set = "by correlation, 3 samples", S(N[n_rep == 3], c("scenario", "rho", "method"))), fill = TRUE)
fwrite(T1, file.path(out, "prophosqua_cf_summary.tsv"), sep = "\t")
W <- dcast(N, id + scenario ~ method, value.var = c("observed_fdr", "sensitivity", "fdp_observed_fit"))
D <- rbindlist(lapply(setdiff(unique(N$method), "per_site"), function(m) W[, .(comparison = paste(m, "minus per_site"), datasets = .N,
  fdp_difference = ci(get(paste0("observed_fdr_", m)) - observed_fdr_per_site), sens_difference = ci(get(paste0("sensitivity_", m)) - sensitivity_per_site),
  fdp_difference_observed_fits_only = ci(get(paste0("fdp_observed_fit_", m)) - observed_fdr_per_site)), by = scenario]))
fwrite(D, file.path(out, "prophosqua_cf_paired_differences.tsv"), sep = "\t")
pr <- function(d) print(d[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], nrows = 200)
options(width = 250); pr(T1); print(D)
