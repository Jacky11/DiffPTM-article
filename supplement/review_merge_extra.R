# Review 2: merge the additional MSstatsPTM datasets (seeds 4-10, 20 % missing; inst/benchmark/run_extra_seeds.R)
# into the main simulation tables, and summarise the robust vs non-robust msqrob2PTM comparison.
suppressPackageStartupMessages(library(data.table)); options(width = 200)
bench <- Sys.getenv("DIFFPTM_BENCH", "benchmark/results")
bk <- "results/sim2/before_extra_seeds"; dir.create(bk, showWarnings = FALSE)
for (nm in c("metrics", "by_class", "fdp_curve", "runtime")) {
  f <- file.path("results/sim2", paste0("sim2_", nm, ".tsv"))
  if (!file.exists(file.path(bk, basename(f)))) file.copy(f, file.path(bk, basename(f)))
}
ext <- list(metrics = fread(file.path(bench, "extra_metrics.tsv")), by_class = fread(file.path(bench, "extra_by_class.tsv")),
            fdp_curve = fread(file.path(bench, "extra_fdp.tsv")), runtime = fread(file.path(bench, "extra_runtime.tsv")))
# robust vs non-robust (part "robust": ids rep3_rate20_mcar050_rho05_seed01..10 with msqrob2ptm arms)
rob <- ext$metrics[method %in% c("msqrob2ptm", "msqrob2ptm_nonrobust") & analysis == "ptm_DPU" & fdr == 0.05]
rs <- rob[, .(n = .N, sensitivity = mean(sensitivity), fdp = mean(observed_fdr, na.rm = TRUE), fc_rmse = mean(fc_rmse), ci_coverage = mean(ci_coverage), calls = mean(n_called)), by = method]
w <- dcast(rob[, .(id, method, sensitivity, observed_fdr, n_called)], id ~ method, value.var = c("sensitivity", "observed_fdr", "n_called"))
cat("\n== msqrob2PTM robust vs ordinary least squares (10 datasets, 3 vs 3, rho 0.5, 20 % missing) ==\n"); print(rs)
cat("paired differences (robust - nonrobust): sensitivity", round(mean(w$sensitivity_msqrob2ptm - w$sensitivity_msqrob2ptm_nonrobust), 3),
    " FDP", round(mean(w$observed_fdr_msqrob2ptm - w$observed_fdr_msqrob2ptm_nonrobust, na.rm = TRUE), 3), "\n")
fwrite(rs, "results/review/robust_vs_nonrobust_summary.tsv", sep = "\t"); fwrite(rob, "results/review/robust_vs_nonrobust_per_dataset.tsv", sep = "\t")
# merge MSstatsPTM extra seeds
for (nm in names(ext)) {
  d <- ext[[nm]]; d <- d[!grepl("nonrobust", if ("arm" %in% names(d)) d$arm else d$method)]
  d <- d[if ("arm" %in% names(d)) grepl("^msstatsptm", arm) else method == "msstatsptm"]
  main <- fread(file.path(bk, paste0("sim2_", nm, ".tsv")))
  key <- intersect(names(main), names(d)); d <- d[, ..key]
  dup <- paste(d$id, if ("arm" %in% names(d)) d$arm else paste(d$method, d$imputation)) %in% paste(main$id, if ("arm" %in% names(main)) main$arm else paste(main$method, main$imputation))
  d <- d[!dup]
  out <- rbind(main, d, fill = TRUE)
  fwrite(out, file.path("results/sim2", paste0("sim2_", nm, ".tsv")), sep = "\t")
  cat(nm, ": added", nrow(d), "rows ->", nrow(out), "\n")
}
m <- fread("results/sim2/sim2_metrics.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" & rate == 0.2 & method %in% c("limma", "limma_unpaired", "msqrob2ptm", "msstatsptm")]
s <- m[, .(n = .N, sens = round(mean(sensitivity), 3), half = round(1.96 * sd(sensitivity) / sqrt(.N), 3), fdp = round(mean(observed_fdr, na.rm = TRUE), 3),
           fdp_half = round(1.96 * sd(observed_fdr, na.rm = TRUE) / sqrt(.N), 3), calls = as.numeric(median(n_called)), auc = round(mean(auc), 3)), by = .(method, n_rep, rho)][order(method, n_rep, rho)]
cat("\n== headline numbers after merge ==\n"); print(s); fwrite(s, "results/review/headline_numbers.tsv", sep = "\t")
bc <- fread("results/sim2/sim2_by_class.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" & n_rep == 3 & class == "compensated" & method %in% c("limma", "limma_unpaired", "msqrob2ptm", "msstatsptm", "no_correction")]
cat("\n== compensated sites called, 3 vs 3, all simulations ==\n"); print(bc[, .(n = .N, rate = round(mean(call_rate), 3)), by = method])
a <- fread("results/sim2/sim2_metrics.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none"]
cat("\n== all simulations mean FDP ==\n"); print(a[, .(n = .N, fdp = round(mean(observed_fdr, na.rm = TRUE), 3)), by = method])
