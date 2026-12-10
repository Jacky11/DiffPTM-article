# Review 17 (point 9): differences between model forms computed on the same simulated datasets (paired), with
# percentile bootstrap 95 % intervals over datasets, for the mean FDP and the sensitivity at nominal 5 % FDR.
# Main benchmark (540 datasets; the per-site and consensus models were refitted on exactly the same datasets, run_review4_sims.R
# part "grid"); 20 % missing PTM values (the setting of Table 3) and all settings.
suppressPackageStartupMessages(library(data.table)); set.seed(17)
a <- fread(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "review4/review4_grid_metrics.tsv"))[analysis == "ptm_DPU" & fdr == 0.05]
a[, id := sub("^grid_", "", id)]; a[method == "consensus_complete", method := "consensus"]
b <- fread("results/sim2/sim2_metrics.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" & method %in% c("msqrob2ptm", "limma_unpaired", "msstatsptm")]
b[method == "limma_unpaired", method := "unpaired"]; b[method == "msqrob2ptm", method := "msqrob2PTM"]; b[method == "msstatsptm", method := "MSstatsPTM"]
cols <- c("id", "n_rep", "rate", "rho", "method", "observed_fdr", "sensitivity")
d <- rbind(a[, ..cols], b[, ..cols]); d[is.na(observed_fdr), observed_fdr := 0]
w <- dcast(d, id + n_rep + rate + rho ~ method, value.var = c("observed_fdr", "sensitivity"))
pairs <- list(c("msqrob2PTM", "per_site"), c("consensus", "per_site"), c("unpaired", "per_site"), c("MSstatsPTM", "per_site"), c("msqrob2PTM", "consensus"))
boot <- function(v) { v <- v[!is.na(v)]; m <- replicate(4000, mean(sample(v, replace = TRUE))); c(mean = mean(v), lo = unname(quantile(m, 0.025)), hi = unname(quantile(m, 0.975)), n = length(v)) }
res <- rbindlist(lapply(list(`20 % missing` = w[rate == 0.2], `all settings` = w), function(ww) rbindlist(lapply(pairs, function(p) {
  rbindlist(lapply(c("observed_fdr", "sensitivity"), function(mt) {
    v <- ww[[paste0(mt, "_", p[1])]] - ww[[paste0(mt, "_", p[2])]]
    r <- boot(v); data.table(comparison = paste(p[1], "minus", p[2]), metric = ifelse(mt == "observed_fdr", "mean FDP", "sensitivity"),
                             difference = r[["mean"]], ci_lo = r[["lo"]], ci_hi = r[["hi"]], datasets = r[["n"]],
                             datasets_where_first_higher = mean(v > 0, na.rm = TRUE))
  })) }))), idcol = "settings")
# per number of samples, 20 % missing
res_rep <- rbindlist(lapply(c(3, 5), function(n) rbindlist(lapply(pairs[1:3], function(p) {
  ww <- w[rate == 0.2 & n_rep == n]; v <- ww[[paste0("observed_fdr_", p[1])]] - ww[[paste0("observed_fdr_", p[2])]]
  r <- boot(v); data.table(n_rep = n, comparison = paste(p[1], "minus", p[2]), metric = "mean FDP", difference = r[["mean"]], ci_lo = r[["lo"]], ci_hi = r[["hi"]], datasets = r[["n"]]) }))))
fwrite(res, "results/review17/paired_differences.tsv", sep = "\t"); fwrite(res_rep, "results/review17/paired_differences_by_n.tsv", sep = "\t")
print(res[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 4) else v)]); print(res_rep[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 4) else v)])
