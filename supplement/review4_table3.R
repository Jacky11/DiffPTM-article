# Review 4: every number of Table 3 (benchmark summary), from the result tables, written to results/review/table3_numbers.tsv.
# Run from the draft folder: Rscript scripts/review4_table3.R
suppressPackageStartupMessages(library(data.table)); options(width = 220)
meth <- c(limma_fixed = "Per-site paired single model (default)", limma = "Consensus single model", limma_unpaired = "Unpaired single model",
          msstatsptm = "MSstatsPTM (harmonised)", msqrob2ptm = "msqrob2PTM (harmonised)")
ci <- function(v) 1.96 * sd(v) / sqrt(length(v))
# review 5: percentile bootstrap interval of the mean over datasets (non-parametric; fixed seed)
bci <- function(v, B = 4000) { set.seed(1); unname(quantile(replicate(B, mean(sample(v, replace = TRUE))), c(0.025, 0.975))) }
fb <- function(v, f) { b <- bci(v); sprintf("[%s, %s]", f(b[1]), f(b[2])) }
f3 <- function(v) sprintf("%.3f", v); f2 <- function(v) sprintf("%.2f", v)
m <- fread("results/sim2/sim2_metrics.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" & method %in% names(meth)]
m[, zero := n_called == 0]; m[is.na(observed_fdr), observed_fdr := 0]
h <- m[n_rep == 3 & rate == 0.2]
rows <- list(); add <- function(item, k, value) rows[[length(rows) + 1]] <<- data.table(item = item, method = k, value = value)
for (k in names(meth)) {
  hk <- h[method == k]
  add("datasets per entry (3 vs 3, 20 % missing)", k, as.character(nrow(hk[rho == 0])))
  add("sites tested per dataset, median (of 1,500)", k, format(round(median(hk$n_tested)), big.mark = ","))
  for (r in c(0, 0.5, 0.9)) {
    v <- hk[rho == r]
    add(sprintf("sensitivity, rho_bio = %g", r), k, sprintf("%s (±%s)", f2(mean(v$sensitivity)), f2(ci(v$sensitivity))))
    add(sprintf("mean FDP, rho_bio = %g", r), k, sprintf("%s (±%s)", f3(mean(v$observed_fdr)), f3(ci(v$observed_fdr))))
    add(sprintf("mean FDP, rho_bio = %g, bootstrap 95%% interval", r), k, sprintf("%s %s", f3(mean(v$observed_fdr)), fb(v$observed_fdr, f3)))
    add(sprintf("sensitivity, rho_bio = %g, bootstrap 95%% interval", r), k, sprintf("%s %s", f2(mean(v$sensitivity)), fb(v$sensitivity, f2)))
    add(sprintf("mean FDP given >= 1 call, rho_bio = %g", r), k, f3(mean(v$observed_fdr[!v$zero])))
  }
  v <- hk[rho == 0]
  add("median FDP (10th-90th percentiles), rho_bio = 0", k, sprintf("%s (%s-%s)", f3(median(v$observed_fdr)), f2(quantile(v$observed_fdr, 0.1)), f2(quantile(v$observed_fdr, 0.9))))
  add("median calls per dataset, rho_bio = 0", k, as.character(round(median(v$n_called))))
  add("datasets with no call: entry; all datasets", k, sprintf("%d of %d; %d of %d", sum(hk$zero), nrow(hk), sum(m[method == k]$zero), nrow(m[method == k])))
  add("mean FDP, all simulations (datasets)", k, sprintf("%s (%d)", f3(mean(m[method == k]$observed_fdr)), nrow(m[method == k])))
  w <- m[method == k, .(f = mean(observed_fdr)), by = .(n_rep, rate, pi_mcar, rho)]
  w <- m[method == k, .(f = mean(observed_fdr), n = .N, calls = paste(n_called, collapse = ",")), by = .(n_rep, rate, pi_mcar, rho)]
  add("highest mean FDP over the 54 grid combinations", k, f3(max(w$f)))
  wm <- w[which.max(f)]
  add("highest mean FDP: setting, datasets, calls per dataset", k, sprintf("%d vs %d, %g %% missing, MCAR %g, rho %g; %d datasets; calls %s", wm$n_rep, wm$n_rep, 100 * wm$rate, wm$pi_mcar, wm$rho, wm$n, wm$calls))
}
rvp <- fread("results/review/realistic_variance_pooled.tsv")
rk <- c(limma_fixed = "per_site", limma = "consensus_complete", limma_unpaired = "unpaired", msstatsptm = "msstatsptm", msqrob2ptm = "msqrob2ptm")
for (k in names(meth)) for (sc in c("hetero", "site_var", "site_var_hetero")) { v <- rvp[method == rk[[k]] & scenario == sc]
  add(sprintf("realistic variances, %s: mean FDP [bootstrap 95%%] (datasets)", sc), k, if (nrow(v)) sprintf("%s [%s, %s] (%d)", f3(v$mean_fdp), f3(v$fdp_lo), f3(v$fdp_hi), v$datasets) else "-")
  add(sprintf("realistic variances, %s: sensitivity [bootstrap 95%%]", sc), k, if (nrow(v)) sprintf("%s [%s, %s]", f2(v$sensitivity), f2(v$sens_lo), f2(v$sens_hi)) else "-") }
b <- fread("results/sim2/sim2_by_class.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" & n_rep == 3 & class == "compensated" & method %in% names(meth)]
for (k in names(meth)) add("compensated sites detected, 3 vs 3 (all simulations)", k, f2(mean(b[method == k]$call_rate)))
s <- fread("results/spikein.tsv")[fdr == 0.05 & method %in% names(meth)]
for (k in names(meth)) { v <- s[method == k]; add("spike-in: heavy-site sensitivity / ROC AUC / background call rate", k,
  sprintf("%.3f / %.2f / %.1f %%", v$sensitivity, v$auc, 100 * v$background_rate)) }
cu <- fread("results/review/common_universe_calls.tsv")[dataset == "Atg16l1" & method %in% names(meth)]
for (k in names(meth)) {
  e <- cu[method == k & contrast == "KO_vs_WT_Early"]; l <- cu[method == k & contrast == "KO_vs_WT_Late"]
  add("Atg16l1 cKO vs WT early / late: common universe (8,261 sites, BH recomputed)", k, sprintf("%s / %s", format(e$called_common_recomputedBH, big.mark = ","), format(l$called_common_recomputedBH, big.mark = ",")))
  add("Atg16l1 cKO vs WT early / late: native universe (sites tested early / late)", k, sprintf("%s / %s (%s / %s)", format(e$called_native, big.mark = ","), format(l$called_native, big.mark = ","),
      format(e$tested_native, big.mark = ","), format(l$tested_native, big.mark = ",")))
}
rt <- fread("results/review/runtime_table.tsv")
for (k in names(meth)) for (d in c("Atg16l1", "Spike-in")) { v <- rt[dataset == d & strategy == meth[[k]]]
  add(sprintf("runtime, %s", d), k, if (nrow(v)) { x <- v$seconds; if (x >= 120) sprintf("%.1f min", x / 60) else sprintf("%.0f s", x) } else "n.a.") }
out <- dcast(rbindlist(rows), item ~ method, value.var = "value")[, c("item", names(meth)), with = FALSE]
setnames(out, names(meth), unname(meth)); out <- out[match(unique(rbindlist(rows)$item), item)]
fwrite(out, "results/review/table3_numbers.tsv", sep = "\t"); print(out)
