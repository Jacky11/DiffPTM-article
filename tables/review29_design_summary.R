# Review 29, design question: sensitivity and mean false discovery proportion (FDP) of the per-site, consensus and unpaired
# models as a function of the number of samples per condition (3 to 10), in the simulations with variances that differ from
# site to site, at the correlations of the real datasets (rho_bio 0 to 0.3; 20 datasets per correlation and sample size).
# 3 and 5 samples: scripts/review29_levels_sims.R; 4, 6, 8 and 10: scripts/review29_design_sims.R.
# Outputs: results/review29/design_by_setting.tsv, design_real_range.tsv, manuscript/review29_design_table.md
# Run from the draft folder: Rscript scripts/review29_design_summary.R
suppressPackageStartupMessages(library(data.table)); options(width = 220); out <- "results/review29"
lev <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30)
rd <- function(dir) rbindlist(lapply(list.files(file.path(out, dir), full.names = TRUE), function(f) { z <- readRDS(f); s <- z$sites[method %in% c("per_site", "consensus", "unpaired")]; g <- z$setting
  if (g$rho > 0.3) return(NULL)
  r <- s[, { ap <- adj_pvalue; pos <- positive == 1; rbindlist(lapply(lev, function(a) { cl <- !is.na(ap) & ap < a; data.table(level = a, n_called = sum(cl), TP = sum(cl & pos), FP = sum(cl & !pos), n_true = sum(pos)) })) }, by = method]
  cbind(g[, .(seed, rho, n_rep, r_median, d0, threshold)], r) }))
P <- rbind(rd("levels_sims"), rd("design_sims")); P[, `:=`(sensitivity = TP / n_true, fdp = fifelse(n_called > 0, FP / n_called, 0))]
S <- function(d, by) d[, .(datasets = .N, sensitivity = mean(sensitivity), mean_fdp = mean(fdp), share_fdp_above_10 = mean(fdp > 0.10), calls = mean(n_called), r = mean(r_median), d0 = median(d0), threshold = mean(threshold)), by = by]
B <- S(P, c("n_rep", "rho", "method", "level")); R <- S(P, c("n_rep", "method", "level")); fwrite(B, file.path(out, "design_by_setting.tsv"), sep = "\t"); fwrite(R, file.path(out, "design_real_range.tsv"), sep = "\t")
ip <- function(x, y, x0) if (min(x) > x0 || max(x) < x0) NA_real_ else approx(x, y, x0, ties = "ordered")$y
M <- R[order(level), { ok <- calls >= 1; .(level_for_fdp_05 = ip(mean_fdp[ok], level[ok], 0.05), sens_at_fdp_05 = ip(mean_fdp[ok], sensitivity[ok], 0.05), sens_nominal_05 = sensitivity[level == 0.05], fdp_nominal_05 = mean_fdp[level == 0.05], above10_nominal_05 = share_fdp_above_10[level == 0.05], threshold = threshold[1], d0 = d0[1]) }, by = .(n_rep, method)]
fwrite(M, file.path(out, "design_matched.tsv"), sep = "\t")
print(dcast(R[level == 0.05], n_rep ~ method, value.var = "datasets")); cat("\nnominal 5 %: sensitivity, mean FDP\n")
w <- dcast(M, n_rep ~ method, value.var = c("sens_nominal_05", "fdp_nominal_05", "sens_at_fdp_05", "level_for_fdp_05")); w <- merge(w, unique(M[, .(n_rep, threshold = round(threshold, 2))]), by = "n_rep")
print(w[, lapply(.SD, function(z) round(z, 3))])
cat("\nper-site relative to unpaired: at the nominal 5 %, and at an observed mean FDP of 5 %\n"); print(w[, .(n_rep, nominal = round(sens_nominal_05_per_site / sens_nominal_05_unpaired, 2), same_error = round(sens_at_fdp_05_per_site / sens_at_fdp_05_unpaired, 2))])
cat("\nby correlation, nominal 5 %: per-site / unpaired sensitivity (per-site FDP, unpaired FDP)\n")
x <- dcast(B[level == 0.05 & method %in% c("per_site", "unpaired")], n_rep + rho ~ method, value.var = c("sensitivity", "mean_fdp")); print(x[, .(n_rep, rho, per_site = round(sensitivity_per_site, 2), unpaired = round(sensitivity_unpaired, 2), ratio = round(sensitivity_per_site / sensitivity_unpaired, 2), fdp_per_site = round(mean_fdp_per_site, 3), fdp_unpaired = round(mean_fdp_unpaired, 3))])
f2 <- function(z) sprintf("%.2f", z); f3 <- function(z) sprintf("%.3f", z)
t <- w[, .(`Samples per condition` = n_rep, `Threshold $r^{*}$` = f2(threshold), `Per-site: sensitivity / mean FDP` = paste(f2(sens_nominal_05_per_site), f3(fdp_nominal_05_per_site), sep = " / "), `Unpaired: sensitivity / mean FDP` = paste(f2(sens_nominal_05_unpaired), f3(fdp_nominal_05_unpaired), sep = " / "),
           `Consensus: sensitivity / mean FDP` = paste(f2(sens_nominal_05_consensus), f3(fdp_nominal_05_consensus), sep = " / "), `Per-site / unpaired, nominal 5 %` = f2(sens_nominal_05_per_site / sens_nominal_05_unpaired),
           `Per-site / unpaired, observed FDP 5 %` = f2(sens_at_fdp_05_per_site / sens_at_fdp_05_unpaired))]
writeLines(c(paste0("| ", paste(names(t), collapse = " | "), " |"), paste0("|", paste(rep("----------", ncol(t)), collapse = "|"), "|"), apply(t, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))), "manuscript/review29_design_table.md")
