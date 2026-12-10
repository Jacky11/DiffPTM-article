# Review 16 (eleventh external review, point 7): what robust M-estimation, the empirical-Bayes prior and the
# eligibility rule each contribute to the difference between the per-site model and msqrob2PTM.
# Six arms on the same simulated datasets, changing one component at a time:
#   per_site          DiffPTM default (method_limma, fixed sample term; its own eligibility; least squares; robust prior)
#   diff_ls_robprior  limma on the within-sample differences, msqrob2PTM's eligibility (>= 2 complete pairs per group),
#                     least squares, robust empirical-Bayes prior                       [per_site vs this: eligibility]
#   diff_ls           same, standard empirical-Bayes prior                              [vs previous: robust prior]
#   msqrob2_ls        msqrob2PTM on the harmonised summaries, robust = FALSE            [vs diff_ls: msqrob2's own eligibility and prior]
#   msqrob2_M         msqrob2PTM, robust = TRUE (its default)                           [vs previous: M-estimation in msqrob2]
# Scenarios: main benchmark settings (rho_bio = 0, 0.5, 0.9) and outlying values (2 % and 5 % of site x sample values
# shifted by 1.5-3 log2 units, rho_bio = 0.5); 20 % missing PTM values, half at random; 3 and 5 samples per condition;
# 15 datasets per entry (seeds 101-115, not used elsewhere).
# Usage: Rscript scripts/review16_robust.R [package folder] [cores]
args <- commandArgs(TRUE); pkg <- if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM"); cores <- if (length(args) > 1) as.integer(args[2]) else 2
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
out <- "results/review16"; dir.create(file.path(out, "rds"), recursive = TRUE, showWarnings = FALSE)
q <- function(e) suppressWarnings(suppressMessages(e))

diff_limma <- function(x, ctr, fit_method = "ls", robust_prior = FALSE) {
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S), drop = FALSE]
  D <- S - P                                                    # NA unless both values are observed
  g <- factor(x$annotation$ptm$condition[match(colnames(S), x$annotation$ptm$sample)])
  ok <- Reduce(`&`, lapply(levels(g), function(l) rowSums(!is.na(D[, g == l, drop = FALSE])) >= 2))
  design <- stats::model.matrix(~ 0 + g); colnames(design) <- levels(g)
  res <- lapply(seq_len(nrow(ctr)), function(k) {
    cm <- limma::makeContrasts(contrasts = paste0(ctr$group1[k], " - ", ctr$group2[k]), levels = design)
    fit <- q(limma::lmFit(D[ok, , drop = FALSE], design, method = fit_method, maxit = 100))
    fit <- limma::eBayes(limma::contrasts.fit(fit, cm), robust = robust_prior)
    data.frame(feature_id = rownames(D)[ok], analysis = "ptm_DPU", contrast = ctr$name[k], log2FC = fit$coefficients[, 1],
               se = fit$stdev.unscaled[, 1] * sqrt(fit$s2.post), df = fit$df.total, statistic = fit$t[, 1], pvalue = fit$p.value[, 1],
               adj_pvalue = stats::p.adjust(fit$p.value[, 1], "BH"))
  })
  r <- do.call(rbind, res)
  miss <- setdiff(rownames(D), r$feature_id)                      # untested sites, kept with NA as in the other methods
  if (length(miss)) r <- rbind(r, data.frame(feature_id = miss, analysis = "ptm_DPU", contrast = ctr$name[1], log2FC = NA, se = NA, df = NA,
                                             statistic = NA, pvalue = NA, adj_pvalue = NA))
  r
}

grid <- rbind(CJ(scenario = "main", rho = c(0, 0.5, 0.9), n_rep = c(3, 5), seed = 101:115),
              CJ(scenario = c("outliers_2pc", "outliers_5pc"), rho = 0.5, n_rep = c(3, 5), seed = 101:115))
grid[, id := sprintf("%s_rho%02d_rep%d_seed%03d", scenario, round(10 * rho), n_rep, seed)]

one <- function(i) {
  g <- grid[i]; f <- file.path(out, "rds", paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  opt <- switch(g$scenario, outliers_2pc = list(outlier_frac = 0.02), outliers_5pc = list(outlier_frac = 0.05), list())
  sim <- q(do.call(simulate_ptm_features, c(list(n_rep = g$n_rep, rho = g$rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = g$seed), opt)))
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id"); ctr <- make_contrasts(x); truth <- truth_table(x)
  arms <- list(per_site = function() q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")),
               diff_ls_robprior = function() diff_limma(x, ctr, "ls", TRUE),
               diff_ls = function() diff_limma(x, ctr, "ls", FALSE),
               msqrob2_ls = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU", robust = FALSE)),
               msqrob2_M = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU", robust = TRUE)))
  res <- rbindlist(lapply(names(arms), function(a) { r <- tryCatch(arms[[a]](), error = function(e) NULL); if (is.null(r)) return(NULL)
    r <- as.data.table(r)[analysis == "ptm_DPU", .(feature_id, analysis, contrast, log2FC, se, pvalue, adj_pvalue)]; r[, method := a]; r }))
  ev <- as.data.table(evaluate_against_truth(as.data.frame(res), truth, 0.05))
  ev <- cbind(g, ev[, .(method, n_tested, n_called, fdp = fifelse(is.na(observed_fdr), 0, observed_fdr), sensitivity, auc)])
  ref <- res[method == "per_site", .(feature_id, ref = log2FC)]
  shift <- merge(res, ref, by = "feature_id")[is.finite(log2FC) & is.finite(ref), .(mean_abs_shift = mean(abs(log2FC - ref)), share_shifted = mean(abs(log2FC - ref) > 0.01)), by = method]
  ev <- merge(ev, shift, by = "method", all.x = TRUE)
  saveRDS(ev, f); ev
}
if (nzchar(Sys.getenv("TEST"))) grid <- grid[c(1, 61)]
R <- rbindlist(parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores, mc.preschedule = FALSE))
fwrite(R, file.path(out, "robust_decomposition_per_dataset.tsv"), sep = "\t")
lev <- c("per_site", "diff_ls_robprior", "diff_ls", "msqrob2_ls", "msqrob2_M")
S <- R[, .(datasets = .N, sites_tested = as.numeric(median(n_tested)), mean_fdp = mean(fdp), fdp_ci = 1.96 * sd(fdp) / sqrt(.N),
           sensitivity = mean(sensitivity), auc = mean(auc), mean_abs_shift = mean(mean_abs_shift), share_shifted = mean(share_shifted)),
       by = .(scenario, rho, n_rep, method)][order(scenario, rho, n_rep, match(method, lev))]
fwrite(S, file.path(out, "robust_decomposition_summary.tsv"), sep = "\t")
print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], nrows = 200)
