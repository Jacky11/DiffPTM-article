# Review 29, design question: how many replicates does the per-site model need? The simulations of
# scripts/review29_levels_sims.R (variances that differ from site to site, 20 % missing PTM values, half missing at random)
# with 4, 6, 8 and 10 samples per condition, at the correlations of the real datasets (rho_bio 0, 0.1, 0.2, 0.3; 20 seeds:
# 320 datasets). Analyses: per-site, consensus and unpaired models (complete pairs). The adjusted p-value and the truth of
# every site are stored (results/review29/design_sims).
# Usage: Rscript scripts/review29_design_sims.R <DiffPTM package> <library> [cores] [reverse]
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
out <- "results/review29/design_sims"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
grid <- expand.grid(seed = 1:20, rho = c(0, 0.1, 0.2, 0.3), pi_mcar = 0.5, rate = 0.2, n_rep = c(4, 6, 8, 10), scenario = "hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
grid$id <- sprintf("%s_rep%d_rate%02d_mcar%03d_rho%02d_seed%02d", grid$scenario, grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
one <- function(g) {
  f <- file.path(out, paste0(g$id, ".rds")); if (file.exists(f)) return(NULL)
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(g$seed)
  sim <- simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed, sd_heterogeneity = 1)
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); truth <- truth[truth$analysis == "ptm_DPU", c("feature_id", "positive", "class")]
  ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  L <- function(...) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- list(per_site = function() L(blocking = "fixed"), consensus = function() L(blocking = "random"), unpaired = function() L(pair_by_sample = FALSE))
  m <- data.table::rbindlist(lapply(names(arms), function(a) { r <- tryCatch(arms[[a]](), error = function(e) { message(g$id, " ", a, ": ", conditionMessage(e)); NULL }); while (sink.number() > 0) sink()
    if (is.null(r) || !nrow(r)) return(NULL); r <- as.data.frame(r); r <- r[r$analysis == "ptm_DPU", ]
    data.table::data.table(method = a, feature_id = truth$feature_id, positive = truth$positive, class = truth$class,
                           pvalue = r$pvalue[match(truth$feature_id, r$feature_id)], adj_pvalue = r$adj_pvalue[match(truth$feature_id, r$feature_id)]) }), fill = TRUE)
  dg <- tryCatch(q(dpu_diagnostics(x)), error = function(e) NULL); pa <- if (!is.null(dg)) pairing_advice(x, dg) else NULL
  d <- if (is.null(pa)) NULL else data.table::data.table(r_median = pa$effective_correlation, residual_df = pa$residual_df, d0 = pa$prior_df_per_site, threshold = pa$pairing_threshold, var_ratio_median = exp(dg$log_var_ratio_median))
  saveRDS(list(setting = cbind(data.table::as.data.table(g), d), sites = m), f); NULL
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source("scripts/review19_prolfqua_functions.R"); NULL }, pkg, lib)
parallel::clusterExport(cl, "out", envir = environment())
parallel::clusterEvalQ(cl, { for (f in c("prolfqua_dea", "prophosqua_test_diff")) assign(f, get(f), globalenv()); NULL })
ord <- order(grid$seed, grid$n_rep, grid$rho); if (length(args) > 3 && args[4] == "reverse") ord <- rev(ord)   # a second process can start from the end
invisible(parallel::parLapplyLB(cl, split(grid[ord, ], seq_len(nrow(grid))), one, chunk.size = 1)); parallel::stopCluster(cl); cat("done\n")
