# Is the excess of the unpaired model due to the absence of pairing or to the pooling of one variance?
# On the simulations whose variances differ from site to site (scenario "hetero" of run_low_correlation.R and
# run_fdr_levels.R, same settings and seeds: 20 % missing PTM values, half at random), four analyses of the same complete
# pairs and the same estimate: the per-site model (paired), the unpaired model of the article (one pooled variance,
# 2 nu degrees of freedom), and an unpaired test with two separately moderated variances (two_variance_functions.R) with
# Welch-Satterthwaite or minimum degrees of freedom. Seeds 1 to 20 are the datasets of run_fdr_levels.R; 21 to 40 are new.
# Usage, from the folder that contains scripts/: Rscript scripts/run_two_variance_sims.R <DiffPTM package> <library> [cores]
# Results: results/two_variances/sims/<dataset>.rds (adjusted p-values and truth of every site; an interrupted run resumes).
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
out <- "results/two_variances/sims"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
grid <- expand.grid(seed = 1:40, rho = c(0, 0.1, 0.2, 0.3, 0.5), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 4, 5), scenario = "hetero",
                    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
grid$id <- sprintf("%s_rep%d_rate%02d_mcar%03d_rho%02d_seed%02d", grid$scenario, grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
one <- function(g) {
  f <- file.path(out, paste0(g$id, ".rds")); if (file.exists(f)) return(NULL)
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(g$seed)
  sim <- simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed, sd_heterogeneity = 1)
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); truth <- truth[truth$analysis == "ptm_DPU", c("feature_id", "positive", "class")]
  ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  L <- function(...) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- list(per_site = function() L(blocking = "fixed"), unpaired = function() L(pair_by_sample = FALSE),
               two_variances_welch = function() two_variance_unpaired(x, ctr, "welch"), two_variances_min = function() two_variance_unpaired(x, ctr, "min"))
  m <- data.table::rbindlist(lapply(names(arms), function(a) { r <- tryCatch(arms[[a]](), error = function(e) NULL); if (is.null(r) || !nrow(r)) return(NULL)
    r <- as.data.frame(r); r <- r[r$analysis == "ptm_DPU", ]
    data.table::data.table(method = a, feature_id = truth$feature_id, positive = truth$positive, class = truth$class,
                           pvalue = r$pvalue[match(truth$feature_id, r$feature_id)], adj_pvalue = r$adj_pvalue[match(truth$feature_id, r$feature_id)]) }))
  dg <- tryCatch(q(dpu_diagnostics(x)), error = function(e) NULL); pa <- if (!is.null(dg)) pairing_advice(x, dg) else NULL
  d <- if (is.null(pa)) NULL else data.table::data.table(r_median = pa$effective_correlation, threshold = pa$pairing_threshold)
  saveRDS(list(setting = cbind(data.table::as.data.table(g), d), sites = m), f); NULL
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source("scripts/two_variance_functions.R"); NULL }, pkg, lib)
parallel::clusterExport(cl, "out", envir = environment())
ord <- order(grid$seed, grid$n_rep, grid$rho)
invisible(parallel::parLapplyLB(cl, split(grid[ord, ], seq_len(nrow(grid))), one, chunk.size = 1)); parallel::stopCluster(cl); cat("done\n")
