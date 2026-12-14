# Two further simulation sets.
#  part "spread" : within-sample correlation drawn for each site, rho_bio ~ N(m, 0.4) truncated to [-0.9, 0.9], m = 0 or 0.2,
#                  so that the effective correlation is spread over sites around a low median, as in the real datasets.
#                  Variance structures: "hetero" (variances different from site to site, sd_heterogeneity = 1, as in Figure 4
#                  bottom) and "site_var_hetero" (site variance about 6 times the protein's, site_sd_factor = 2.5, and
#                  sd_heterogeneity = 0.5).
#  part "small"  : smaller and fewer true changes: |log2 FC| ~ U(0.25, 1) instead of U(0.5, 2), and half the shares of changed
#                  sites (5 % protein-driven, 5 % usage-driven, 2.5 % compensated); rho_bio = 0.2; the same two structures.
#  Both: 3, 4 and 5 samples per condition, 20 % missing PTM values (10 % protein), MCAR share 0.5, 10 seeds per setting.
#  Analyses: per-site, consensus and unpaired (complete pairs) single models, msqrob2PTM. Usage called at a nominal 5 % FDR.
#  Besides sensitivity and FDP: share of the true usage changes tested by each analysis and sensitivity among them, and the
#  median and quartiles of the per-site effective correlation of the simulated data.
# Usage: Rscript run_spread_small_sims.R <DiffPTM source folder> <library> <part> [cores]
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; part <- args[3]; cores <- if (length(args) > 3) as.integer(args[4]) else 2
out <- file.path("results", "spread_small_changes", part); dir.create(out, recursive = TRUE, showWarnings = FALSE)
grid <- switch(part,
  spread = expand.grid(seed = 1:10, m = c(0, 0.2), structure = c("hetero", "site_var_hetero"), n_rep = 3:5, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
  small  = expand.grid(seed = 1:10, m = 0.2, structure = c("hetero", "site_var_hetero"), n_rep = 3:5, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
grid$id <- sprintf("%s_%s_m%02d_rep%d_seed%02d", part, grid$structure, round(10 * grid$m), grid$n_rep, grid$seed)
one <- function(g) {
  f <- file.path(out, paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  opt <- switch(g$structure, hetero = list(sd_heterogeneity = 1), site_var_hetero = list(site_sd_factor = 2.5, sd_heterogeneity = 0.5))
  n_sites <- 1500
  rho <- if (part == "spread") { set.seed(1000 + g$seed); pmin(pmax(rnorm(n_sites, g$m, 0.4), -0.9), 0.9) } else g$m
  extra <- if (part == "small") list(effect = c(0.25, 1), frac = c(protein_driven = 0.05, usage_driven = 0.05, compensated = 0.025)) else list()
  sim <- do.call(simulate_ptm_features, c(list(n_sites = n_sites, n_rep = g$n_rep, rho = rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = g$seed), opt, extra))
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  tu <- truth[truth$analysis == "ptm_DPU" & truth$positive == 1, "feature_id"]
  L <- function(...) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- list(per_site = function() L(blocking = "fixed"), consensus = function() L(blocking = "random"), unpaired = function() L(pair_by_sample = FALSE),
               msqrob2PTM = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")))
  m <- data.table::rbindlist(lapply(names(arms), function(a) { t0 <- Sys.time(); r <- tryCatch(arms[[a]](), error = function(e) NULL); while (sink.number() > 0) sink()
    if (is.null(r) || !nrow(r)) return(NULL); r <- as.data.frame(r); r$method <- a; r <- r[r$analysis == "ptm_DPU", ]
    e <- data.table::as.data.table(evaluate_against_truth(r, truth, 0.05))
    tested <- r$feature_id[is.finite(r$pvalue)]; tp <- sum(r$feature_id %in% tu & is.finite(r$adj_pvalue) & r$adj_pvalue < 0.05)
    cbind(e, true_changes = length(tu), true_tested = sum(tu %in% tested), sens_tested = tp / max(1, sum(tu %in% tested)), seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }), fill = TRUE)
  sp <- q(site_protein_correlation(x)); dg <- tryCatch(q(dpu_diagnostics(x)), error = function(e) NULL); pa <- if (!is.null(dg)) pairing_advice(x, dg) else NULL
  d <- data.table::data.table(r_median = median(sp$effective_correlation), r_q25 = quantile(sp$effective_correlation, 0.25), r_q75 = quantile(sp$effective_correlation, 0.75),
                              r_below0 = mean(sp$effective_correlation < 0), threshold = if (is.null(pa)) NA_real_ else pa$pairing_threshold,
                              d0 = if (is.null(pa)) NA_real_ else pa$prior_df_per_site)
  res <- cbind(data.table::as.data.table(g), d, m); saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressPackageStartupMessages(library(data.table)); data.table::setDTthreads(1)
  for (f in list.files(file.path(d, "R"), full.names = TRUE)) source(f, local = globalenv()); NULL }, pkg, lib)
parallel::clusterExport(cl, c("out", "part"), envir = environment())
R <- data.table::rbindlist(parallel::parLapplyLB(cl, split(grid, seq_len(nrow(grid))), one), fill = TRUE); parallel::stopCluster(cl)
data.table::fwrite(R, file.path("results", "spread_small_changes", paste0(part, "_per_dataset.tsv")), sep = "\t")
