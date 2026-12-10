# Review 18 (point 1 and question 3): does the comparison between the per-site and the consensus model change when the
# site's residual variance exceeds the protein's by less than in the real datasets (variance ratios 1, 1.5, 2, 3 instead
# of about 6), with or without heterogeneity over sites, and where do the thresholds of dpu_diagnostics() (median log
# variance ratio <= log 3, spread of the log SD ratio <= 0.3) fall relative to the mean FDP of the consensus model?
# Main-benchmark simulator (20 % missing PTM values, MCAR share 0.5), 2 and 3 samples per condition, rho_bio 0, 0.5, 0.9.
# Usage: Rscript scripts/review18_variance_ratio.R <DiffPTM package> [cores] [seeds]
args <- commandArgs(TRUE); pkg <- args[1]; cores <- if (length(args) > 1) as.integer(args[2]) else 2
seeds <- if (length(args) > 2) seq_len(as.integer(args[3])) else 1:8
suppressPackageStartupMessages(library(data.table))
out <- "results/review18"; dir.create(file.path(out, "rds"), recursive = TRUE, showWarnings = FALSE)
grid <- expand.grid(seed = seeds, ratio = c(1, 1.5, 2, 3), hetero = c(0, 0.5), rho = c(0, 0.5, 0.9), n_rep = c(2, 3), KEEP.OUT.ATTRS = FALSE)
grid$id <- with(grid, sprintf("ratio%03d_het%02d_rho%02d_rep%d_seed%02d", round(100 * ratio), round(10 * hetero), round(10 * rho), n_rep, seed))
one <- function(g) {
  f <- file.path(out, "rds", paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  sim <- q(simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = 1800 + g$seed,
                                 site_sd_factor = sqrt(g$ratio), sd_heterogeneity = g$hetero))
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0)
  x <- q(match_ptm_to_protein(x0, "id"))
  xc <- x; na <- is.na(x$ptm$intensity) | is.na(x$ptm$protein_intensity); xc$ptm$intensity[na] <- NA; xc$ptm$protein_intensity[na] <- NA
  L <- function(xx, ...) q(method_limma(xx, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- list(per_site = function() L(x, blocking = "fixed"), consensus = function() L(xc, blocking = "random"))
  m <- rbindlist(lapply(names(arms), function(a) { r <- tryCatch(arms[[a]](), error = function(e) NULL); if (is.null(r) || !nrow(r)) return(NULL)
    r$method <- a; as.data.table(evaluate_against_truth(r, truth, 0.05)) }), fill = TRUE)
  dg <- tryCatch(q(dpu_diagnostics(x, min_pairs = 2 * g$n_rep)), error = function(e) NULL)
  d <- data.table(log_var_ratio_median = if (!is.null(dg)) dg$log_var_ratio_median[1] else NA_real_,
                  log_sd_ratio_sd = if (!is.null(dg)) dg$log_sd_ratio_sd[1] else NA_real_,
                  recommended = if (!is.null(dg)) as.character(dg$recommended[1]) else NA_character_)
  res <- cbind(as.data.table(g), m, d); saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d) { suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1); NULL }, pkg)
parallel::clusterExport(cl, c("out"), envir = environment()); parallel::clusterEvalQ(cl, library(data.table))
R <- rbindlist(parallel::parLapplyLB(cl, split(grid, seq_len(nrow(grid))), one), fill = TRUE); parallel::stopCluster(cl)
fwrite(R, file.path(out, "variance_ratio_per_dataset.tsv"), sep = "\t")
S <- R[, .(datasets = .N, mean_fdp = mean(observed_fdr, na.rm = TRUE), fdp_ci = 1.96 * sd(observed_fdr, na.rm = TRUE) / sqrt(.N),
           sensitivity = mean(sensitivity, na.rm = TRUE), log_var_ratio_median = median(log_var_ratio_median, na.rm = TRUE),
           log_sd_ratio_sd = median(log_sd_ratio_sd, na.rm = TRUE), share_consensus_recommended = mean(recommended == "random", na.rm = TRUE)),
       by = .(n_rep, ratio, hetero, method)]
setorder(S, n_rep, hetero, ratio, method); fwrite(S, file.path(out, "variance_ratio_summary.tsv"), sep = "\t")
print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
