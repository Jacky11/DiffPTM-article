# Unit protein coefficient with 20 datasets per point (Fig. 3D-E; Supplementary Note 9; Table S8, sheets beta20_*).
# Same simulated datasets and models as part A of inst/benchmark/run_sensitivity.R (seeds 1-5 are the datasets of
# the first run), extended to seeds 1-20: sites follow their protein with coefficient beta; rho_bio 0.5; 20 % missing
# PTM values, half at random; 3 and 5 samples. Forms: per-site model, consensus model on complete pairs, unpaired
# model, msqrob2PTM on site summaries. Reported: FDP at nominal 5 %, sensitivity, fraction of protein-driven sites called.
args <- commandArgs(TRUE); pkg <- if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM")
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
one <- function(beta, n_rep, seed) {
  set.seed(seed)
  sim <- simulate_ptm_features(n_rep = n_rep, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed, beta = beta)
  x0 <- filter_min_observed(sim_to_experiment(sim, condition_filter = TRUE), min_n = 2)
  truth <- truth_table(x0); ctr <- make_contrasts(x0); x <- match_ptm_to_protein(x0, "id")
  res <- list(); add <- function(label, r) { r$method <- label; res[[label]] <<- r[r$analysis == "ptm_DPU", ] }
  add("per-site model", q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "fixed")))
  add("consensus model", q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random")))
  add("unpaired model", q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", pair_by_sample = FALSE)))
  add("msqrob2PTM", q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")))
  res <- do.call(rbind, res)
  ev <- as.data.table(evaluate_against_truth(res, truth, 0.05))[analysis == "ptm_DPU", .(method, n_called, fdp = ifelse(is.na(observed_fdr), 0, observed_fdr), sensitivity)]
  bc <- as.data.table(evaluate_by_class(res, truth, 0.05))[analysis == "ptm_DPU" & class == "protein_driven", .(method, protein_driven_called = call_rate)]
  cbind(beta = beta, n_rep = n_rep, seed = seed, merge(ev, bc, by = "method"))
}
g <- CJ(beta = c(0.6, 0.8, 1, 1.2, 1.5), n_rep = c(3, 5), seed = 1:20)
R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$beta[i], g$n_rep[i], g$seed[i]), mc.cores = 2))
dir.create("results/protein_coefficient_sims", showWarnings = FALSE); fwrite(R, "results/protein_coefficient_sims/beta_per_dataset.tsv", sep = "\t")
S <- R[, .(datasets = .N, mean_fdp = round(mean(fdp), 3), fdp_ci = round(1.96 * sd(fdp) / sqrt(.N), 3), sensitivity = round(mean(sensitivity), 3),
           protein_driven_called = round(mean(protein_driven_called), 3)), by = .(method, n_rep, beta)]
fwrite(S, "results/protein_coefficient_sims/beta_summary.tsv", sep = "\t"); print(dcast(S, method + n_rep ~ beta, value.var = "mean_fdp"))
