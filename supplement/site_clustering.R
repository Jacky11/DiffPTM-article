# Dependence between sites of the same protein. Per-site paired single model on datasets in which sites
# cluster on proteins (simulate_ptm_features(site_clustering = a)); 20 datasets per setting.
# Usage: Rscript scripts/site_clustering.R <DiffPTM folder>
args <- commandArgs(TRUE); pkg <- if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM")
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
one <- function(a, n_rep, seed) {
  sim <- q(simulate_ptm_features(n_rep = n_rep, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed, site_clustering = a))
  x0 <- sim_to_experiment(sim)
  per <- table(vapply(strsplit(x0$ptm$meta$protein_ids, ";"), `[`, "", 1))
  x <- match_ptm_to_protein(filter_min_observed(x0, min_n = 2), "id")
  r <- q(method_limma(x, make_contrasts(x), analyses = "ptm_DPU", pi0_method = "bh"))
  ev <- evaluate_against_truth(r, truth_table(x), fdr = 0.05)
  data.table(site_clustering = a, n_rep = n_rep, seed = seed, median_sites = as.numeric(median(per)), mean_sites = mean(per), max_sites = max(per),
             n_called = ev$n_called, sensitivity = ev$sensitivity, fdp = ifelse(is.na(ev$observed_fdr), 0, ev$observed_fdr))
}
g <- CJ(a = c(0, 0.15, 0.06, 0.02), n_rep = c(3, 5), seed = 1:20)
R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$a[i], g$n_rep[i], g$seed[i]), mc.cores = 2))
dir.create("results/site_clustering", showWarnings = FALSE)
fwrite(R, "results/site_clustering/clustering_per_dataset.tsv", sep = "\t")
S <- R[, .(datasets = .N, median_sites_per_protein = median(median_sites), mean_sites_per_protein = round(mean(mean_sites), 1), max_sites = max(max_sites),
           mean_fdp = round(mean(fdp), 3), fdp_ci = round(1.96 * sd(fdp) / sqrt(.N), 3), sensitivity = round(mean(sensitivity), 3)), by = .(site_clustering, n_rep)]
fwrite(S, "results/site_clustering/clustering_summary.tsv", sep = "\t"); print(S)
