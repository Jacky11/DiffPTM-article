# Review 4: do a site and its protein have the same residual variance? The consensus and unpaired single models pool
# the site and protein residuals into one variance per site; the per-site paired model and msqrob2PTM model their
# difference and do not need this. For each site with at least two complete pairs per group, the residual variances of
# the site (s_S^2) and of its protein (s_P^2) are computed on the complete pairs after centring within condition (and
# TMT mixture); the spread of log(s_S^2 / s_P^2) over sites is compared with the spread expected from sampling alone,
# psi'(nu_S / 2) + psi'(nu_P / 2) (nu = residual degrees of freedom), the difference estimating the true variance of the
# log variance ratio over sites (DiffPTM::dpu_diagnostics()). Real datasets and simulations.
# Run from the draft folder: Rscript scripts/review4_variance_ratio.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table)); options(width = 200)
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
from_x <- function(x, label) cbind(dataset = label, dpu_diagnostics(x))
R <- list()
z <- readRDS("results/spikein_results_limma_published.rds"); R$spk <- from_x(z$x, "Spike-in (2 replicates per mixture)")
z <- readRDS("results/real/atg16l1_results.rds"); R$at <- from_x(z$x, "Atg16l1 (TMT, 2 mixtures)")
for (k in c(1, 2.5)) for (h in c(0, 0.5, 1)) for (n in c(3, 5)) for (s in 1:3) {
  if (k == 2.5 && h == 1) next
  set.seed(s); sim <- simulate_ptm_features(n_rep = n, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = s, sd_heterogeneity = h, site_sd_factor = k)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  R[[sprintf("sim%g_%g_%d_%d", k, h, n, s)]] <- from_x(x, sprintf("simulation, site SD factor %g, sd_heterogeneity %g, %d vs %d", k, h, n, n))
}
out <- rbindlist(R)[, lapply(.SD, function(v) if (is.numeric(v)) mean(v) else v[1]), by = dataset]
fwrite(out, "results/review/variance_ratio.tsv", sep = "\t"); print(out, digits = 3)
