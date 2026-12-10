# Review 5, questions 1 and 4: why does the per-site paired model exceed the nominal level (mean FDP ~0.07) when
# site variances are larger than the protein's and heterogeneous over sites, and do limma's variance trend or a
# non-robust prior change it? The per-site model is limma on the within-sample differences d = y - p (Supplementary
# Note 1), so its variants are fitted here directly on d: robust prior (DiffPTM default), non-robust prior, an
# intensity trend of the prior (covariate: mean site intensity), and the default fit on data without missing values.
# Run from the draft folder: Rscript scripts/review5_variance_mechanism.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table)); options(width = 200)
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
one <- function(seed, n_rep, rho, rate) {
  set.seed(seed)
  sim <- simulate_ptm_features(n_rep = n_rep, rho = rho, rate = c(rate / 2, rate), pi_mcar = 0.5, seed = seed, site_sd_factor = 2.5, sd_heterogeneity = 0.5)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  truth <- truth_table(x); ctr <- make_contrasts(x)
  ref <- as.data.table(q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")))          # default per-site model
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S)]; d <- S - P
  g <- groups_of(x, "ptm"); X <- stats::model.matrix(~ 0 + g); cm <- limma::makeContrasts(contrasts = paste0(colnames(X)[1], " - ", colnames(X)[2]), levels = X)
  fit <- limma::contrasts.fit(limma::lmFit(d, X), cm)
  cov <- rowMeans(S, na.rm = TRUE)
  variants <- list(robust = limma::eBayes(fit, robust = TRUE), nonrobust = limma::eBayes(fit, robust = FALSE),
                   trend = limma::eBayes(fit, robust = TRUE, trend = cov))
  res <- rbindlist(lapply(names(variants), function(v) {
    e <- variants[[v]]; r <- copy(ref); m <- match(r$feature_id, rownames(e$p.value))
    r[, pvalue := ifelse(is.na(pvalue), NA_real_, e$p.value[m, 1])]; r[, adj_pvalue := p.adjust(pvalue, "BH")]; r[, method := v]; r }))
  ref[, method := "default_method_limma"]
  ev <- evaluate_against_truth(rbind(res, ref), truth, 0.05)
  df0 <- c(robust = median(variants$robust$df.prior), nonrobust = variants$nonrobust$df.prior, trend = median(variants$trend$df.prior))
  data.table(seed = seed, n_rep = n_rep, rho = rho, rate = rate, method = ev$method, fdp = ifelse(is.na(ev$observed_fdr), 0, ev$observed_fdr),
             sensitivity = ev$sensitivity, calls = ev$n_called, null_ks = ev$null_ks, d0 = df0[ev$method])
}
grid <- expand.grid(seed = 1:10, n_rep = c(3, 5), rho = c(0, 0.5), rate = c(0.2, 0))
R <- rbindlist(lapply(seq_len(nrow(grid)), function(i) one(grid$seed[i], grid$n_rep[i], grid$rho[i], grid$rate[i])))
fwrite(R, "results/review/variance_mechanism_per_dataset.tsv", sep = "\t")
S <- R[, .(n = .N, mean_fdp = round(mean(fdp), 3), sensitivity = round(mean(sensitivity), 3), null_ks = round(mean(null_ks, na.rm = TRUE), 3),
           median_d0 = round(median(d0, na.rm = TRUE), 1)), by = .(rate, n_rep, rho, method)][order(rate, n_rep, rho, method)]
fwrite(S, "results/review/variance_mechanism_summary.tsv", sep = "\t"); print(S)
cat("\npooled:\n"); print(R[, .(mean_fdp = round(mean(fdp), 3), sensitivity = round(mean(sensitivity), 3)), by = .(rate, method)])
