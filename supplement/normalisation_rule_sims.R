# Evaluation of normalisation_diagnostics(): how often does its recommendation (global vs per-condition
# median centring) pick the right one, and what are the FDP and sensitivity of the usage test (per-site
# paired single model) with global centring, per-condition centring and the recommended centring?
# Two stages: "development" (seeds 1-10, the seven first scenarios), on which the first version of the
# rule was evaluated and then revised (a shift counts when significant and >= 0.1 log2; the bulk has not
# moved when the mode of the fold changes is below half their median), and "validation" (seeds 11-20,
# the same scenarios plus three the rule was not revised on), run once with the revised rule.
# Usage: Rscript normalisation_rule_sims.R <DiffPTM folder> <output folder> <development|validation>
args <- commandArgs(TRUE); pkg <- if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM"); out <- if (length(args) > 1) args[2] else "results/normalisation_rule"
stage <- if (length(args) > 2) args[3] else "validation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(data.table) })
suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
fdp0 <- function(v) ifelse(is.na(v), 0, v)

# scenarios: technical (truth unchanged) or biological (the added shift is a usage change of the sites)
scen <- list(
  none               = list(),
  loading_ptm        = list(loading_sd = 0.3),                      # random per-sample offsets of the enriched fraction
  loading_both       = list(both_sd = 0.3),                         # the same offsets in both fractions (input amount)
  tech_shift_ptm     = list(tech_shift = 0.5),                      # every site of condition A up by 0.5 (enrichment efficiency)
  bio_subset         = list(bio_frac = 0.25, bio_size = 1),         # 25 % of the sites gain 1 log2 of usage in A
  bio_subset_loading = list(bio_frac = 0.25, bio_size = 1, loading_sd = 0.3),
  bio_global         = list(bio_frac = 1, bio_size = 0.5),          # every site gains 0.5 log2 of usage in A
  bio_subset_10pc    = list(bio_frac = 0.10, bio_size = 1),         # (validation only) fewer sites
  bio_subset_small   = list(bio_frac = 0.25, bio_size = 0.5),       # (validation only) smaller changes
  tech_shift_small   = list(tech_shift = 0.25),                     # (validation only) smaller technical shift
  bio_subset_50pc    = list(bio_frac = 0.50, bio_size = 1),         # (extension, review 7) half of the sites gain 1 log2
  bio_bidirectional  = list(bio_frac = 0.25, bio_size = 1, bio_sign = "random"))  # (extension) 25 % of the sites change by +1 or -1
right <- c(none = "either", loading_ptm = "global_median", loading_both = "global_median", tech_shift_ptm = "global_median",
           bio_subset = "median", bio_subset_loading = "either", bio_global = "median",
           bio_subset_10pc = "median", bio_subset_small = "median", tech_shift_small = "global_median",
           bio_subset_50pc = "median", bio_bidirectional = "either")

one <- function(sc, n_rep, seed) {
  p <- scen[[sc]]
  sim <- q(simulate_ptm_features(n_rep = n_rep, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed, loading_sd = p$loading_sd %||% 0))
  x0 <- sim_to_experiment(sim)
  grp <- as.character(groups_of(x0, "ptm")); jA <- grp == levels(groups_of(x0, "ptm"))[1]
  set.seed(1000 + seed)
  if (!is.null(p$both_sd)) {                                        # same sample names in both assays
    off <- stats::setNames(stats::rnorm(ncol(x0$ptm$intensity), 0, p$both_sd), colnames(x0$ptm$intensity))
    x0$ptm$intensity <- sweep(x0$ptm$intensity, 2, off[colnames(x0$ptm$intensity)], "+")
    x0$protein$intensity <- sweep(x0$protein$intensity, 2, off[colnames(x0$protein$intensity)], "+")
  }
  if (!is.null(p$tech_shift)) x0$ptm$intensity[, jA] <- x0$ptm$intensity[, jA] + p$tech_shift
  if (!is.null(p$bio_frac)) {
    tr <- attr(x0, "truth")
    sel <- x0$ptm$meta$feature_id[sample.int(nrow(x0$ptm$intensity), round(p$bio_frac * nrow(x0$ptm$intensity)))]
    sz <- stats::setNames(if (identical(p$bio_sign, "random")) p$bio_size * sample(c(-1, 1), length(sel), replace = TRUE) else rep(p$bio_size, length(sel)), sel)
    x0$ptm$intensity[sel, jA] <- x0$ptm$intensity[sel, jA] + sz
    k <- tr$feature_id %in% sel
    tr$true_log2fc_dpu[k] <- tr$true_log2fc_dpu[k] + sz[tr$feature_id[k]]      # contrast A_vs_B = A minus B
    tr$dpu <- as.integer(abs(tr$true_log2fc_dpu) > 1e-9)
    attr(x0, "truth") <- tr
  }
  xf <- filter_min_observed(x0, min_n = 2)
  d <- q(normalisation_diagnostics(xf))
  res <- rbindlist(lapply(c("global_median", "median"), function(norm) {
    x <- match_ptm_to_protein(normalise(xf, c("protein", "ptm"), norm), "id")
    truth <- truth_table(x); ctr <- make_contrasts(x)
    r <- q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh"))
    ev <- evaluate_against_truth(r, truth, fdr = 0.05)
    data.table(normalisation = norm, n_called = ev$n_called, sensitivity = ev$sensitivity, fdp = fdp0(ev$observed_fdr))
  }))
  res[, `:=`(scenario = sc, n_rep = n_rep, seed = seed, rule_case = d$case, rule_choice = d$recommendation,
             ptm_shift = d$table$shift[d$table$assay == "ptm"][1], ptm_p = d$table$shift_p[d$table$assay == "ptm"][1],
             ptm_median_lfc = d$table$median_lfc[d$table$assay == "ptm"][1], ptm_bulk_lfc = d$table$bulk_lfc[d$table$assay == "ptm"][1])]
  res
}
grid <- if (stage == "development") CJ(scenario = names(scen)[1:7], n_rep = c(3, 5), seed = 1:10) else if (stage == "extension")
  CJ(scenario = c("bio_subset_50pc", "bio_bidirectional"), n_rep = c(3, 5), seed = 21:30) else CJ(scenario = names(scen)[1:10], n_rep = c(3, 5), seed = 11:20)
out <- file.path(out, stage); dir.create(out, recursive = TRUE, showWarnings = FALSE)
R <- rbindlist(parallel::mclapply(seq_len(nrow(grid)), function(i) one(grid$scenario[i], grid$n_rep[i], grid$seed[i]),
                                  mc.cores = max(1, min(2, parallel::detectCores()))))
fwrite(R, file.path(out, "normalisation_rule_per_dataset.tsv"), sep = "\t")
# the rule's arm: the result of the normalisation it chose
rule <- R[normalisation == rule_choice][, normalisation := "rule"]
A <- rbind(R, rule)
S <- A[, .(datasets = .N, sensitivity = round(mean(sensitivity), 3), mean_fdp = round(mean(fdp), 3),
           fdp_ci = round(1.96 * sd(fdp) / sqrt(.N), 3), calls = round(mean(n_called))), by = .(scenario, n_rep, normalisation)]
C <- R[normalisation == "global_median", .(datasets = .N, chose_global = sum(rule_choice == "global_median"), chose_per_condition = sum(rule_choice == "median"),
                                           case1 = sum(rule_case == 1), case2 = sum(rule_case == 2), case3 = sum(rule_case == 3),
                                           right_choice = right[scenario[1]]), by = .(scenario, n_rep)]
fwrite(S, file.path(out, "normalisation_rule_summary.tsv"), sep = "\t"); fwrite(C, file.path(out, "normalisation_rule_choices.tsv"), sep = "\t")
print(C); print(S[order(scenario, n_rep, normalisation)])
