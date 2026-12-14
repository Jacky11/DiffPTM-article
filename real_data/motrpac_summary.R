# Rat study, females against males within one training group (6 vs 6, five test sets per dataset): diagnostics of each
# test set and summary per dataset, from the results of scripts/motrpac_models.R.
#  Diagnostics of a test set (the experiment rebuilt as in motrpac_models.R, then dpu_diagnostics()):
#    r            median of the per-site effective correlations
#    residual_df  median residual degrees of freedom of the per-site model
#    d0           prior degrees of freedom of the per-site variances
#    threshold    threshold of Eq. 10 at p = 0.001
#    bh_cutoff    p-value cutoff that the Benjamini-Hochberg procedure applied at 5 % to the analysis that called more sites,
#                 the per-site model or the unpaired model on the same complete pairs: 0.05 x its number of calls / number
#                 of sites tested by the per-site model
#    threshold_bh threshold of Eq. 10 at this cutoff
#  Summary per dataset: means over the five test sets (geometric mean for bh_cutoff), number of test sets whose r exceeds
#  threshold_bh, mean number of calls of each analysis, share of the calls confirmed by the held-out animals (sum over
#  the test sets of the confirmed calls / sum of the calls with a held-out estimate), and ratios of calls.
#  Test sets by place of r relative to threshold_bh, and whether the per-site model called more, as many or fewer sites
#  than the unpaired model on the same complete pairs.
# Check: run on the per-test-set results of the article, it reproduces Table S11, sheets six_vs_six, test_set_diagnostics
# (6 vs 6 test sets) and threshold_per_test_set, to the last digit.
# Usage, from the folder that contains scripts/ and results/motrpac/ (experiments/ and the motrpac_models_per_test_<tag>.tsv
# files of motrpac_models.R):
#   Rscript scripts/motrpac_summary.R <DiffPTM package> [tags, comma-separated, default main,uc,slow,slow3,msstats]
# Results: results/motrpac/motrpac_test_set_diagnostics.tsv, motrpac_six_by_dataset.tsv and motrpac_threshold_per_test_set.tsv
# (Table S11, sheets test_set_diagnostics, six_vs_six and threshold_per_test_set).
args <- commandArgs(TRUE); pkg <- args[1]
tags <- if (length(args) > 1 && nzchar(args[2])) strsplit(args[2], ",")[[1]] else c("main", "uc", "slow", "slow3", "msstats")
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e)); out <- "results/motrpac"
# calls of every analysis on the 6 vs 6 test sets; an analysis present under several tags is taken from the first one
f <- file.path(out, paste0("motrpac_models_per_test_", tags, ".tsv")); f <- f[file.exists(f)]; stopifnot(length(f) > 0)
P <- rbindlist(lapply(f, function(p) fread(p)[kind == "six"][, file_order := match(p, f)]), fill = TRUE)
P <- P[order(file_order)][!duplicated(P[order(file_order), .(id, method)])]
stopifnot(all(c("per_site", "unpaired_complete_pairs") %in% P$method))
# Eq. 10: threshold of the effective correlation at the p-value cutoff a
eq10 <- function(a, d0, nu) 1 - (stats::qt(1 - a / 2, d0 + 2 * nu) / stats::qt(1 - a / 2, d0 + nu))^2
# the test set rebuilt as in motrpac_models.R (females against males of one training group)
test_set <- function(dataset, group) {
  x0 <- readRDS(file.path(out, "experiments", paste0(dataset, ".rds"))); ann0 <- x0$annotation$ptm
  sex <- substr(ann0$condition, 1, 1); tr <- sub("^._", "", ann0$condition)
  fs <- ann0$sample[sex == "F" & tr == group]; ms <- ann0$sample[sex == "M" & tr == group]; samples <- c(fs, ms)
  ann <- ann0[match(samples, ann0$sample), ]; ann$condition <- rep(c("F", "M"), c(length(fs), length(ms)))
  xs <- x0; xs$protein$intensity <- x0$protein$intensity[, samples, drop = FALSE]; xs$ptm$intensity <- x0$ptm$intensity[, samples, drop = FALSE]
  xs$ptm$protein_intensity <- NULL; xs$annotation <- list(protein = ann, ptm = ann); xs$log <- character(0)
  q(xs |> filter_min_observed(min_n = 2) |> match_ptm_to_protein("id"))
}
ids <- unique(P[, .(id, dataset, group)])
D <- rbindlist(lapply(seq_len(nrow(ids)), function(i) {
  d <- q(dpu_diagnostics(test_set(ids$dataset[i], ids$group[i])))
  data.table(id = ids$id[i], r = d$effective_correlation_median, residual_df = d$residual_df, d0 = d$prior_df_per_site)
}))
W <- dcast(P[method %in% c("per_site", "unpaired_complete_pairs")], id ~ method, value.var = c("calls", "tested"))
D <- merge(D, W, by = "id")
D[, bh_cutoff := 0.05 * pmax(calls_per_site, calls_unpaired_complete_pairs) / tested_per_site]
D[, `:=`(threshold = eq10(0.001, d0, residual_df), threshold_bh = eq10(bh_cutoff, d0, residual_df))]
fwrite(D[, .(id, r, residual_df, d0, bh_cutoff, threshold, threshold_bh)], file.path(out, "motrpac_test_set_diagnostics.tsv"), sep = "\t")
# summary per dataset
D <- merge(D, ids, by = "id")
S <- D[, .(test_sets = .N, r = mean(r), d0 = mean(d0), residual_df = mean(residual_df), threshold = mean(threshold),
           bh_cutoff = exp(mean(log(bh_cutoff))), threshold_bh = mean(threshold_bh), test_sets_above_threshold_bh = sum(r > threshold_bh)), by = dataset]
C <- P[, .(calls = mean(calls), confirmed = sum(concordant) / sum(evaluable)), by = .(dataset, method)]
S <- merge(S, dcast(C, dataset ~ method, value.var = c("calls", "confirmed")), by = "dataset")
S[, `:=`(ratio_per_site_to_unpaired_complete_pairs = calls_per_site / calls_unpaired_complete_pairs)]
if ("calls_unpaired" %in% names(S)) S[, ratio_per_site_to_unpaired := calls_per_site / calls_unpaired]
fwrite(S, file.path(out, "motrpac_six_by_dataset.tsv"), sep = "\t")
# test sets by place of r relative to the threshold at the cutoff applied
D[, cmp := sign(calls_per_site - calls_unpaired_complete_pairs)]
Tt <- D[, .(test_sets = .N, per_site_more = sum(cmp > 0), equal = sum(cmp == 0), per_site_fewer = sum(cmp < 0)), keyby = .(r_above_threshold_bh = r > threshold_bh)]
fwrite(Tt, file.path(out, "motrpac_threshold_per_test_set.tsv"), sep = "\t")
print(S[, .(dataset, r = round(r, 3), threshold_bh = round(threshold_bh, 3), calls_per_site, calls_unpaired_complete_pairs, ratio = round(ratio_per_site_to_unpaired_complete_pairs, 2))]); print(Tt)
