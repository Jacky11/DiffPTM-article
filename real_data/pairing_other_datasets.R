# Atg16l1, yeast and spike-in data: sites called by the per-site model and by the unpaired model on the same complete
# pairs, with the effective correlation of the dataset and its threshold (Figure S11; Table S12, sheet
# pairing_other_datasets), and the spike-in evaluation of the unpaired model on complete pairs (Table S12, sheet
# spikein_unpaired_complete_pairs; Table 3).
#  Atg16l1 : the four contrasts on the 8,261 sites of the common set, adjustment recomputed over them (as for the seven
#            analyses of the article)
#  yeast   : six replicates per strain, the four strains in one model (each mutant against the control); three replicates
#            per strain, mean over the 20 splits of ProSer against the control of scripts/yeast_holdout.R (same seed, same
#            splits, the test half analysed 3 vs 3)
#  spike-in: all contrasts together
# Columns: r, residual_df, d0 and threshold_001 (Eq. 10 at p = 0.001) from pairing_advice() on the whole dataset (for
# three replicates: residual_df = 4, with the d0 of the whole dataset); sites tested by both models; calls of each model at
# a nominal FDR of 5 %; ratio of the calls; bh_cutoff, the p-value cutoff that the Benjamini-Hochberg procedure applied at
# 5 % to the model that called more sites (0.05 x its calls / sites); threshold_bh, Eq. 10 at this cutoff.
# Check: it reproduces Table S12, sheets pairing_other_datasets and spikein_unpaired_complete_pairs, to the last digit.
# Usage, from the folder that contains data_yeast/ (scripts/yeast_prepare.R):
#   Rscript pairing_other_datasets.R <DiffPTM package> <inputs_atg16l1_experiment.rds> <spikein_results_limma_published.rds> [output folder]
# Results: <output folder, default results/pairing_other_datasets>/pairing_other_datasets.tsv and spikein_unpaired_complete_pairs.tsv
a <- commandArgs(TRUE); suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(a[1], quiet = TRUE))
out <- if (length(a) > 3) a[4] else "results/pairing_other_datasets"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
q <- function(e) suppressWarnings(suppressMessages(e))
eq10 <- function(p, d0, nu) 1 - (stats::qt(1 - p / 2, d0 + 2 * nu) / stats::qt(1 - p / 2, d0 + nu))^2
models <- c(per_site = "per_site", unpaired_complete_pairs = "unpaired_complete_pairs")
fit <- function(x, ctr, m) { r <- if (m == "per_site") q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "fixed")) else
  q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", pair_by_sample = FALSE))
  r <- as.data.table(r)[is.finite(pvalue)]; r[, model := m]; r }
# sites tested by both models and calls of each, per contrast (adjustment of each model, or recomputed over `keep`)
compare <- function(x, ctr, keep = NULL) {
  R <- rbindlist(lapply(models, function(m) fit(x, ctr, m)))
  if (!is.null(keep)) { R <- merge(R, keep, by = c("feature_id", "contrast")); R[, adj_pvalue := p.adjust(pvalue, "BH"), by = .(model, contrast)] }
  both <- R[, .(n = uniqueN(model)), by = .(feature_id, contrast)][n == 2]
  R[, .(calls = sum(adj_pvalue < 0.05)), by = .(contrast, model)] |> dcast(contrast ~ model, value.var = "calls") |>
    merge(both[, .(sites = .N), by = contrast], by = "contrast") |> setnames(c("per_site", "unpaired_complete_pairs"), c("calls_per_site", "calls_unpaired_complete_pairs"))
}
advice <- function(x) { pa <- pairing_advice(NULL, q(dpu_diagnostics(x)))
  data.table(r = pa$effective_correlation, residual_df = pa$residual_df, d0 = pa$prior_df_per_site, threshold_001 = pa$pairing_threshold) }
finish <- function(dataset, comparison, adv, cmp) {
  o <- data.table(dataset = dataset, comparison = comparison, adv, cmp[, .(sites, calls_per_site, calls_unpaired_complete_pairs)])
  o[, `:=`(ratio = calls_per_site / calls_unpaired_complete_pairs, bh_cutoff = 0.05 * pmax(calls_per_site, calls_unpaired_complete_pairs) / sites)]
  o[, threshold_bh := eq10(bh_cutoff, d0, residual_df)][, above_threshold_bh := r > threshold_bh][] }
O <- list()
# ---- Atg16l1
inp <- readRDS(a[2]); common <- as.data.table(inp$common)[, .(feature_id, contrast)]
cm <- compare(inp$x, inp$ctr, keep = common); O$atg <- finish("Atg16l1", cm$contrast, advice(inp$x), cm)
# ---- yeast, six replicates per strain
ann0 <- read_annotation("data_yeast/annotation.tsv")
x0 <- new_ptm_experiment(import_protein("data_yeast/protein.tsv", "Generic"), import_ptm("data_yeast/ptm.tsv", "Generic"), annotation = list(protein = ann0, ptm = ann0))
xa <- q(x0 |> filter_min_observed(min_n = 2) |> normalise() |> match_ptm_to_protein("id")); ad6 <- advice(xa)
cm <- compare(xa, make_contrasts(xa, "vs_reference", reference = "Ctrl")); O$y6 <- finish("yeast, 6 replicates per strain", cm$contrast, ad6, cm)
# ---- yeast, three replicates per strain: the splits of scripts/yeast_holdout.R (the null jobs there draw no random number)
set.seed(20261202)
jobs <- do.call(rbind, lapply(c("ProAla", "ArgSer", "ProSer"), function(m) do.call(rbind, lapply(1:20, function(i)
  data.frame(strain = m, split = i, a = paste(sort(sample(6, 3)), collapse = ""), b = paste(sort(sample(6, 3)), collapse = ""))))))
rep_of <- function(s) sprintf("%02d", as.integer(strsplit(s, "")[[1]]))
sub <- function(samples) { ann <- ann0[match(samples, ann0$sample), ]
  xs <- x0; xs$protein$intensity <- x0$protein$intensity[, samples, drop = FALSE]; xs$ptm$intensity <- x0$ptm$intensity[, samples, drop = FALSE]
  xs$annotation <- list(protein = ann, ptm = ann); xs$log <- character(0)
  q(xs |> filter_min_observed(min_n = 2) |> normalise() |> match_ptm_to_protein("id")) }
S3 <- rbindlist(lapply(which(jobs$strain == "ProSer"), function(i) { xt <- sub(c(paste0("Ctrl_", rep_of(jobs$a[i])), paste0("ProSer_", rep_of(jobs$b[i]))))
  compare(xt, make_contrasts(xt, "vs_reference", reference = "Ctrl"))[, split := jobs$split[i]] }))
fwrite(S3, file.path(out, "yeast_three_replicates_per_split.tsv"), sep = "\t")
ad3 <- copy(ad6)[, `:=`(residual_df = 4, threshold_001 = eq10(0.001, d0, 4))]
O$y3 <- finish("yeast, 3 replicates per strain", "ProSer_vs_Ctrl (mean of 20 splits)", ad3, S3[, lapply(.SD, mean), .SDcols = c("sites", "calls_per_site", "calls_unpaired_complete_pairs")])
# ---- spike-in, all contrasts together
z <- readRDS(a[3]); ctr <- make_contrasts(z$x, "pairwise")
cm <- compare(z$x, ctr)[, lapply(.SD, sum), .SDcols = c("sites", "calls_per_site", "calls_unpaired_complete_pairs")]
O$sp <- finish("spike-in", "all contrasts", advice(z$x), cm)
P <- rbindlist(O); fwrite(P, file.path(out, "pairing_other_datasets.tsv"), sep = "\t")
print(P[, .(dataset, comparison, r = round(r, 3), threshold_001 = round(threshold_001, 3), sites, calls_per_site, calls_unpaired_complete_pairs, threshold_bh = round(threshold_bh, 3))])
# ---- spike-in: the unpaired model on complete pairs against the truth (heavy sites), and the call rate of the light sites
u <- as.data.frame(fit(z$x, ctr, "unpaired_complete_pairs")[, model := NULL][, method := "unpaired_complete_pairs"])
ev <- as.data.table(evaluate_against_truth(u, z$truth, fdr = 0.05))
m <- as.data.table(merge(u, z$truth, by = c("feature_id", "analysis", "contrast")))
ev[, background_rate := m[positive == 0 & !is.na(adj_pvalue), mean(adj_pvalue < 0.05)]]
fwrite(ev, file.path(out, "spikein_unpaired_complete_pairs.tsv"), sep = "\t"); print(ev[, .(method, n_called, sensitivity, auc, background_rate)])
