# Review 5: error control on real noise. Within one condition, samples are exchangeable, so a comparison of two
# subsets of the samples of the same condition has no true usage change: every call at 5 % FDR is false, and the
# FDR equals the probability of at least one call (complete null). Atg16l1: for each infected condition (four channels, two per TMT mixture),
# the two splits that keep one channel of each mixture in each group (8 null comparisons; mixture as a fixed effect).
# Reported per model form: sites tested, null comparisons with at least one call, calls, fraction of p-values below
# 0.01 and 0.05 and the Kolmogorov-Smirnov distance of the p-values to U(0, 1).
# Run from the draft folder: Rscript scripts/review5_null_splits.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table)); options(width = 200)
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
sub_x <- function(x, a, b) {                       # experiment restricted to samples a (group "g1") and b ("g2")
  s <- c(a, b)
  for (k in c("protein", "ptm")) x[[k]] <- keep_samples(x[[k]], s)
  x$ptm$protein_intensity <- x$ptm$protein_intensity[, s, drop = FALSE]
  for (k in c("protein", "ptm")) { an <- x$annotation[[k]]; an <- an[match(s, an$sample), ]
    an$condition <- rep(c("g1", "g2"), c(length(a), length(b))); rownames(an) <- NULL; x$annotation[[k]] <- an }
  x
}
forms <- list(
  per_site  = function(x, ctr) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")),
  consensus = function(x, ctr) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random")),
  unpaired  = function(x, ctr) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", pair_by_sample = FALSE)),
  msqrob2ptm = function(x, ctr) q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")),
  msstatsptm = function(x, ctr) q(method_msstatsptm(x, ctr, analyses = "ptm_DPU")))
run_split <- function(x, a, b, dataset, cond, id, use) {
  xs <- sub_x(x, a, b); ctr <- make_contrasts(xs)
  rbindlist(lapply(use, function(f) {
    r <- tryCatch(as.data.table(forms[[f]](xs, ctr)), error = function(e) NULL)
    if (is.null(r) || !nrow(r)) return(NULL)
    r <- r[analysis == "ptm_DPU" & !is.na(pvalue)]
    p <- r$pvalue; adj <- p.adjust(p, "BH")       # BH recomputed over each form's tested sites
    if (length(p) < 2) return(NULL)                # nothing testable in this split (msqrob2PTM, consensus model: 2 vs 2 with a mixture effect)
    data.table(dataset = dataset, condition = cond, split = id, form = f, tested = length(p), calls = sum(adj < 0.05),
               p_below_001 = mean(p < 0.01), p_below_005 = mean(p < 0.05), ks = unname(stats::ks.test(p, "punif")$statistic))
  }))
}
out <- list()
# ---- Atg16l1 ----
xa <- readRDS("results/real/atg16l1_results.rds")$x
an <- xa$annotation$ptm
for (cond in c("WT_Early", "KO_Early", "WT_Late", "KO_Late")) {
  s1 <- an$sample[an$condition == cond & an$mixture == "1"]; s2 <- an$sample[an$condition == cond & an$mixture == "2"]
  splits <- list(list(c(s1[1], s2[1]), c(s1[2], s2[2])), list(c(s1[1], s2[2]), c(s1[2], s2[1])))
  for (k in seq_along(splits)) out[[length(out) + 1]] <- run_split(xa, splits[[k]][[1]], splits[[k]][[2]], "Atg16l1", cond, k,
    c("per_site", "consensus", "unpaired", "msqrob2ptm"))
}
R <- rbindlist(out)
S <- R[, .(null_comparisons = .N, with_any_call = sum(calls > 0), fraction_with_call = mean(calls > 0), total_calls = sum(calls),
           median_tested = as.numeric(median(tested)), p_below_001 = round(mean(p_below_001), 4), p_below_005 = round(mean(p_below_005), 4),
           ks = round(mean(ks), 3)), by = .(dataset, form)]
fwrite(R, "results/review/null_splits_per_comparison.tsv", sep = "\t"); fwrite(S, "results/review/null_splits_summary.tsv", sep = "\t")
print(S)
