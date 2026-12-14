# Checks on the biological datasets.
#   A. normalisation: per-condition median centring vs global median centring (and none), DPU calls of the
#      single model; features used for the normalisation factors; global shift between conditions in each assay
#   C. identity of the usage estimates (single model vs MSstatsPTM; msqrob2PTM), complete vs incomplete pairs
#   D. msqrob2PTM sites eligible but not fitted (non-converged robust fits)
# Run from the draft folder: Rscript scripts/realdata_normalisation_checks.R <DiffPTM package> <Atg16l1 PTM_example folder>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(devtools::load_all(args[1], quiet = TRUE)); da <- args[2]
options(width = 220); out <- "results/checks"; q <- function(e) suppressWarnings(suppressMessages(e))

# ---- rebuild the filtered, un-normalised experiment exactly as in real_atg16l1.R ----
za <- readRDS("results/real/atg16l1_results.rds")
# Atg16l1: the stored experiment is normalised; rebuild the un-normalised one by undoing the per-channel shift is not
# possible exactly, so the import of real_atg16l1.R is re-run (sourced up to the filter step)
src <- readLines("scripts/real_atg16l1.R"); i1 <- grep("^x <- filter_min_observed", src)
env <- new.env(); env$d <- da
eval(parse(text = src[grep("^s <- fread", src):i1]), envir = env)
xa0 <- env$x
stopifnot(identical(dim(xa0$ptm$intensity), dim(za$x$ptm$intensity)))

# ---- A. normalisation ----
norm_info <- function(x0, label) {
  rbindlist(lapply(c("ptm", "protein"), function(a) {
    M <- x0[[a]]$intensity; g <- as.character(groups_of(x0, a))
    rbindlist(lapply(unique(g), function(l) {
      j <- g == l; comp <- stats::complete.cases(M[, j, drop = FALSE])
      data.table(dataset = label, assay = a, condition = l, features = nrow(M), complete_in_condition = sum(comp),
                 fraction_complete = round(mean(comp), 3), median_of_sample_medians_complete = round(stats::median(apply(M[comp, j, drop = FALSE], 2, stats::median)), 3),
                 median_of_sample_medians_all = round(stats::median(apply(M[, j, drop = FALSE], 2, stats::median, na.rm = TRUE)), 3))
    }))
  }))
}
NI <- norm_info(xa0, "Atg16l1")
# global shift between conditions preserved by per-condition centring: difference of the medians of features complete in all samples
shift <- function(x0, label) rbindlist(lapply(c("ptm", "protein"), function(a) {
  M <- x0[[a]]$intensity; g <- as.character(groups_of(x0, a)); comp <- stats::complete.cases(M)
  med <- apply(M[comp, , drop = FALSE], 2, stats::median); gm <- tapply(med, g, mean)
  data.table(dataset = label, assay = a, features_complete_all_samples = sum(comp), condition = names(gm), mean_sample_median = round(as.numeric(gm), 3))
}))
SH <- shift(xa0, "Atg16l1")
cat("== features used for per-condition centring ==\n"); print(NI); cat("\n== condition means of sample medians (complete features) ==\n"); print(SH)
fit_norm <- function(x0, ctr, label, norms) rbindlist(lapply(norms, function(nm) {
  x <- match_ptm_to_protein(normalise(x0, c("protein", "ptm"), nm), "id")
  arms <- list(consensus_complete = list(blocking = "random", complete_pairs = TRUE), consensus_allobs = list(blocking = "random", complete_pairs = FALSE), per_site = list(blocking = "fixed"))
  rbindlist(lapply(names(arms), function(a) {
    r <- as.data.table(q(do.call(method_limma, c(list(x, ctr, analyses = "ptm_DPU", pi0_method = "bh"), arms[[a]]))))
    r[, `:=`(dataset = label, normalisation = nm, arm = a)]
  }))
}))
RA <- fit_norm(xa0, za$ctr, "Atg16l1", c("global_median", "median"))
RN <- RA[!is.na(pvalue)]
main_norm <- c(Atg16l1 = "global_median")
calls <- RN[, .(tested = .N, called = sum(adj_pvalue < 0.05), median_log2FC = round(median(log2FC), 3)), by = .(dataset, contrast, arm, normalisation)]
ref <- RN[normalisation == main_norm[dataset] & adj_pvalue < 0.05, .(dataset, contrast, arm, feature_id)]
ov <- RN[adj_pvalue < 0.05, .(called_also_in_main = sum(paste(dataset, contrast, arm, feature_id) %in% paste(ref$dataset, ref$contrast, ref$arm, ref$feature_id))), by = .(dataset, contrast, arm, normalisation)]
calls <- merge(calls, ov, all.x = TRUE)
cat("\n== DPU calls by normalisation ==\n"); print(dcast(calls, dataset + contrast + arm ~ normalisation, value.var = c("called", "called_also_in_main", "median_log2FC")))
fwrite(NI, file.path(out, "normalisation_features.tsv"), sep = "\t"); fwrite(SH, file.path(out, "normalisation_condition_shift.tsv"), sep = "\t")
fwrite(calls, file.path(out, "normalisation_alternatives_calls.tsv"), sep = "\t")

# ---- C. identity of the estimates ----
ident <- function(z, label) {
  x <- z$x; S <- x$ptm$intensity; P <- x$ptm$protein_intensity
  inc <- data.table(feature_id = rownames(S), incomplete = rowSums(xor(is.na(S), is.na(P))) > 0)
  d <- as.data.table(z$res)[analysis == "ptm_DPU" & !is.na(pvalue) & method %in% c("limma", "msstatsptm", "msqrob2ptm")]
  w <- dcast(d, feature_id + contrast ~ method, value.var = "log2FC"); w <- merge(w, inc, by = "feature_id")
  rbindlist(lapply(c("msstatsptm", "msqrob2ptm"), function(m) w[!is.na(limma) & !is.na(get(m)), .(dataset = label, other = m, n_sites = .N,
     max_abs_diff = signif(max(abs(limma - get(m))), 3), median_abs_diff = signif(stats::median(abs(limma - get(m))), 3),
     q95_abs_diff = signif(stats::quantile(abs(limma - get(m)), 0.95), 3)), by = .(incomplete)]))
}
C <- ident(za, "Atg16l1")
cat("\n== difference of usage log2FC from the default single model (consensus, complete pairs); incomplete = some sample has only the site or only the protein ==\n"); print(C[order(dataset, other, incomplete)])
fwrite(C, file.path(out, "estimate_identity.tsv"), sep = "\t")

# ---- D. msqrob2PTM: eligible sites (>= 2 complete pairs per group in both groups) without a fit ----
elig <- function(z, label) {
  x <- z$x; S <- x$ptm$intensity; P <- x$ptm$protein_intensity; g <- as.character(groups_of(x, "ptm"))
  d <- as.data.table(z$res)[analysis == "ptm_DPU" & method == "msqrob2ptm"]
  ctrs <- if (!is.null(z$ctr)) z$ctr else make_contrasts(x)
  rbindlist(lapply(seq_len(nrow(ctrs)), function(k) {
    g1 <- ctrs$group1[k]; g2 <- ctrs$group2[k]; cp <- !is.na(S) & !is.na(P)
    ok <- rowSums(cp[, g == g1, drop = FALSE]) >= 2 & rowSums(cp[, g == g2, drop = FALSE]) >= 2
    if (!is.null(x$annotation$ptm$mixture) && !all(is.na(x$annotation$ptm$mixture))) {
      mix <- x$annotation$ptm$mixture; ok <- ok & rowSums(cp[, mix == "1", drop = FALSE]) > 0 & rowSums(cp[, mix == "2", drop = FALSE]) > 0 }
    fitted <- d[contrast == ctrs$name[k] & !is.na(pvalue), feature_id]
    data.table(dataset = label, contrast = ctrs$name[k], eligible = sum(ok), fitted = sum(rownames(S)[ok] %in% fitted),
               eligible_not_fitted = sum(!rownames(S)[ok] %in% fitted))
  }))
}
D <- elig(za, "Atg16l1")
cat("\n== msqrob2PTM eligible but not fitted ==\n"); print(D); fwrite(D, file.path(out, "msqrob2_not_fitted.tsv"), sep = "\t")
