# Published peptidoform-level msqrob2PTM workflow on the simulated feature-level data (Supplementary Note 4,
# Table S8, sheets peptidoform_workflow_*). Workflow of Demeulemeester et al. (2024), as described in their
# Experimental Procedures:
#   1. proteins summarised from their peptides by robust regression (MsCoreUtils::robustSummary);
#   2. each peptidoform corrected by its protein in the same sample (peptidoform - protein);
#   3. corrected peptidoforms summarised to sites by robustSummary;
#   4. msqrob (robust regression, empirical Bayes) on the site-level usage values; contrast A - B.
# Also: the peptidoform-level test (step 2 tested directly).
# Compared, on the same simulated datasets, with the per-site model and with msqrob2PTM on DiffPTM's
# median-polish summaries (the "harmonised" arm of the article).
args <- commandArgs(TRUE); n_seed <- if (length(args)) as.integer(args[1]) else 20
suppressPackageStartupMessages(library(data.table)); pkg <- if (length(args) > 1) args[2] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM"); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
rsum <- function(M, g) {            # robustSummary per group of rows; rows of the result named by group
  idx <- split(seq_len(nrow(M)), g)
  out <- t(vapply(idx, function(i) { m <- M[i, , drop = FALSE]
    if (length(i) == 1) return(m[1, ])
    r <- tryCatch(MsCoreUtils::robustSummary(m), error = function(e) NULL)
    if (is.null(r)) r <- apply(m, 2, stats::median, na.rm = TRUE)
    r[colSums(!is.na(m)) == 0] <- NA; r }, numeric(ncol(M))))
  colnames(out) <- colnames(M); out }
msq <- function(M, ann) { g <- factor(ann$condition); cd <- data.frame(group = g, row.names = colnames(M))
  keep <- rowSums(!is.na(M[, g == levels(g)[1], drop = FALSE])) >= 2 & rowSums(!is.na(M[, g == levels(g)[2], drop = FALSE])) >= 2
  M <- M[keep, , drop = FALSE]
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(intensity = M), colData = cd)
  qf <- QFeatures::QFeatures(list(features = se), colData = cd)
  qf <- msqrob2::msqrob(qf, i = "features", formula = ~ 0 + group, robust = TRUE)
  L <- msqrob2::makeContrast(sprintf("group%s - group%s = 0", levels(g)[1], levels(g)[2]), parameterNames = paste0("group", levels(g)))
  qf <- msqrob2::hypothesisTest(qf, i = "features", contrast = L)
  r <- SummarizedExperiment::rowData(qf[["features"]])[[colnames(L)[1]]]
  data.table(feature_id = rownames(M), log2FC = r$logFC, pvalue = r$pval, adj = r$adjPval) }
score <- function(r, tr, form) { m <- merge(tr, r[, .(feature_id, adj)], by = "feature_id", all.x = TRUE)
  called <- !is.na(m$adj) & m$adj < 0.05; pos <- m$positive; tested <- !is.na(m$adj)
  data.table(form = form, n_tested = sum(tested), n_called = sum(called), fdp = if (sum(called)) sum(called & !pos) / sum(called) else 0,
             sensitivity = sum(called & pos) / sum(pos), true_changes_tested = sum(tested & pos) / sum(pos)) }
one <- function(rho, n_rep, seed) {
  sim <- q(simulate_ptm_features(n_rep = n_rep, rho = rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed))
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id"); ctr <- make_contrasts(x)
  tr <- as.data.table(truth_table(x))[analysis == "ptm_DPU", .(feature_id, positive)]
  f <- as.data.table(q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")))[, .(feature_id, adj = adj_pvalue)]
  h <- as.data.table(q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")))[, .(feature_id, adj = adj_pvalue)]
  t0 <- Sys.time()
  P <- rsum(sim$protein_features, sim$protein_map$protein)                                   # 1
  U <- sim$ptm_features - P[match(sim$ptm_map$protein, rownames(P)), , drop = FALSE]         # 2
  rownames(U) <- sim$ptm_map$feature
  S <- rsum(U, sim$ptm_map$site)                                                             # 3
  nat <- q(msq(S, sim$annotation)); secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))   # 4
  pf <- q(msq(U, sim$annotation))                                                            # peptidoform-level test
  pf[, site := sim$ptm_map$site[match(feature_id, sim$ptm_map$feature)]]
  trp <- data.table(feature_id = sim$ptm_map$feature, positive = tr$positive[match(sim$ptm_map$site, tr$feature_id)])[!is.na(positive)]   # scored per peptidoform
  cbind(rho_bio = rho, n_rep = n_rep, seed = seed, rbind(score(f, tr, "per-site model (DiffPTM default)"),
        score(h, tr, "msqrob2PTM on site summaries (article)"), score(nat, tr, "msqrob2PTM, published workflow, site level"),
        score(pf, trp, "msqrob2PTM, published workflow, peptidoform level (scored per peptidoform)")), seconds_native = round(secs, 1))
}
g <- CJ(rho = c(0, 0.5, 0.9), n_rep = c(3, 5), seed = seq_len(n_seed))
R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$rho[i], g$n_rep[i], g$seed[i]), mc.cores = 2))
dir.create("results/peptidoform", showWarnings = FALSE); fwrite(R, "results/peptidoform/per_dataset.tsv", sep = "\t")
S <- R[, .(datasets = .N, tested = round(mean(n_tested)), calls = round(mean(n_called)), mean_fdp = round(mean(fdp), 3),
           sensitivity = round(mean(sensitivity), 3), true_changes_tested = round(mean(true_changes_tested), 3), seconds = round(mean(seconds_native))), by = .(rho_bio, n_rep, form)]
fwrite(S, "results/peptidoform/summary.tsv", sep = "\t"); print(S)
