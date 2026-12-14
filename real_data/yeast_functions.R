# Functions shared by the analyses of the yeast and rat data (yeast_holdout.R, motrpac_models.R and the scripts that repeat
# them at several nominal FDR levels). They run each of the seven analyses of the article, and the unpaired model on every
# observed value, on one comparison of a DiffPTM experiment whose sites are matched to their proteins.
# The two analyses of prophosqua need scripts/prophosqua_functions.R (sourced before this file) and prolfqua.

# Usage estimate of Eq. 3 on complete pairs: mean over samples of (site - protein) in group g1 minus the same in group g0.
# It does not depend on the analysis. NA when a group has fewer than two complete pairs.
usage_estimate <- function(x, g1, g0) {
  D <- x$ptm$intensity - x$ptm$protein_intensity[, colnames(x$ptm$intensity), drop = FALSE]
  cond <- x$annotation$ptm$condition[match(colnames(D), x$annotation$ptm$sample)]
  a <- D[, cond == g1, drop = FALSE]; b <- D[, cond == g0, drop = FALSE]
  e <- rowMeans(a, na.rm = TRUE) - rowMeans(b, na.rm = TRUE); e[rowSums(!is.na(a)) < 2 | rowSums(!is.na(b)) < 2] <- NA
  stats::setNames(e, x$ptm$meta$feature_id)
}

# MSstatsPTM on the summaries, run on blocks of sites, each with the proteins they map to, for datasets that need more memory
# than available in one run (analysis "MSstatsPTM_blocks"). MSstatsPTM fits every site and every protein separately, but its
# summarisation step uses a cutoff computed over all the values it receives, so that a few sites can differ from a single run:
# on the yeast split holdout_ProSer_01, 30 of 11,339 sites (8 proteins) differed, and 381 sites were called instead of 380.
msstatsptm_blocks <- function(x, contrasts, block = 3000) {
  q <- function(e) suppressWarnings(suppressMessages(e)); n <- nrow(x$ptm$intensity)
  if (n <= block) return(q(method_msstatsptm(x, contrasts, analyses = "ptm_DPU")))
  parts <- split(seq_len(n), ceiling(seq_len(n) / block))
  r <- data.table::rbindlist(lapply(parts, function(i) { xi <- x; xi$ptm <- subset_assay(x$ptm, i)
    used <- unique(unlist(strsplit(xi$ptm$meta$matched_protein[nzchar(xi$ptm$meta$matched_protein)], ";", fixed = TRUE)))
    xi$protein <- subset_assay(x$protein, x$protein$meta$feature_id %in% used)
    o <- data.table::as.data.table(q(method_msstatsptm(xi, contrasts, analyses = "ptm_DPU"))); rm(xi); invisible(gc()); o }), fill = TRUE)
  r[, adj_pvalue := NA_real_]; r[!is.na(pvalue), adj_pvalue := stats::p.adjust(pvalue, "BH"), by = contrast]
  as.data.frame(r)
}

# The analyses, as functions without argument. Names: per_site, consensus, unpaired_complete_pairs (the unpaired model of the
# article), unpaired (the same model on every observed value), msqrob2PTM, MSstatsPTM, prophosqua_model_first and
# prophosqua_correct_first.
yeast_arms <- function(x, contrasts, which = c("per_site", "consensus", "unpaired_complete_pairs")) {
  q <- function(e) suppressWarnings(suppressMessages(e))
  L <- function(...) q(method_limma(x, contrasts, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- list(
    per_site = function() L(blocking = "fixed"),
    consensus = function() L(blocking = "random"),
    unpaired_complete_pairs = function() L(pair_by_sample = FALSE),
    unpaired_corrected = function() L(blocking = "none_corrected"),   # unpaired model with degrees of freedom corrected for each site
    unpaired = function() L(pair_by_sample = FALSE, complete_pairs = FALSE),
    msqrob2PTM = function() q(method_msqrob2ptm(x, contrasts, analyses = "ptm_DPU")),
    MSstatsPTM = function() q(method_msstatsptm(x, contrasts, analyses = "ptm_DPU")),
    MSstatsPTM_blocks = function() msstatsptm_blocks(x, contrasts),
    prophosqua_model_first = function() q(prophosqua_test_diff(q(prolfqua_dea(x$ptm$intensity, groups_of(x, "ptm"), contrasts)), q(prolfqua_dea(x$protein$intensity, groups_of(x, "protein"), contrasts)),
                                                               stats::setNames(x$ptm$meta$matched_protein, x$ptm$meta$feature_id), "moderated")),
    prophosqua_correct_first = function() q(prophosqua_cf(x, contrasts, "imputed")),
    two_variances_welch = function() two_variance_unpaired(x, contrasts, "welch"),   # two_variance_functions.R
    two_variances_min = function() two_variance_unpaired(x, contrasts, "min"))
  unknown <- setdiff(which, names(arms)); if (length(unknown)) stop("unknown analysis: ", paste(unknown, collapse = ", "))
  arms[which]
}

# Runs one analysis and returns its usage results (one row per site and contrast), or NULL if it failed.
run_arm <- function(arm) {
  r <- tryCatch(arm(), error = function(e) { message("analysis failed: ", conditionMessage(e)); NULL }); while (sink.number() > 0) sink()
  if (is.null(r) || !nrow(r)) return(NULL)
  r <- data.table::as.data.table(r); if ("analysis" %in% names(r)) r <- r[analysis == "ptm_DPU"]
  r
}
