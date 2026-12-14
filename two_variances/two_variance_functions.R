# An unpaired usage test with two separately moderated variances.
# On the complete pairs of each site (samples in which the site and its protein are both quantified), the site values and
# the protein values matched to the site are fitted separately by limma (one linear model per row, empirical-Bayes
# moderation of each variance with its own prior). The usage estimate is the difference of the two coefficients, which is
# the estimate of Eq. 3 (the same as for the other analyses). Its variance is the sum of the two moderated variances: the
# covariance between site and protein is ignored, as in any unpaired test. Degrees of freedom:
#   "welch": Welch-Satterthwaite combination of the two moderated degrees of freedom (d0 + d of each fit);
#   "min"  : the smaller of the two, a conservative choice.
# Only sites with at least two complete pairs in each group of the contrast are tested (the rule of the per-site model).
# Returns one row per site and contrast: feature_id, analysis, contrast, log2FC, se, df, statistic, pvalue, adj_pvalue
# (Benjamini-Hochberg over the tested sites of each contrast), method.
two_variance_unpaired <- function(x, contrasts, df = c("welch", "min")) {
  df <- match.arg(df)
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S), drop = FALSE]
  ok <- !is.na(S) & !is.na(P); S[!ok] <- NA; P[!ok] <- NA
  cond <- x$annotation$ptm$condition[match(colnames(S), x$annotation$ptm$sample)]
  lev <- unique(c(contrasts$group1, contrasts$group2))
  keep_col <- cond %in% lev; S <- S[, keep_col, drop = FALSE]; P <- P[, keep_col, drop = FALSE]; ok <- ok[, keep_col, drop = FALSE]
  f <- factor(cond[keep_col], levels = lev); design <- stats::model.matrix(~ 0 + f); colnames(design) <- lev
  fit_one <- function(M) {
    fit <- limma::lmFit(M, design)
    C <- limma::makeContrasts(contrasts = paste0("`", contrasts$group1, "` - `", contrasts$group2, "`"), levels = colnames(design))
    colnames(C) <- contrasts$name
    limma::eBayes(limma::contrasts.fit(fit, C))
  }
  fS <- suppressWarnings(fit_one(S)); fP <- suppressWarnings(fit_one(P))
  out <- lapply(seq_len(nrow(contrasts)), function(k) {
    g1 <- contrasts$group1[k]; g2 <- contrasts$group2[k]
    n1 <- rowSums(ok[, f == g1, drop = FALSE]); n2 <- rowSums(ok[, f == g2, drop = FALSE])
    tested <- n1 >= 2 & n2 >= 2
    vS <- fS$s2.post * fS$stdev.unscaled[, k]^2; vP <- fP$s2.post * fP$stdev.unscaled[, k]^2
    dS <- fS$df.total; dP <- fP$df.total
    est <- fS$coefficients[, k] - fP$coefficients[, k]; se <- sqrt(vS + vP)
    nu <- if (df == "welch") (vS + vP)^2 / (vS^2 / dS + vP^2 / dP) else pmin(dS, dP)
    tt <- est / se; p <- 2 * stats::pt(-abs(tt), nu)
    p[!tested | !is.finite(p)] <- NA
    adj <- rep(NA_real_, length(p)); adj[!is.na(p)] <- stats::p.adjust(p[!is.na(p)], "BH")
    data.frame(feature_id = rownames(S), analysis = "ptm_DPU", contrast = contrasts$name[k], log2FC = est, se = se, df = nu,
               statistic = tt, pvalue = p, adj_pvalue = adj, method = paste0("two_variances_", df), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
