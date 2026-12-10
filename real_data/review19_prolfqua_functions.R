# Review 19: adapters to run the models of prolfqua (>= 1.9.5) and the usage test of prophosqua (0.3.0) on the site and
# protein summaries of a DiffPTM experiment.
#   prolfqua_dea(): one linear model per feature (prolfqua facade "lm": lm fit, contrasts, empirical-Bayes moderation of
#     the variances), as prophosqua's input analyses of the sites and of the proteins.
#   prophosqua_test_diff(): prophosqua's .test_diff_diff() (R/test_diff_diff.R, MIT licence, copied): difference of the
#     two log2 fold changes, SE = sqrt(se_site^2 + se_protein^2), Welch-Satterthwaite degrees of freedom, BH per contrast.
prolfqua_dea <- function(M, group, contrasts, mixture = NULL) {
  stopifnot(requireNamespace("prolfqua", quietly = TRUE))
  cfg <- prolfqua::sim_lfq_data_protein_config(n_proteins = 3, seed = 1)$config$clone(deep = TRUE)
  long <- data.frame(sample = rep(colnames(M), each = nrow(M)), sampleName = rep(colnames(M), each = nrow(M)),
                     group_ = rep(as.character(group), each = nrow(M)), protein_Id = rep(rownames(M), ncol(M)),
                     abundance = as.vector(M), qValue = 0, nrPeptides = 1, stringsAsFactors = FALSE)
  f <- "~ group_"
  if (!is.null(mixture) && length(unique(mixture)) > 1) { long$mixture_ <- rep(paste0("m", mixture), each = nrow(M)); cfg$factors[["mixture_"]] <- "mixture"
    cfg$factor_depth <- 2; f <- "~ group_ + mixture_" }
  lfq <- prolfqua::LFQData$new(tibble::as_tibble(long), cfg); lfq$rename_response("transformedIntensity")
  ctr <- stats::setNames(paste0("group_", contrasts$group1, " - group_", contrasts$group2), contrasts$name)
  fa <- prolfqua::build_contrast_analysis(lfq, f, ctr, method = "lm")
  r <- as.data.frame(fa$get_contrasts())
  data.table::data.table(feature_id = r$protein_Id, contrast = r$contrast, diff = r$diff, std.error = r$std.error, df = r$df,
                         std.error.unmoderated = r$std.error.unmoderated, df.unmoderated = r$df.unmoderated, p.value = r$p.value)
}
prophosqua_test_diff <- function(site, protein, site_to_protein, variant = c("moderated", "unmoderated")) {
  variant <- match.arg(variant); se <- if (variant == "moderated") "std.error" else "std.error.unmoderated"; df <- if (variant == "moderated") "df" else "df.unmoderated"
  s <- data.table::copy(site); s[, protein := site_to_protein[feature_id]]
  m <- merge(s[!is.na(protein) & nzchar(protein)], protein, by.x = c("protein", "contrast"), by.y = c("feature_id", "contrast"), suffixes = c(".site", ".protein"))
  se_a <- m[[paste0(se, ".site")]]; se_b <- m[[paste0(se, ".protein")]]; df_a <- m[[paste0(df, ".site")]]; df_b <- m[[paste0(df, ".protein")]]
  m[, `:=`(diff_diff = diff.site - diff.protein, SE_I = sqrt(se_a^2 + se_b^2), df_I = (se_a^2 + se_b^2)^2 / (se_a^4 / df_a + se_b^4 / df_b))]
  m[, tstatistic_I := diff_diff / SE_I]
  if (variant == "unmoderated") { bad <- !(is.finite(df_a) & df_a > 0 & is.finite(df_b) & df_b > 0); m[bad, `:=`(df_I = NA_real_, tstatistic_I = NA_real_)] }
  m[, pValue_I := 2 * stats::pt(abs(tstatistic_I), df_I, lower.tail = FALSE)]
  m[, FDR_I := stats::p.adjust(pValue_I, "BH"), by = contrast]
  m[, .(feature_id, analysis = "ptm_DPU", contrast, log2FC = diff_diff, se = SE_I, df = df_I, statistic = tstatistic_I, pvalue = pValue_I, adj_pvalue = FDR_I)]
}
