# Review 26: adapters to run the correct-first (correct-then-model) analysis of prophosqua 0.3.0 on the site and protein
# summaries of a DiffPTM experiment, with prolfqua (>= 1.9.5).
# prophosqua's compute_cf_dea() reads the output folders of its pipeline; its statistics are two internal steps
# (R/compute_cf_dea.R, MIT licence), reproduced here on data in memory:
#   .cf_corrected(): corrected value = site - protein of the same sample + median observed protein abundance of the sample;
#   .cf_fit():       one linear model per site on the corrected values, prolfqua's "lm_impute" (least squares, moderated
#                    variances; a site whose model cannot be fitted, or with fewer than two residual degrees of freedom,
#                    is refitted with its missing values at a limit of detection, here the lower quartile of the values
#                    seen once in a group, as in prophosqua).
# Two variants, as in prophosqua: the correction with the observed protein values, and with protein values whose missing
# cells are filled by the predictions of the protein's own lm_impute model (prolfqua::impute_from_model(), what
# prolfquapp stores as "imputedData"); prophosqua reports the second.
# prophosqua_cf_fit() is prophosqua's .cf_fit() copied without change; where prophosqua is installed, the scripts call
# prophosqua:::.cf_fit() itself (argument official = TRUE).
prolfqua_long <- function(M, group, mixture = NULL, key = "site", response = "abundance") {
  long <- data.frame(sample = rep(colnames(M), each = nrow(M)), sampleName = rep(colnames(M), each = nrow(M)),
                     group_ = rep(as.character(group), each = nrow(M)), id = rep(rownames(M), ncol(M)), value = as.vector(M), stringsAsFactors = FALSE)
  names(long)[names(long) == "id"] <- key; names(long)[names(long) == "value"] <- response
  f <- "~ group_"
  if (!is.null(mixture) && !all(is.na(mixture)) && length(unique(mixture)) > 1) { long$mixture_ <- rep(paste0("m", mixture), each = nrow(M)); f <- "~ group_ + mixture_" }
  list(long = long, formula = f)
}
prolfqua_lfqdata <- function(M, group, mixture = NULL, key = "site", response = "abundance") {
  stopifnot(requireNamespace("prolfqua", quietly = TRUE))
  pl <- prolfqua_long(M, group, mixture, key, response)
  pl$long$qValue <- 0; pl$long$nrPeptides <- 1
  cfg <- prolfqua::AnalysisConfiguration$new()
  cfg$file_name <- "sample"; cfg$nr_children <- "nrPeptides"; cfg$hierarchy[[key]] <- key
  cfg$factors <- if ("mixture_" %in% names(pl$long)) list(group_ = "group_", mixture_ = "mixture_") else list(group_ = "group_")
  cfg$factor_depth <- length(cfg$factors)
  cfg$set_response(response)
  list(lfq = prolfqua::LFQData$new(prolfqua::setup_analysis(tibble::as_tibble(pl$long), cfg), cfg), formula = pl$formula, config = cfg)
}
prolfqua_contrasts <- function(contrasts) stats::setNames(paste0("group_", contrasts$group1, " - group_", contrasts$group2), contrasts$name)

# prophosqua 0.3.0, R/compute_cf_dea.R, .cf_fit(): copied without change
prophosqua_cf_fit <- function(corrected, site_info, contrasts, modelstr) {
  ptm_data <- corrected$ptm_data
  lod <- prolfqua::MissingHelpers$new(ptm_data$data_long(), ptm_data$get_config(), prob = 0.25)$get_lod()
  facade <- prolfqua::ContrastsLMImputeFacade$new(ptm_data, modelstr, contrasts, lod = lod, weights = NULL)
  ctr_df <- facade$get_contrasts()
  results <- ctr_df |>
    dplyr::left_join(dplyr::select(site_info, -"protein_Id"), by = "site") |>
    dplyr::rename(diff.site = "diff", FDR.site = "FDR", statistic.site = "statistic") |>
    dplyr::left_join(corrected$n_protein_imputed, by = "site")
  stopifnot("no site-contrast pair could be estimated" = nrow(results) > 0)
  list(results = results, ptm_data = ptm_data, contrasts = contrasts, wide_data = corrected$wide_data, wide_annotation = corrected$wide_annotation,
       model_counts = dplyr::summarize(dplyr::group_by(results, .data$estimate_type), Site_contrast_pairs = dplyr::n()),
       n_before = nrow(results), n_protein_measurements = corrected$n_protein_measurements, n_site_measurements = corrected$n_site_measurements,
       n_merged_measurements = corrected$n_merged_measurements, n_models = nrow(facade$model$model_df), n_site_contrast = nrow(ctr_df))
}

# protein values with missing cells filled by the protein's own lm_impute model (prolfquapp's "imputedData")
prolfqua_impute_proteins <- function(P, group, contrasts, mixture = NULL) {
  pl <- prolfqua_lfqdata(P, group, mixture, key = "protein_Id")
  fa <- prolfqua::ContrastsLMImputeFacade$new(pl$lfq, pl$formula, prolfqua_contrasts(contrasts))
  filled <- prolfqua::impute_from_model(fa$model, fa$.lfqdata)
  W <- filled$lfqdata$data_wide(as.matrix = TRUE)$data
  out <- matrix(NA_real_, nrow(P), ncol(P), dimnames = dimnames(P)); r <- intersect(rownames(P), rownames(W)); out[r, ] <- W[r, colnames(P), drop = FALSE]
  attr(out, "route") <- table(filled$summary$route); out
}

# x: DiffPTM experiment after match_ptm_to_protein(); the site and protein assays have the same sample names
prophosqua_cf <- function(x, contrasts, protein = c("observed", "imputed"), official = FALSE) {
  protein <- match.arg(protein)
  S <- x$ptm$intensity; P <- x$protein$intensity; stopifnot(setequal(colnames(S), colnames(P)))
  matched <- strsplit(x$ptm$meta$matched_protein, ";", fixed = TRUE)
  Puse <- if (protein == "imputed") prolfqua_impute_proteins(P, groups_of(x, "protein"), contrasts, x$annotation$protein$mixture) else P
  Pm <- t(vapply(matched, function(id) { id <- id[id %in% rownames(Puse)]; if (!length(id)) return(rep(NA_real_, ncol(Puse)))
    if (length(id) == 1) Puse[id, ] else colMeans(Puse[id, , drop = FALSE], na.rm = TRUE) }, numeric(ncol(Puse))))
  Pm[is.nan(Pm)] <- NA_real_; dimnames(Pm) <- list(rownames(S), colnames(Puse)); Pm <- Pm[, colnames(S), drop = FALSE]
  Pobs <- x$ptm$protein_intensity[, colnames(S), drop = FALSE]
  med <- apply(P, 2, stats::median, na.rm = TRUE)[colnames(S)]                 # median observed protein abundance of each sample
  U <- S - Pm + matrix(med, nrow(S), ncol(S), byrow = TRUE)
  keep <- rowSums(!is.na(U)) > 0; U <- U[keep, , drop = FALSE]
  pl <- prolfqua_lfqdata(U, groups_of(x, "ptm"), x$annotation$ptm$mixture, key = "site", response = "ptm_usage")
  n_imp <- data.frame(site = rownames(U), n_protein_imputed = rowSums(!is.na(U) & is.na(Pobs[keep, , drop = FALSE])))
  corrected <- list(ptm_data = pl$lfq, n_protein_imputed = n_imp)
  site_info <- data.frame(site = rownames(U), protein_Id = x$ptm$meta$matched_protein[keep], stringsAsFactors = FALSE)
  fit <- if (official) get(".cf_fit", asNamespace("prophosqua")) else prophosqua_cf_fit
  r <- as.data.frame(fit(corrected, site_info, prolfqua_contrasts(contrasts), pl$formula)$results)
  data.frame(feature_id = r$site, analysis = "ptm_DPU", contrast = r$contrast, log2FC = r$diff.site, se = r$std.error, df = r$df, statistic = r$statistic.site,
             pvalue = r$p.value, adj_pvalue = r$FDR.site, estimate_type = r$estimate_type, n_protein_imputed = r$n_protein_imputed, stringsAsFactors = FALSE)
}
