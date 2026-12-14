# DiffPTM article: the correct-first analysis of prophosqua on official installations of prolfqua and prophosqua (R >= 4.6).
#
# What it does
#   1. installs prolfqua and prophosqua from GitHub if they are missing (as the earlier check, run_prophosqua_check.R);
#   2. for the same 120 simulated datasets (60 of the main benchmark, 60 with heterogeneous site variances) and for the
#      Atg16l1 data, computes prophosqua's correct-first analysis in its two variants (correction with the observed
#      protein values; with the protein values imputed by prolfqua, the variant prophosqua reports):
#        corrected value = site - protein of the same sample + median observed protein abundance of the sample,
#        then prophosqua's own fitting function, prophosqua:::.cf_fit() (prolfqua "lm_impute" with its limit of detection);
#   3. writes the results, and a comparison with the numbers of the article, in the folder results_prophosqua_cf/.
# How to run it: put this file and reference_cf.rds in the folder that already holds the three inputs_*.rds files of
#   the earlier check (DiffPTMZ\prophosqua_check), then, in a terminal opened in that folder:
#       Rscript run_prophosqua_cf_check.R      (or, in R / RStudio: setwd("<that folder>"); source("run_prophosqua_cf_check.R"))
# Duration: about 30-60 min (no installation if the earlier check was run on this computer). It can be interrupted and
#   restarted: finished datasets are kept. Nothing outside this folder and the R library is written.
# Send back (or leave in place): the folder results_prophosqua_cf/.

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600)
test_mode <- nzchar(Sys.getenv("PROPHOSQUA_CHECK_TEST"))
if (getRversion() < "4.6" && !test_mode)
  stop("This check needs R >= 4.6 (prolfqua requires it); this is R ", getRversion(), ". Install the current R from https://cran.r-project.org and run again.")
here <- getwd(); out <- file.path(here, "results_prophosqua_cf"); dir.create(file.path(out, "datasets"), recursive = TRUE, showWarnings = FALSE)
for (f in c("inputs_grid.rds", "inputs_site_var_hetero.rds", "inputs_atg16l1.rds"))
  if (!file.exists(f)) stop("File ", f, " not found in ", here, ": start R in the folder that holds the inputs.")
logf <- file.path(out, "log.txt"); say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S "), ...); message(m); cat(m, "\n", file = logf, append = TRUE) }

# ---- 1. installation ----------------------------------------------------------------------------------------
need <- function(p) !requireNamespace(p, quietly = TRUE)
if (!test_mode) {
  for (p in c("remotes", "BiocManager", "data.table", "dplyr", "tibble")) if (need(p)) install.packages(p)
  options(repos = BiocManager::repositories())
  if (need("prolfqua")) { say("installing prolfqua")
    try(remotes::install_github("fgcz/prolfqua", upgrade = "never", build_vignettes = FALSE), silent = TRUE)
    if (need("prolfqua")) remotes::install_github("wolski/prolfqua", upgrade = "never", build_vignettes = FALSE) }
  if (need("prophosqua")) { say("installing prophosqua (many dependencies; a failure here is handled below)")
    try(remotes::install_github("prolfqua/prophosqua", upgrade = "never", build_vignettes = FALSE)) }
}
if (need("prolfqua")) stop("prolfqua could not be installed; see the messages above.")
suppressPackageStartupMessages(library(data.table))
# prophosqua's fitting function, copied from R/compute_cf_dea.R of prophosqua 0.3.0 (used if prophosqua:::.cf_fit() is not available or fails)
cf_fit_copy <- function(corrected, site_info, contrasts, modelstr) {
  ptm_data <- corrected$ptm_data
  lod <- prolfqua::MissingHelpers$new(ptm_data$data_long(), ptm_data$get_config(), prob = 0.25)$get_lod()
  facade <- prolfqua::ContrastsLMImputeFacade$new(ptm_data, modelstr, contrasts, lod = lod, weights = NULL)
  ctr_df <- facade$get_contrasts()
  results <- ctr_df |>
    dplyr::left_join(dplyr::select(site_info, -"protein_Id"), by = "site") |>
    dplyr::rename(diff.site = "diff", FDR.site = "FDR", statistic.site = "statistic") |>
    dplyr::left_join(corrected$n_protein_imputed, by = "site")
  list(results = results)
}
cf_fit_official <- if (!need("prophosqua")) tryCatch(get(".cf_fit", asNamespace("prophosqua")), error = function(e) NULL) else NULL
how <- if (!is.null(cf_fit_official)) paste("prophosqua", packageVersion("prophosqua"), "installed: prophosqua:::.cf_fit()") else
  "prophosqua:::.cf_fit() not available: copy of .cf_fit() of prophosqua 0.3.0 (R/compute_cf_dea.R)"
cf_fit <- function(...) {
  if (!is.null(cf_fit_official)) { r <- tryCatch(cf_fit_official(...), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    how <<- paste0("prophosqua:::.cf_fit() failed (", conditionMessage(r), "): copy of .cf_fit() of prophosqua 0.3.0 used instead"); say(how); cf_fit_official <<- NULL }
  cf_fit_copy(...)
}
say("R ", as.character(getRversion()), "; prolfqua ", as.character(packageVersion("prolfqua")), "; ", how)

# ---- 2. functions -------------------------------------------------------------------------------------------
q <- function(e) suppressWarnings(suppressMessages(e))
lfqdata <- function(M, group, mixture = NULL, key = "site", response = "abundance") {
  long <- data.frame(sample = rep(colnames(M), each = nrow(M)), sampleName = rep(colnames(M), each = nrow(M)),
                     group_ = rep(as.character(group), each = nrow(M)), id = rep(rownames(M), ncol(M)), value = as.vector(M), stringsAsFactors = FALSE)
  names(long)[names(long) == "id"] <- key; names(long)[names(long) == "value"] <- response
  f <- "~ group_"
  if (!is.null(mixture) && !all(is.na(mixture)) && length(unique(mixture)) > 1) { long$mixture_ <- rep(paste0("m", mixture), each = nrow(M)); f <- "~ group_ + mixture_" }
  long$qValue <- 0; long$nrPeptides <- 1
  cfg <- prolfqua::AnalysisConfiguration$new()
  cfg$file_name <- "sample"; cfg$nr_children <- "nrPeptides"; cfg$hierarchy[[key]] <- key
  cfg$factors <- if ("mixture_" %in% names(long)) list(group_ = "group_", mixture_ = "mixture_") else list(group_ = "group_")
  cfg$factor_depth <- length(cfg$factors); cfg$set_response(response)
  list(lfq = prolfqua::LFQData$new(prolfqua::setup_analysis(tibble::as_tibble(long), cfg), cfg), formula = f)
}
pq_contrasts <- function(contrasts) stats::setNames(paste0("group_", contrasts$group1, " - group_", contrasts$group2), contrasts$name)
# protein values with missing cells filled by the protein's own lm_impute model (what prolfquapp stores as "imputedData")
impute_proteins <- function(P, group, contrasts, mixture = NULL) {
  pl <- lfqdata(P, group, mixture, key = "protein_Id")
  fa <- prolfqua::ContrastsLMImputeFacade$new(pl$lfq, pl$formula, pq_contrasts(contrasts))
  W <- prolfqua::impute_from_model(fa$model, fa$.lfqdata)$lfqdata$data_wide(as.matrix = TRUE)$data
  o <- matrix(NA_real_, nrow(P), ncol(P), dimnames = dimnames(P)); r <- intersect(rownames(P), rownames(W)); o[r, ] <- W[r, colnames(P), drop = FALSE]; o
}
correct_first <- function(S, P, gS, gP, contrasts, site_to_protein, mixS = NULL, mixP = NULL, protein = c("observed", "imputed")) {
  protein <- match.arg(protein); stopifnot(setequal(colnames(S), colnames(P)))
  matched <- strsplit(unname(site_to_protein[rownames(S)]), ";", fixed = TRUE)
  rowsof <- function(M) { o <- t(vapply(matched, function(id) { id <- id[!is.na(id) & id %in% rownames(M)]; if (!length(id)) return(rep(NA_real_, ncol(M)))
    if (length(id) == 1) M[id, ] else colMeans(M[id, , drop = FALSE], na.rm = TRUE) }, numeric(ncol(M)))); o[is.nan(o)] <- NA_real_
    dimnames(o) <- list(rownames(S), colnames(M)); o[, colnames(S), drop = FALSE] }
  Pobs <- rowsof(P); Pm <- if (protein == "imputed") rowsof(impute_proteins(P, gP, contrasts, mixP)) else Pobs
  med <- apply(P, 2, stats::median, na.rm = TRUE)[colnames(S)]
  U <- S - Pm + matrix(med, nrow(S), ncol(S), byrow = TRUE); keep <- rowSums(!is.na(U)) > 0; U <- U[keep, , drop = FALSE]
  pl <- lfqdata(U, gS, mixS, key = "site", response = "ptm_usage")
  corrected <- list(ptm_data = pl$lfq, n_protein_imputed = data.frame(site = rownames(U), n_protein_imputed = rowSums(!is.na(U) & is.na(Pobs[keep, , drop = FALSE]))))
  site_info <- data.frame(site = rownames(U), protein_Id = unname(site_to_protein[rownames(U)]), stringsAsFactors = FALSE)
  r <- as.data.frame(cf_fit(corrected, site_info, pq_contrasts(contrasts), pl$formula)$results)
  data.frame(feature_id = r$site, contrast = r$contrast, log2FC = r$diff.site, se = r$std.error, df = r$df, pvalue = r$p.value, adj_pvalue = r$FDR.site, estimate_type = r$estimate_type)
}
variants <- c(observed = "prophosqua_cf_observed_protein", imputed = "prophosqua_cf_imputed_protein")
reference <- if (file.exists("reference_cf.rds")) readRDS("reference_cf.rds") else NULL

# ---- 3. simulated datasets ----------------------------------------------------------------------------------
sets <- c(readRDS("inputs_grid.rds"), readRDS("inputs_site_var_hetero.rds")); if (test_mode && nzchar(Sys.getenv("PROPHOSQUA_CHECK_FEW"))) sets <- sets[c(1, 61)]
res <- list()
for (k in seq_along(sets)) { d <- sets[[k]]; f <- file.path(out, "datasets", paste0(d$id, ".rds"))
  if (!file.exists(f)) {
    one <- do.call(rbind, lapply(names(variants), function(v) { u <- q(correct_first(d$site, d$protein, d$group_site, d$group_protein, d$contrasts, d$site_to_protein, protein = v))
      u <- merge(u, d$truth, by = "feature_id", all.y = TRUE); called <- !is.na(u$adj_pvalue) & u$adj_pvalue < 0.05; pos <- u$positive == 1
      data.frame(id = d$id, scenario = d$scenario, n_rep = d$n_rep, rho = d$rho, seed = d$seed, method = variants[[v]], n_tested = sum(!is.na(u$pvalue)), n_called = sum(called),
                 n_refit_at_lod = sum(!is.na(u$pvalue) & u$estimate_type != "observed"), observed_fdr = if (sum(called)) sum(called & !pos) / sum(called) else 0, sensitivity = sum(called & pos) / sum(pos)) }))
    saveRDS(one, f); say("dataset ", k, " of ", length(sets), ": ", d$id)
  }
  res[[k]] <- readRDS(f) }
R <- rbindlist(res); fwrite(R, file.path(out, "simulations_per_dataset.tsv"), sep = "\t")
if (!is.null(reference)) { ref <- as.data.table(reference$simulations); setnames(ref, c("n_tested", "n_called", "n_refit_at_lod", "observed_fdr", "sensitivity"), paste0("article_", c("n_tested", "n_called", "n_refit_at_lod", "observed_fdr", "sensitivity")))
  R <- merge(R, ref[, c("id", "method", grep("^article_", names(ref), value = TRUE)), with = FALSE], by = c("id", "method"), all.x = TRUE)
  S <- R[, .(datasets = .N, mean_fdp = mean(observed_fdr), sensitivity = mean(sensitivity), article_mean_fdp = mean(article_observed_fdr), article_sensitivity = mean(article_sensitivity),
             datasets_with_identical_calls = sum(n_called == article_n_called & n_tested == article_n_tested), max_abs_difference_in_calls = max(abs(n_called - article_n_called))), by = .(scenario, method)]
} else S <- R[, .(datasets = .N, mean_fdp = mean(observed_fdr), sensitivity = mean(sensitivity)), by = .(scenario, method)]
fwrite(R, file.path(out, "simulations_per_dataset.tsv"), sep = "\t"); fwrite(S, file.path(out, "simulations_summary.tsv"), sep = "\t"); print(S)

# ---- 4. Atg16l1 ---------------------------------------------------------------------------------------------
a <- readRDS("inputs_atg16l1.rds")
if (test_mode && nzchar(Sys.getenv("PROPHOSQUA_CHECK_FEW"))) { i <- seq_len(600); a$site <- a$site[i, ]; a$protein <- a$protein[rownames(a$protein) %in% a$site_to_protein[rownames(a$site)], ] }
A <- rbindlist(lapply(names(variants), function(v) { f <- file.path(out, paste0("atg16l1_", v, ".rds"))
  if (!file.exists(f)) { say("Atg16l1, ", v, " protein values: ", nrow(a$site), " sites (several minutes)")
    saveRDS(q(correct_first(a$site, a$protein, a$group_site, a$group_protein, a$contrasts, a$site_to_protein, a$mixture_site, a$mixture_protein, v)), f) }
  u <- as.data.table(readRDS(f)); u <- merge(u[!is.na(pvalue)], as.data.table(a$common), by = c("feature_id", "contrast")); u[, adj := p.adjust(pvalue, "BH"), by = contrast]
  u[, .(method = variants[[v]], sites = .N, calls = sum(adj < 0.05)), by = contrast] }))
if (!is.null(reference)) A <- merge(A, as.data.table(reference$atg16l1)[, .(contrast, method, article_sites = sites, article_calls = calls)], by = c("contrast", "method"), all.x = TRUE)
fwrite(A, file.path(out, "atg16l1_calls.tsv"), sep = "\t"); print(A)
writeLines(c(how, "", capture.output(sessionInfo())), file.path(out, "session_info.txt"))
say("Finished. Results are in ", out)
