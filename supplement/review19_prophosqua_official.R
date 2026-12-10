# DiffPTM article: prophosqua's usage test on official installations of prolfqua and prophosqua (R >= 4.6).
#
# What it does
#   1. installs prolfqua and prophosqua from GitHub if they are missing (with their CRAN / Bioconductor dependencies);
#   2. for 120 simulated datasets of the article (60 of the main benchmark, 60 with heterogeneous site variances) and
#      for the Atg16l1 data, fits the sites and the proteins with prolfqua's linear model with moderation
#      (build_contrast_analysis(method = "lm")) and applies prophosqua::test_diff() (moderated and unmoderated);
#   3. writes the results, and a comparison with the numbers of the article's Supplementary Note 12, in
#      the folder results_prophosqua/.
# How to run it: put this file and the three inputs_*.rds files in one folder, then, in a terminal opened in that
#   folder:   Rscript run_prophosqua_check.R        (or, in R / RStudio: setwd("<that folder>"); source("run_prophosqua_check.R"))
# Duration: 10-20 min for the installations, then about 30-60 min. It can be interrupted and restarted: finished
#   datasets are kept. Nothing outside this folder and the R library is written.
# Send back (or leave in place): the folder results_prophosqua/.

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600)
test_mode <- nzchar(Sys.getenv("PROPHOSQUA_CHECK_TEST"))
if (getRversion() < "4.6" && !test_mode)
  stop("This check needs R >= 4.6 (prolfqua requires it); this is R ", getRversion(), ". Install the current R from https://cran.r-project.org and run again.")
here <- getwd(); out <- file.path(here, "results_prophosqua"); dir.create(file.path(out, "datasets"), recursive = TRUE, showWarnings = FALSE)
for (f in c("inputs_grid.rds", "inputs_site_var_hetero.rds", "inputs_atg16l1.rds"))
  if (!file.exists(f)) stop("File ", f, " not found in ", here, ": start R in the folder that holds the inputs.")
logf <- file.path(out, "log.txt"); say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S "), ...); message(m); cat(m, "\n", file = logf, append = TRUE) }

# ---- 1. installation ----------------------------------------------------------------------------------------
need <- function(p) !requireNamespace(p, quietly = TRUE)
if (!test_mode) {
  for (p in c("remotes", "BiocManager", "data.table", "dplyr", "tibble")) if (need(p)) install.packages(p)
  options(repos = BiocManager::repositories())
  if (need("prolfqua")) { say("installing prolfqua");
    try(remotes::install_github("fgcz/prolfqua", upgrade = "never", build_vignettes = FALSE), silent = TRUE)
    if (need("prolfqua")) remotes::install_github("wolski/prolfqua", upgrade = "never", build_vignettes = FALSE) }
  if (need("prophosqua")) { say("installing prophosqua (many dependencies; a failure here is handled below)")
    try(remotes::install_github("prolfqua/prophosqua", upgrade = "never", build_vignettes = FALSE)) }
}
if (need("prolfqua")) stop("prolfqua could not be installed; see the messages above.")
suppressPackageStartupMessages(library(data.table))
if (!need("prophosqua")) { test_diff <- prophosqua::test_diff; how <- paste("prophosqua", packageVersion("prophosqua"), "installed: prophosqua::test_diff()")
} else {   # prophosqua not installable: its test function is read from its GitHub repository (same code, not installed)
  say("prophosqua is not installed: reading R/test_diff_diff.R from github.com/prolfqua/prophosqua")
  src <- Sys.getenv("PROPHOSQUA_TEST_DIFF_FILE", "https://raw.githubusercontent.com/prolfqua/prophosqua/main/R/test_diff_diff.R")
  env <- new.env(); env$.require_columns <- function(data, required, label) { m <- setdiff(required, names(data)); if (length(m)) stop(label, " is missing column(s): ", paste(m, collapse = ", ")) }
  env$.data <- rlang::.data; env$pt <- stats::pt; env$p.adjust <- stats::p.adjust
  eval(parse(text = readLines(src)), envir = env); test_diff <- env$test_diff
  how <- "prophosqua not installed: test_diff() read from R/test_diff_diff.R of github.com/prolfqua/prophosqua (main branch)"
}
say("R ", as.character(getRversion()), "; prolfqua ", as.character(packageVersion("prolfqua")), "; ", how)

# ---- 2. functions -------------------------------------------------------------------------------------------
q <- function(e) suppressWarnings(suppressMessages(e))
# one linear model per feature with prolfqua (facade "lm": lm, contrasts, moderated and unmoderated standard errors)
prolfqua_dea <- function(M, group, contrasts, mixture = NULL) {
  cfg <- prolfqua::sim_lfq_data_protein_config(n_proteins = 3, seed = 1)$config$clone(deep = TRUE)
  long <- data.frame(sample = rep(colnames(M), each = nrow(M)), sampleName = rep(colnames(M), each = nrow(M)),
                     group_ = rep(as.character(group), each = nrow(M)), protein_Id = rep(rownames(M), ncol(M)),
                     abundance = as.vector(M), qValue = 0, nrPeptides = 1, stringsAsFactors = FALSE)
  f <- "~ group_"
  if (!is.null(mixture) && length(unique(mixture)) > 1) { long$mixture_ <- rep(paste0("m", mixture), each = nrow(M)); cfg$factors[["mixture_"]] <- "mixture"
    cfg$factor_depth <- 2; f <- "~ group_ + mixture_" }
  lfq <- prolfqua::LFQData$new(tibble::as_tibble(long), cfg); lfq$rename_response("transformedIntensity")
  ctr <- stats::setNames(paste0("group_", contrasts$group1, " - group_", contrasts$group2), contrasts$name)
  as.data.frame(prolfqua::build_contrast_analysis(lfq, f, ctr, method = "lm")$get_contrasts())
}
# prophosqua's usage test: site results joined to the results of their protein
usage <- function(S, P, site_to_protein, variant) {
  S$site_Id <- S$protein_Id; S$protein_Id <- unname(site_to_protein[S$site_Id]); S <- S[!is.na(S$protein_Id) & nzchar(S$protein_Id), ]
  keep <- c("protein_Id", "contrast", "diff", "std.error", "df", "std.error.unmoderated", "df.unmoderated")
  r <- as.data.frame(test_diff(S[, c("site_Id", keep)], P[, keep], join_column = c("protein_Id", "contrast"), variant = variant))
  data.frame(feature_id = r$site_Id, contrast = r$contrast, log2FC = r$diff_diff, se = r$SE_I, df = r$df_I, pvalue = r$pValue_I, adj_pvalue = r$FDR_I)
}

# ---- 3. simulated datasets ----------------------------------------------------------------------------------
sets <- c(readRDS("inputs_grid.rds"), readRDS("inputs_site_var_hetero.rds")); if (test_mode) sets <- sets[c(1, 61)]
res <- list()
for (k in seq_along(sets)) { d <- sets[[k]]; f <- file.path(out, "datasets", paste0(d$id, ".rds"))
  if (!file.exists(f)) {
    S <- q(prolfqua_dea(d$site, d$group_site, d$contrasts)); P <- q(prolfqua_dea(d$protein, d$group_protein, d$contrasts))
    one <- do.call(rbind, lapply(c("moderated", "unmoderated"), function(v) { u <- usage(S, P, d$site_to_protein, v); u <- merge(u, d$truth, by = "feature_id", all.y = TRUE)
      called <- !is.na(u$adj_pvalue) & u$adj_pvalue < 0.05; pos <- u$positive == 1
      data.frame(id = d$id, scenario = d$scenario, n_rep = d$n_rep, rho = d$rho, seed = d$seed, method = paste0("prophosqua_", v), n_tested = sum(!is.na(u$pvalue)), n_called = sum(called),
                 observed_fdr = if (sum(called)) sum(called & !pos) / sum(called) else 0, sensitivity = sum(called & pos) / sum(pos)) }))
    ref <- d$reference[match(one$method, d$reference$method), c("n_tested", "n_called", "observed_fdr", "sensitivity")]; names(ref) <- paste0("article_", names(ref))
    saveRDS(cbind(one, ref), f); say("dataset ", k, " of ", length(sets), ": ", d$id)
  }
  res[[k]] <- readRDS(f) }
R <- rbindlist(res); R[is.na(article_observed_fdr), article_observed_fdr := 0]; fwrite(R, file.path(out, "simulations_per_dataset.tsv"), sep = "\t")
S <- R[, .(datasets = .N, mean_fdp = mean(observed_fdr), sensitivity = mean(sensitivity), article_mean_fdp = mean(article_observed_fdr), article_sensitivity = mean(article_sensitivity),
           datasets_with_identical_calls = sum(n_called == article_n_called & n_tested == article_n_tested), max_abs_difference_in_calls = max(abs(n_called - article_n_called))), by = .(scenario, method)]
fwrite(S, file.path(out, "simulations_summary.tsv"), sep = "\t"); print(S)

# ---- 4. Atg16l1 ---------------------------------------------------------------------------------------------
a <- readRDS("inputs_atg16l1.rds")
if (test_mode) { i <- seq_len(600); a$site <- a$site[i, ]; a$protein <- a$protein[rownames(a$protein) %in% a$site_to_protein[rownames(a$site)], ] }
say("Atg16l1: prolfqua fits of ", nrow(a$site), " sites and ", nrow(a$protein), " proteins (several minutes)")
S <- q(prolfqua_dea(a$site, a$group_site, a$contrasts, a$mixture_site)); P <- q(prolfqua_dea(a$protein, a$group_protein, a$contrasts, a$mixture_protein))
A <- rbindlist(lapply(c("moderated", "unmoderated"), function(v) { u <- as.data.table(usage(S, P, a$site_to_protein, v))
  u <- merge(u[!is.na(pvalue)], as.data.table(a$common), by = c("feature_id", "contrast")); u[, adj := p.adjust(pvalue, "BH"), by = contrast]
  u[, .(variant = v, sites = .N, calls = sum(adj < 0.05)), by = contrast] }))
ref <- as.data.table(a$reference); ref[, variant := ifelse(grepl("unmoderated", form), "unmoderated", "moderated")]
A <- merge(A, ref[, .(contrast, variant, article_calls = calls)], by = c("contrast", "variant"), all.x = TRUE)
fwrite(A, file.path(out, "atg16l1_calls.tsv"), sep = "\t"); print(A)
writeLines(c(how, "", capture.output(sessionInfo())), file.path(out, "session_info.txt"))
say("Finished. Results are in ", out)
