# Review 17 (specific comment 7): does the feature filter (observed in >= 2 samples of at least one condition) select
# features in a condition-dependent way that changes the usage calls? The Atg16l1 import is repeated with a symmetric
# filter (>= 2 observed values in every condition), and the per-site model is refitted for the four contrasts; calls
# are compared on the sites tested in both analyses. (The paired forms already require >= 2 complete pairs in each
# group of a contrast, so the filter mainly changes the features used for the normalisation factors.)
# Usage: Rscript scripts/review17_filter_check.R <DiffPTM package> <Atg16l1 PTM_example folder>
args <- commandArgs(TRUE); suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(args[1], quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
src <- readLines("scripts/real_atg16l1.R"); i1 <- grep("^x <- filter_min_observed", src)
env <- new.env(); env$d <- args[2]; eval(parse(text = src[grep("^s <- fread", src):(i1 - 1)]), envir = env); x0 <- env$x
z <- readRDS("results/real/atg16l1_results.rds"); ctr <- z$ctr
fit <- function(in_all) { x <- filter_min_observed(x0, min_n = 2, in_all_groups = in_all); x <- q(normalise(x, method = "global_median"))
  x <- q(match_ptm_to_protein(x, "id")); r <- as.data.table(q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")))[!is.na(pvalue)]
  list(r = r, n_sites = nrow(x$ptm$intensity), n_prot = nrow(x$protein$intensity)) }
A <- fit(FALSE); B <- fit(TRUE)
m <- merge(A$r[, .(feature_id, contrast, adj_a = adj_pvalue, fc_a = log2FC)], B$r[, .(feature_id, contrast, adj_b = adj_pvalue, fc_b = log2FC)], by = c("feature_id", "contrast"))
S <- m[, .(sites_tested_both = .N, calls_one_condition_filter = sum(adj_a < 0.05), calls_every_condition_filter = sum(adj_b < 0.05),
           calls_both = sum(adj_a < 0.05 & adj_b < 0.05), max_abs_fc_difference = max(abs(fc_a - fc_b)), median_abs_fc_difference = median(abs(fc_a - fc_b))), by = contrast]
S <- cbind(S, sites_kept_one_condition = A$n_sites, sites_kept_every_condition = B$n_sites, proteins_kept_one = A$n_prot, proteins_kept_every = B$n_prot,
           tested_one_condition = A$r[, .N, by = contrast]$N, tested_every_condition = B$r[, .N, by = contrast]$N)
dir.create("results/review17", showWarnings = FALSE); fwrite(S, "results/review17/filter_check.tsv", sep = "\t"); print(S)
