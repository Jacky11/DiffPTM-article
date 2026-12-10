# Review 18 (point 4): prophosqua's usage test. prophosqua 0.3.0 (github.com/prolfqua/prophosqua, MIT licence) computes
# differential usage from two separate differential-expression analyses, of the sites and of the proteins (prolfqua),
# as model-then-correct: difference of the two log2 fold changes, standard error sqrt(se_site^2 + se_protein^2) and
# Welch-Satterthwaite degrees of freedom, from the moderated pairs (function test_diff(), variant "moderated"; the
# unmoderated variant uses the pre-moderation pairs). prolfqua and its dependencies could not be installed in our
# environment, so its test_diff() formula is applied here to limma fits of the sites and of the proteins (moderated, and
# unmoderated): a component comparison of prophosqua's model-then-correct form, not of its workflow.
# Part A: main-benchmark datasets (20 % missing PTM values, MCAR share 0.5; rho_bio 0, 0.5, 0.9; 3 and 5 samples; 10
# seeds, regenerated as in run_review4_sims.R) and the structure "site variance six times the protein's, heterogeneous".
# Part B: Atg16l1, common universe, four contrasts.
# Usage: Rscript scripts/review18_prophosqua.R <DiffPTM package> [cores]
args <- commandArgs(TRUE); pkg <- args[1]; cores <- if (length(args) > 1) as.integer(args[2]) else 2
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
out <- "results/review18"; dir.create(file.path(out, "rds_prophosqua"), recursive = TRUE, showWarnings = FALSE)
q <- function(e) suppressWarnings(suppressMessages(e))
# prophosqua's test_diff(), applied to the DPA results of DiffPTM's limma fits
test_diff_dpu <- function(x, ctr, moderate = TRUE) {
  q <- function(e) suppressWarnings(suppressMessages(e))
  r <- as.data.table(q(method_limma(x, ctr, analyses = c("protein_DPA", "ptm_DPA"), pi0_method = "bh", moderate = moderate)))
  s <- r[analysis == "ptm_DPA" & !is.na(pvalue), .(feature_id, contrast, d_a = log2FC, se_a = se, df_a = df)]
  s[, protein := x$ptm$meta$matched_protein[match(feature_id, x$ptm$meta$feature_id)]]
  p <- r[analysis == "protein_DPA" & !is.na(pvalue), .(protein = feature_id, contrast, d_b = log2FC, se_b = se, df_b = df)]
  m <- merge(s[!is.na(protein) & nzchar(protein)], p, by = c("protein", "contrast"))
  m[, `:=`(log2FC = d_a - d_b, se = sqrt(se_a^2 + se_b^2), df = (se_a^2 + se_b^2)^2 / (se_a^4 / df_a + se_b^4 / df_b))]
  m[, statistic := log2FC / se]; m[, pvalue := 2 * pt(abs(statistic), df, lower.tail = FALSE)]
  m[, adj_pvalue := p.adjust(pvalue, "BH"), by = contrast]
  as.data.frame(m[, .(feature_id, analysis = "ptm_DPU", contrast, log2FC, se, df, statistic, pvalue, adj_pvalue, method = "prophosqua_formula")])
}
if (!nzchar(Sys.getenv("PART_B_ONLY"))) {
  grid <- rbind(expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), n_rep = c(3, 5), scenario = "grid", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
                expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), n_rep = c(3, 5), scenario = "site_var_hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
  grid$id <- sprintf("%s_rep%d_rho%02d_seed%02d", grid$scenario, grid$n_rep, round(10 * grid$rho), grid$seed)
  one <- function(g) {
    f <- file.path(out, "rds_prophosqua", paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
    q <- function(e) suppressWarnings(suppressMessages(e))
    opt <- if (g$scenario == "site_var_hetero") list(site_sd_factor = 2.5, sd_heterogeneity = 0.5) else list()
    set.seed(g$seed)
    sim <- do.call(simulate_ptm_features, c(list(n_rep = g$n_rep, rho = g$rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = g$seed), opt))
    x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0)
    x <- q(match_ptm_to_protein(x0, "id"))
    L <- function(...) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
    arms <- list(per_site = function() L(blocking = "fixed"), unpaired = function() L(pair_by_sample = FALSE),
                 prophosqua_moderated = function() test_diff_dpu(x, ctr, TRUE), prophosqua_unmoderated = function() test_diff_dpu(x, ctr, FALSE))
    m <- rbindlist(lapply(names(arms), function(a) { r <- tryCatch(arms[[a]](), error = function(e) NULL); if (is.null(r) || !nrow(r)) return(NULL)
      r$method <- a; as.data.table(evaluate_against_truth(r[r$analysis == "ptm_DPU", ], truth, 0.05)) }), fill = TRUE)
    res <- cbind(as.data.table(g), m); saveRDS(res, f); res
  }
  cl <- parallel::makeCluster(cores)
  parallel::clusterCall(cl, function(d) { suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1); NULL }, pkg)
  parallel::clusterExport(cl, c("out", "test_diff_dpu"), envir = environment()); parallel::clusterEvalQ(cl, library(data.table))
  R <- rbindlist(parallel::parLapplyLB(cl, split(grid, seq_len(nrow(grid))), one), fill = TRUE); parallel::stopCluster(cl)
  fwrite(R, file.path(out, "prophosqua_per_dataset.tsv"), sep = "\t")
  S <- R[, .(datasets = .N, mean_fdp = mean(fifelse(is.na(observed_fdr), 0, observed_fdr)),
             fdp_ci = 1.96 * sd(fifelse(is.na(observed_fdr), 0, observed_fdr)) / sqrt(.N), sensitivity = mean(sensitivity)), by = .(scenario, n_rep, method)]
  setorder(S, scenario, n_rep, method); fwrite(S, file.path(out, "prophosqua_summary.tsv"), sep = "\t")
  print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
}
# Part B: Atg16l1, calls at 5 % FDR on the common universe (8,261 sites; adjustment recomputed over them)
z <- readRDS("results/real/atg16l1_results.rds"); x <- z$x; ctr <- z$ctr
cu <- fread("results/real/atg16l1_all_results.tsv")
pt <- as.data.table(test_diff_dpu(x, ctr, TRUE)); pu <- as.data.table(test_diff_dpu(x, ctr, FALSE))
ps <- as.data.table(q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")))[!is.na(pvalue)]
tested <- cu[analysis == "ptm_DPU" & !is.na(pvalue), .(n = uniqueN(method)), by = .(feature_id, contrast)]
common <- merge(tested[n == uniqueN(cu$method), .(feature_id, contrast)], data.table::fread("results/review/replicated_sites.tsv"), by = c("feature_id", "contrast"))            # tested by every analysis, per contrast
calls <- function(d, nm) { d <- merge(d[!is.na(pvalue)], common, by = c("feature_id", "contrast")); d[, adj := p.adjust(pvalue, "BH"), by = contrast]
  d[, .(form = nm, sites = .N, calls = sum(adj < 0.05)), by = contrast] }
B <- rbind(calls(ps, "per_site"), calls(pt, "prophosqua_formula_moderated"), calls(pu, "prophosqua_formula_unmoderated"))
fwrite(B, file.path(out, "prophosqua_atg16l1.tsv"), sep = "\t"); print(B)
