# Tables of the Supporting Information on the simulations at low correlation.
# Writes manuscript/low_correlation_tables.md (three Markdown tables, separated by @@SPLIT@@) and source_data/Table_S13_low_correlation.xlsx.
# Inputs: results/low_correlation (scripts/low_correlation_summary.R, df_check_unequal_variances.R), results/motrpac (rat comparisons without change).
# Run from the draft folder: Rscript scripts/low_correlation_tables.R
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
F <- fread("results/low_correlation/sim_by_setting.tsv"); P <- fread("results/low_correlation/sim_per_dataset.tsv"); D <- fread("results/low_correlation/df_check.tsv"); C <- fread("results/low_correlation/df_check_curve.tsv"); TH <- fread("results/low_correlation/df_check_threshold.tsv")
lab <- c(per_site = "per-site model", consensus = "consensus model", unpaired_complete_pairs = "unpaired model", unpaired = "unpaired model, every observed value", MSstatsPTM = "MSstatsPTM",
         prophosqua_model_first = "prophosqua model-first", msqrob2PTM = "msqrob2PTM", prophosqua_correct_first = "prophosqua correct-first")
st <- c(grid = "equal", hetero = "different")
F[, cell := sprintf("%.2f / %.3f", sensitivity, mean_fdp)]
W <- dcast(F, scenario + n_rep + method ~ rho, value.var = "cell"); N <- dcast(F, scenario + n_rep + method ~ rho, value.var = "datasets")
W <- W[order(scenario, n_rep, match(method, names(lab)))]; N <- N[order(scenario, n_rep, match(method, names(lab)))]
rr <- unique(F[, .(scenario, n_rep, rho, r_setting)])
md <- function(d, hdr, w = rep(3, length(hdr))) paste(c(paste0("| ", paste(hdr, collapse = " | "), " |"), paste0("|", paste(sapply(w, function(k) strrep("-", k)), collapse = "|"), "|"), apply(d, 1, function(z) paste0("| ", paste(ifelse(is.na(z), "—", z), collapse = " | "), " |"))), collapse = "\n")
t1 <- cbind(W[, .(Variances = st[scenario], `Samples per condition` = n_rep, Analysis = lab[method])], W[, 4:9], Datasets = apply(as.matrix(N[, 4:9]), 1, function(z) { z <- z[!is.na(z)]; if (length(unique(z)) == 1) as.character(z[1]) else paste(range(z), collapse = "–") }))
hdr1 <- c("Variances over sites", "Samples", "Analysis", paste0("$\\rho_{\\text{bio}}$ = ", c(0, 0.1, 0.2, 0.3, 0.5, 0.9)), "Datasets")
D[, cell := sprintf("%.2f / %.2f / %.2f", paired_ratio, pooled_ratio, welch_ratio)]
t2 <- dcast(D[, .(n, k, alpha = sprintf("%g", alpha), cell)], n + k ~ alpha, value.var = "cell"); t2 <- t2[order(n, suppressWarnings(as.numeric(k)))]
dfs <- unique(D[, .(n, k, df = ifelse(is.na(df_satterthwaite), "—", sprintf("%.1f of %d", df_satterthwaite, df_claimed_pooled)))]); t2 <- merge(t2, dfs, by = c("n", "k"), sort = FALSE)
setcolorder(t2, c("n", "k", "df", "0.05", "0.01", "0.001"))
hdr2 <- c("Samples per condition", "Variance ratio $k$", "Degrees of freedom of the pooled variance: true (Satterthwaite) of claimed", "$p < 0.05$", "$p < 0.01$", "$p < 0.001$")
t3 <- dcast(TH[, .(nu, d0, k, threshold = sprintf("%.2f", threshold))], nu + d0 ~ k, value.var = "threshold"); hdr3 <- c("$\\nu$", "$d_0$", paste0("$k$ = ", c(1, 3, 6, 10, 26)))
writeLines(paste(md(as.matrix(t1), hdr1, c(9, 7, 24, rep(11, 6), 8)), md(as.matrix(t2), hdr2, c(9, 14, 20, 16, 16, 16)), md(as.matrix(t3), hdr3), sep = "\n\n@@SPLIT@@\n\n"), "manuscript/low_correlation_tables.md")
cat("effective correlation of the settings:\n"); print(dcast(rr, scenario + n_rep ~ rho, value.var = "r_setting"), digits = 2)
# ---- Excel -------------------------------------------------------------------------------------------------------------
nulls <- fread("results/motrpac/motrpac_models_per_test_slownull.tsv"); nm <- fread("results/motrpac/motrpac_models_per_test.tsv")[kind == "null"]
nl <- rbind(nm[, .(dataset, id, method, tested, calls, p_below_05)], nulls[, .(dataset, id, method, tested, calls, p_below_05)]); uc <- fread("results/motrpac/motrpac_unpaired_check_per_test.tsv")
readme <- data.frame(sheet = c("by_setting", "per_dataset", "type_I_error", "type_I_error_curve", "threshold_unequal_variances", "rat_no_change_per_comparison", "rat_no_change_small_p_values"),
  content = c("Simulations at six correlations of the biological sample effects (rho_bio), two variance structures (grid: equal over sites, main benchmark with 20 % missing PTM values; hetero: different from site to site) and two sample sizes: datasets, sensitivity, mean false discovery proportion (FDP) with the half-widths of their 95 % intervals, mean number of calls, and the effective correlation, prior degrees of freedom and pairing threshold observed in the simulated datasets (r_setting, d0_setting, threshold_setting). unpaired_complete_pairs: the unpaired model of the article; unpaired: the same model on every observed value.",
              "The same, one row per simulated dataset and analysis (all variance structures and missing-value rates).",
              "Null sites with complete pairs and an effective correlation of zero (2 million per row, no moderation): share of p-values below alpha for a paired t-test, a test with one variance pooled over site and protein, and a test with two variances and Welch-Satterthwaite degrees of freedom; k, ratio of the site variance to the protein variance.",
              "The same at alpha = 0.001 on a finer grid of k (4 million sites per row; Fig. 2C).",
              "Pairing threshold when the unpaired test is given the Satterthwaite degrees of freedom of its pooled variance, nu (1 + k)^2 / (1 + k^2), instead of 2 nu (alpha = 0.001).",
              "Rat study, comparisons in which no change is expected (3 animals of one sex and training group against the 3 others): sites tested, sites called at 5 % FDR and share of p-values below 0.05, per comparison and analysis. msqrob2PTM and the two analyses of prophosqua were run on the acetylation and ubiquitylation datasets (29 comparisons).",
              "Same comparisons: numbers of tests and of p-values below 0.05 and 0.001, for the sites with complete pairs, with fewer site values than protein values, and the others; unpaired: every observed value."))
wb <- createWorkbook(); add <- function(n, d) { addWorksheet(wb, n); writeData(wb, n, d); freezePane(wb, n, firstRow = TRUE) }
add("README", readme); add("by_setting", F[, !"cell"]); add("per_dataset", P[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 5) else z)]); add("type_I_error", D[, !"cell"]); add("type_I_error_curve", C); add("threshold_unequal_variances", TH)
add("rat_no_change_per_comparison", nl); add("rat_no_change_small_p_values", uc)
dir.create("source_data", showWarnings = FALSE); saveWorkbook(wb, "source_data/Table_S13_low_correlation.xlsx", overwrite = TRUE); cat("Table S13 written\n")
