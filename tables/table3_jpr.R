# Benchmark summary of the seven analyses (LaTeX table, then Table S13 sheet benchmark_summary by tables/benchmark_summary_tsv.py). Simulation rows from results/low_correlation/sim_by_setting.tsv and
# sim_table3.tsv (scripts/low_correlation_summary.R); real-data rows from the result files cited next to each row.
# Unpaired model: on complete pairs, the default of DiffPTM. Run from the draft folder: Rscript scripts/table3_jpr.R
suppressPackageStartupMessages(library(data.table)); F <- fread("results/low_correlation/sim_by_setting.tsv"); T3 <- fread("results/low_correlation/sim_table3.tsv")
m <- c("per_site", "consensus", "unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first", "msqrob2PTM", "prophosqua_correct_first")
f2 <- function(x) ifelse(is.na(x), "n.r.", sprintf("%.2f", x)); f3 <- function(x) ifelse(is.na(x), "n.r.", sprintf("%.3f", x)); big <- function(x) format(x, big.mark = ",", trim = TRUE)
row3 <- function(sc, n, v, fmt, rhos = c(0, 0.2, 0.5)) sapply(m, function(k) paste(sapply(rhos, function(r) { z <- F[scenario == sc & n_rep == n & method == k & abs(rho - r) < 1e-9]; fmt(if (nrow(z)) z[[v]] else NA) }), collapse = " / "))
L <- character(0); line <- function(lab, cells) L <<- c(L, paste0(lab, " & ", paste(cells, collapse = " & "), "\\\\"))
head <- function(txt) L <<- c(L, paste0("\\addlinespace\n\\textit{", txt, "} & & & & & & & \\\\"))
rs <- function(sc, n) paste(sprintf("%.2f", abs(F[scenario == sc & n_rep == n & method == "per_site" & rho %in% c(0, 0.2, 0.5)][order(rho)]$r_setting)), collapse = ", ")
nd <- function(sc, k) paste(unique(range(F[scenario == sc & method == k & rho %in% c(0, 0.2, 0.5)]$datasets)), collapse = "--")
# ---- simulations ----------------------------------------------------------------------------------------------------------
L <- c(L, paste0("\\textit{Simulations, variances equal over sites, 3 samples per condition ($r$ = ", rs("grid", 3), ")} & & & & & & & \\\\"))
line("Sensitivity", row3("grid", 3, "sensitivity", f2)); line("Mean FDP", row3("grid", 3, "mean_fdp", f3))
head(paste0("Simulations, variances different from site to site ($r$ = ", rs("hetero", 3), ")"))
line("Sensitivity, 3 samples per condition", row3("hetero", 3, "sensitivity", f2)); line("Mean FDP, 3 samples per condition", row3("hetero", 3, "mean_fdp", f3))
line("Sensitivity, 5 samples per condition", row3("hetero", 5, "sensitivity", f2)); line("Mean FDP, 5 samples per condition", row3("hetero", 5, "mean_fdp", f3))
# The analyses at the same observed error rate (results/nominal_levels/levels_sims_matched.tsv, scripts/levels_summary.R)
MT <- fread("results/nominal_levels/levels_sims_matched.tsv")[range != "one correlation"]; mk <- c(per_site = "per_site", consensus = "consensus", unpaired_complete_pairs = "unpaired", prophosqua_model_first = "prophosqua_model_first", msqrob2PTM = "msqrob2PTM")
matched <- function(n) sapply(m, function(k) if (!k %in% names(mk)) "n.r." else { z <- MT[n_rep == n & method == mk[k]]; sprintf("%.2f (%.1f\\%%)", z$sensitivity_at_fdp_05, 100 * z$level_for_fdp_05) })
line("Sensitivity at an observed mean FDP of 5\\% (nominal level that gives it), 3 samples, $r$ = 0.00 to 0.22", matched(3)); line("Same, 5 samples", matched(5))
head("Simulations, all settings of the main benchmark (3 and 5 samples, 10 to 40\\% missing values, $\\rho_{\\text{bio}}$ = 0, 0.5 and 0.9)")
a <- T3[block == "main benchmark, all settings (rho_bio 0, 0.5, 0.9)"]; line("Mean FDP", sapply(m, function(k) sprintf("%.3f", a[method == k]$mean_fdp))); line("Sensitivity (number of datasets)", sapply(m, function(k) sprintf("%.2f (%d)", a[method == k]$sensitivity, a[method == k]$datasets)))
h <- T3[grepl("^highest mean FDP", block)]; hv <- sapply(m, function(k) sprintf("%.3f", h[method == k]$mean_fdp)); hv["MSstatsPTM"] <- "0.33\\textsuperscript{a}"; hv["prophosqua_correct_first"] <- "0.37\\textsuperscript{b}"
stopifnot(abs(h[method == "MSstatsPTM"]$mean_fdp - 0.333) < 0.001, abs(h[method == "prophosqua_correct_first"]$mean_fdp - 0.369) < 0.001); line("Highest mean FDP among the 54 settings", hv)
head("Simulations, site variance six times the protein's, equal over sites / different from site to site")
v1 <- T3[block == "site variance 6 x protein"]; v2 <- T3[block == "site variance 6 x protein, heterogeneous"]
line("Mean FDP", sapply(m, function(k) paste(f3(if (nrow(v1[method == k])) v1[method == k]$mean_fdp else NA), f3(if (nrow(v2[method == k])) v2[method == k]$mean_fdp else NA), sep = " / ")))
# ---- real data --------------------------------------------------------------------------------------------------------------
# spike-in: results/spikein.tsv and results/pairing_other_datasets/spikein_prophosqua.tsv, spikein_unpaired_complete_pairs.tsv
head("Spike-in (one dataset, 40 heavy sites in five contrasts, which are not independent)")
uc <- fread("results/pairing_other_datasets/spikein_unpaired_complete_pairs.tsv"); stopifnot(abs(uc$sensitivity - 0.265) < 1e-9)
line("Heavy-site sensitivity / ROC AUC / background call rate", c("0.110 / 0.82 / 1.8\\%", "0.280 / 0.83 / 3.9\\%", sprintf("%.3f / %.2f / %.1f\\%%", uc$sensitivity, uc$auc, 100 * uc$background_rate), "0.345 / 0.83 / 2.7\\%", "0.260 / 0.82 / 3.7\\%", "0.095 / 0.84 / 1.4\\%", "0.145 / 0.75 / 3.1\\%"))
# Atg16l1: results/real/atg16l1_fig_calls_seven_analyses_complete_pairs.tsv (scripts/fig_threshold.R)
head("Atg16l1, cKO vs WT at early / late infection (the 8,261 sites replicated across both mixtures and tested by every analysis)")
c7 <- fread("results/real/atg16l1_fig_calls_seven_analyses_complete_pairs.tsv"); st <- c("per-site (DiffPTM default)", "consensus", "unpaired", "MSstatsPTM", "prophosqua model-first", "msqrob2PTM", "prophosqua correct-first")
line("Sites called", sapply(st, function(k) paste(big(c7[strategy == k & contrast == "KO_vs_WT_Early"]$calls), big(c7[strategy == k & contrast == "KO_vs_WT_Late"]$calls), sep = " / ")))
# yeast: results/yeast (scripts/yeast_summary.R; Supplementary Note 4); rat: results/motrpac/motrpac_seven_analyses.tsv, motrpac_null_summary.tsv, motrpac_null_seven_subset.tsv
head("Yeast, mutant strains vs control")
line("Sites called, 6 replicates per strain: ArgSer / ProAla / ProSer", c("74 / 165 / 1,473", "109 / 285 / 1,678", "108 / 279 / 1,661", "97 / 247 / 1,549", "86 / 234 / 1,592", "131 / 236 / 1,625", "503 / 637 / 2,121"))
line("ProSer, 3 replicates per strain (20 splits): mean number of sites called", c("102", "598", "570", "n.r.", "308", "58", "1,127")); line("ProSer, 3 replicates per strain: share of the calls confirmed by the held-out replicates", c("0.94", "0.92", "0.92", "n.r.", "0.93", "0.94", "0.81"))
line("No change expected (3 vs 3 replicates of one strain, 40 comparisons): median number of sites called", c("2", "9.5", "9.5", "n.r.", "7.5", "1", "472"))
head("Rat, 11 datasets")
sv <- fread("results/motrpac/motrpac_seven_analyses.tsv"); line("Females vs males, sedentary group, 6 vs 6: sites called", sapply(m, function(k) big(sv[method == k]$calls))); line("Females vs males, sedentary group: share of the calls confirmed by the held-out animals", sapply(m, function(k) sprintf("%.2f", sv[method == k]$confirmed)))
nl <- fread("results/motrpac/motrpac_null_summary.tsv"); ns <- fread("results/motrpac/motrpac_null_seven_subset.tsv")
line("No change expected (3 vs 3 animals of one sex and group): comparisons with at least one call, of 96",
     sapply(m, function(k) if (k %in% nl$method) as.character(nl[method == k]$test_sets_with_calls) else "n.r.")); line("Same, on the 29 comparisons of the acetylation and ubiquitylation datasets", sapply(m, function(k) if (k == "MSstatsPTM") "n.r." else as.character(ns[method == k]$with_calls)))
LR <- fread("results/nominal_levels/levels_rat.tsv")[what == "comparisons without change (3 vs 3)"]; stopifnot(all(LR$comparisons == 96))
ratl <- function(k) paste(LR[method == k][order(level)]$with_calls, collapse = " / ")
stopifnot(LR[method == "per_site" & level == 0.05]$with_calls == nl[method == "per_site"]$test_sets_with_calls, LR[method == "unpaired_complete_pairs" & level == 0.05]$with_calls == nl[method == "unpaired_complete_pairs"]$test_sets_with_calls)
line("The 96 comparisons at nominal FDR levels of 1 / 2 / 5 / 10 / 20\\%: comparisons with at least one call", c(ratl("per_site"), ratl("consensus"), ratl("unpaired_complete_pairs"), "n.r.", "n.r.", "n.r.", "n.r."))
tex <- c("\\newgeometry{margin=0.55in}", "\\begin{landscape}", "\\begin{table}[p]",
  "\\caption{\\textbf{Benchmark summary: the seven analyses on the same site and protein summaries.} Simulation entries are means over datasets, with usage called at a nominal 5\\% FDR and untested sites counted as missed. Unless stated, they have 20\\% missing PTM values and give three values of the effective correlation $r$ of the simulated datasets ($\\rho_{\\text{bio}}$ = 0 / 0.2 / 0.5). All six values are in Figure 4 and Table S13. The real data have no known truth for usage, except for the 40 heavy sites of the spike-in. n.r., not run.}\\label{tab:benchmark}",
  "\\fontsize{6.6}{7.9}\\selectfont\\renewcommand{\\arraystretch}{1.05}\\setlength{\\tabcolsep}{3.5pt}",
  "\\begin{tabularx}{\\linewidth}{@{}L{7.4cm}YYYYYYY@{}}", "\\toprule",
  " & \\textbf{Per-site model (DiffPTM default)} & \\textbf{Consensus model} & \\textbf{Unpaired model} & \\textbf{MSstatsPTM} & \\textbf{prophosqua model-first} & \\textbf{msqrob2PTM} & \\textbf{prophosqua correct-first}\\\\", "\\midrule",
  L, "\\bottomrule", "\\end{tabularx}", "", "\\vspace{4pt}", "{\\fontsize{6.4}{7.6}\\selectfont\\RaggedRight",
  paste0("FDP is the false discovery proportion among the sites called (0 for a dataset without calls). Each analysis adjusts over the sites that it tests. The number of datasets per simulation entry is 30 with variances equal over sites (MSstatsPTM ", nd("grid", "MSstatsPTM"), "), ", nd("hetero", "per_site"), " with variances different from site to site (MSstatsPTM ", nd("hetero", "MSstatsPTM"), ", prophosqua correct-first ", nd("hetero", "prophosqua_correct_first"),
         ") and 120 with a site variance six times the protein's (prophosqua 60). In the main benchmark, MSstatsPTM, much slower, was run on 10 datasets per setting at 20\\% missing values and on 3 at 10 and 40\\%, and prophosqua on 10 and 5. With three samples, MSstatsPTM calls about 25 sites per dataset, so its mean FDP over six datasets, or over three with variances different from site to site, is imprecise. With variances different from site to site and three samples, msqrob2PTM made at most one call per dataset below $r$ = 0.36, and the per-site model and prophosqua correct-first made fewer than five calls per dataset below $r$ = 0.16 and 0.22. Their mean FDP there is that of almost no call. The unpaired model is fitted on complete pairs, the default of DiffPTM. Fitted on every observed value, it called 10,301 sites in the rat sedentary comparisons, of which 0.90 were confirmed, and it made calls in 24 of the 96 rat comparisons without expected change. For the spike-in, the sensitivity is computed over the five informative contrasts (200 tests of the same 40 sites, descriptive), and the call rate on the light sites is not an FDP. P-values are adjusted over the sites tested by each analysis, except in the Atg16l1 rows, where they are adjusted over the common set of 8,261 sites. For the Atg16l1 data, calls on each analysis's own tested sites, which include single-mixture sites, are exploratory (Figure S7). For yeast and rat, a call is confirmed when the usage estimate of the held-out samples has its sign, and a false call is confirmed half of the time (Supplementary Note 4). ",
         "\\textsuperscript{a}\\,This value comes from one setting (3 vs 3, 40\\% missing, half missing at random, $\\rho_{\\text{bio}}$ = 0.5) in which the three datasets had 1, 30 and 4 calls and the single call of the first was false. It is an unstable mean when calls are few, not a systematic excess. \\textsuperscript{b}\\,This value comes from the calls on sites refitted at a limit of detection (3 vs 3, 40\\% missing values, all missing at random, $\\rho_{\\text{bio}}$ = 0.9).\\par}"),
  "\\end{table}", "\\end{landscape}", "\\restoregeometry")
writeLines(tex, "../jpr_latex/tex/table3.tex"); cat(L, sep = "\n")
