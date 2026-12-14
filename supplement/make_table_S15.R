# Table S15, the additional checks, one sheet per analysis.
# Run from the draft folder after diagnostic_null.R, null_splits.R, realdata_extra_calls.R, spikein_background.R, variance_mechanism.R and consensus_mechanism_summaries.R: Rscript scripts/make_table_S15.R
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
r <- "results/checks"
sheets <- list(
  null_splits_summary = "null_splits_summary.tsv", null_splits_per_comparison = "null_splits_per_comparison.tsv",
  atg16l1_beta_robustness = "atg16l1_beta_robustness.tsv", atg16l1_calls_by_site_class = "atg16l1_unpaired_calls_by_site_class.tsv",
  spikein_background = "spikein_background_centring.tsv", sim_untestable_true_changes = "sim_untestable_true_changes.tsv",
  realistic_variance_pooled = "realistic_variance_pooled.tsv", realistic_variance_by_setting = "realistic_variance_summary.tsv",
  negative_correlation = "negative_correlation_summary.tsv", variance_mechanism = "variance_mechanism_summary.tsv",
  variance_mechanism_per_dataset = "variance_mechanism_per_dataset.tsv", diagnostic_null = "diagnostic_null_summary.tsv")
readme <- data.table(sheet = names(sheets), source = file.path(r, unlist(sheets)), description = c(
  "Within-condition null splits (Atg16l1, mixture-balanced 2 vs 2): comparisons with any call at 5 % FDR, calls, p-value tails, KS distance (Supplementary Note 11)",
  "The same, per null comparison",
  "Atg16l1, per-site model: calls robust to beta = 0.8 and 1.2, by size of the protein change (usage_beta_check; Supplementary Note 9)",
  "Atg16l1 native universe: calls of the unpaired and per-site models by site class (mixtures quantified, unpaired values; Supplementary Note 7)",
  "Spike-in: light-site median change, light-site call rate and heavy-site sensitivity per contrast, with global centring and with usage centred per condition (Supplementary Note 6)",
  "Simulations (20 % missing): fraction of true usage changes not testable by the per-site model and by MSstatsPTM, MSstatsPTM calls among them (Supplementary Note 4)",
  "Realistic variance structures, 3 and 5 samples and three correlations pooled: mean FDP and sensitivity with percentile bootstrap 95 % intervals over datasets (Table 3)",
  "The same, per setting",
  "Negative within-sample correlation (rho_bio = -0.3, -0.6), 20 datasets per setting, bootstrap intervals (Supplementary Note 4)",
  "Mechanism of the per-site model's FDP in the 'both' variance structure: robust and non-robust prior, intensity trend, with and without missing values (Supplementary Note 4)",
  "The same, per dataset",
  "Null behaviour of the spread diagnostic of dpu_diagnostics(): constant and heterogeneous variance ratios (Supplementary Note 3)"))
wb <- createWorkbook(); addWorksheet(wb, "README"); writeDataTable(wb, "README", readme); setColWidths(wb, "README", 1:3, c(32, 50, 120))
for (s in names(sheets)) { f <- file.path(r, sheets[[s]]); if (!file.exists(f)) { message("missing ", f); next }
  addWorksheet(wb, s); writeDataTable(wb, s, fread(f)) }
saveWorkbook(wb, "source_data/Table_S15_additional_checks.xlsx", overwrite = TRUE); cat("Table S15 written\n")
