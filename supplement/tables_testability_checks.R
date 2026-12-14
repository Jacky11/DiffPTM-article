# Supplementary tables for the analyses of scripts/testability_checks.R, observed_correlation.R and condition_missingness.R:
#   Table S7  sheet correlation (replaced: primary definition and other residualisations)
#   Table S8  sheets missingness_* and testability_*
#   Table S15 sheets atg16l1_pairing_permutation (replaced) and atg16l1_usage_flags
#   Table S16 assumptions examined and not examined (from the table of Supplementary Note 4)
suppressPackageStartupMessages({ library(openxlsx); library(data.table) })
hs <- createStyle(textDecoration = "bold")
put <- function(wb, nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
readme1 <- function(wb, drop, add) {      # single-column README sheets
  r <- read.xlsx(wb, "README", colNames = FALSE)[[1]]; r <- r[!grepl(drop, r) & !grepl("^c\\.\\.", r)]; r <- c(r, add)
  removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", data.frame(r), colNames = FALSE)
  worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); wb }
R11 <- function(f) fread(file.path("results/testability_checks", f))
# S7
f <- "source_data/Table_S7_agreement.xlsx"; wb <- loadWorkbook(f)
put(wb, "correlation", R11("correlation_residualisation.tsv"))
wb <- readme1(wb, "^correlation:", "correlation: per-site within-sample site-protein correlation (median, bootstrap 95 % CI, quartiles, fraction positive). Primary definition: Pearson correlation of the site and protein residuals on complete pairs after removing the nuisance terms of the fitted model (condition; condition + mixture for Atg16l1); other residualisations of the Atg16l1 data and the earlier descriptive value (each assay centred within condition on all its observed values) for comparison (scripts/observed_correlation.R).")
saveWorkbook(wb, f, overwrite = TRUE)
# S8
f <- "source_data/Table_S8_factorial_sensitivity.xlsx"; wb <- loadWorkbook(f)
put(wb, "missingness_summary", R11("missingness_summary.tsv")); put(wb, "missingness_per_dataset", R11("missingness_per_dataset.tsv"))
put(wb, "testability_summary", R11("testability_summary.tsv")); put(wb, "testability_per_dataset", R11("testability_per_dataset.tsv"))
put(wb, "peptidoform_workflow_summary", fread("results/peptidoform/summary.tsv")); put(wb, "peptidoform_workflow_datasets", fread("results/peptidoform/per_dataset.tsv"))
put(wb, "clustering_forms_summary", fread("results/protein_coefficient_sims/clustering_forms_summary.tsv")); put(wb, "clustering_forms_per_dataset", fread("results/protein_coefficient_sims/clustering_forms_per_dataset.tsv"))
put(wb, "beta20_summary", fread("results/protein_coefficient_sims/beta_summary.tsv")); put(wb, "beta20_per_dataset", fread("results/protein_coefficient_sims/beta_per_dataset.tsv"))
wb <- readme1(wb, "^missingness_|^testability_|^peptidoform_|^clustering_forms_|^beta20_", c(
  "clustering_forms_summary / clustering_forms_per_dataset: sites clustered on proteins, per-site model, consensus model on complete pairs and msqrob2PTM, 20 datasets per setting (Supplementary Note 4; scripts/clustering_consensus.R).",
  "beta20_summary / beta20_per_dataset: unit protein coefficient, 20 datasets per point (Fig. 3D-E, Supplementary Note 9; scripts/beta_sims.R); the sheet beta holds the first five datasets per point.",
  "peptidoform_workflow_summary / peptidoform_workflow_datasets: published peptidoform-level msqrob2PTM workflow (proteins summarised by robust regression, peptidoforms corrected by their protein in the same sample, corrected peptidoforms summarised to sites by robust regression, msqrob) on the simulated feature-level data, compared with the per-site model and with the msqrob2PTM model on site summaries; the peptidoform-level test is scored per peptidoform (Supplementary Note 4; scripts/msqrob2ptm_peptidoform_workflow.R).",
  "missingness_summary / missingness_per_dataset: per-site model under missingness linked to the condition (baseline; 80 % intensity-dependent; missing rate of one condition doubled; both): mean FDP, overall sensitivity, fraction of true changes tested, sensitivity among tested true changes, bias (Supplementary Note 4; scripts/condition_missingness.R).",
  "testability_summary / testability_per_dataset: fraction of true usage changes tested, sensitivity among tested and overall, mean FDP, for the single-model variants and msqrob2PTM, and for the per-site model with the adaptive Benjamini-Hochberg procedure (pi0 of Pounds and Cheng) (Supplementary Note 4; scripts/testability_checks.R)."))
saveWorkbook(wb, f, overwrite = TRUE)
# S15
f <- "source_data/Table_S15_additional_checks.xlsx"; wb <- loadWorkbook(f)
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% c("atg16l1_pairing_permutation", "atg16l1_usage_flags")]
r <- rbind(r, data.table(sheet = c("atg16l1_pairing_permutation", "atg16l1_usage_flags"),
  source = c("results/testability_checks/atg16l1_pairing_permutation.tsv", "results/testability_checks/atg16l1_usage_summary_counts.tsv"),
  description = c("Median within-sample correlation (residuals of the fitted model on complete pairs, sites with >= 10 complete pairs) with the pairing used and over 200 pairings in which the protein channels are permuted among the replicates of a condition (scripts/testability_checks.R, part B)",
                  "usage_summary() on the per-site model results: sites tested and called per contrast, proteins carrying the calls, calls on sites whose protein changes more than two-fold, and tests and calls on sites with complete pairs in a single TMT mixture")))
put(wb, "atg16l1_pairing_permutation", R11("atg16l1_pairing_permutation.tsv")); put(wb, "atg16l1_usage_flags", R11("atg16l1_usage_summary_counts.tsv"))
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1))
saveWorkbook(wb, f, overwrite = TRUE)
# S16 from the supplement table
L <- readLines("manuscript/supplement.md"); i <- grep("^\\| Assumption or data feature", L); j <- i; while (grepl("^\\|", L[j + 1])) j <- j + 1
rows <- strsplit(sub("^\\| ?", "", sub(" ?\\|$", "", L[c(i, (i + 2):j)])), " ?\\| ?")
d <- as.data.table(do.call(rbind, rows[-1])); setnames(d, rows[[1]])
wb <- createWorkbook(); addWorksheet(wb, "assumptions"); writeData(wb, "assumptions", d, headerStyle = hs); setColWidths(wb, "assumptions", 1:4, c(70, 14, 34, 70))
saveWorkbook(wb, "source_data/Table_S16_assumptions.xlsx", overwrite = TRUE)
cat("S16 rows:", nrow(d), "\n")
