# Variance ratios 1-3 and dpu_diagnostics() thresholds, prophosqua's usage test, MSstatsPTM with moderation
# on TMT data, and run time at DIA scale, added to Table S15.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S15_additional_checks.xlsx"; wb <- loadWorkbook(f)
hs <- createStyle(textDecoration = "bold")
put <- function(nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
d <- "results/prophosqua_msstats_tmt/"
new <- list(
  variance_ratio_summary = list(fread(paste0(d, "variance_ratio_summary.tsv")), "results/prophosqua_msstats_tmt/variance_ratio_summary.tsv",
    "Per-site versus consensus (complete pairs) model with site variances 1, 1.5, 2, 3 times the protein's (ratio), homogeneous (hetero = 0) or heterogeneous (hetero = 0.5: SD of the log-normal factor on the site and protein SDs) over sites; main-benchmark simulator, 20 % missing values, rho_bio 0, 0.5, 0.9 pooled, 10 datasets each (30 per row); mean FDP and sensitivity at 5 % FDR; medians of the dpu_diagnostics() statistics and share of datasets in which it suggests the consensus model (Supplementary Note 4)"),
  variance_ratio_per_dataset = list(fread(paste0(d, "variance_ratio_per_dataset.tsv")), "results/prophosqua_msstats_tmt/variance_ratio_per_dataset.tsv", "The same, one row per dataset and model"),
  prophosqua_summary = list(fread(paste0(d, "prophosqua_summary.tsv")), "results/prophosqua_msstats_tmt/prophosqua_summary.tsv",
    "prophosqua's model-then-correct usage test (test_diff() formula: difference of site and protein log2FC, SE = sqrt(SE_S^2 + SE_P^2), Welch-Satterthwaite df) applied to limma fits of sites and proteins, moderated and unmoderated, against the per-site and unpaired single models; main benchmark (grid: 20 % missing, MCAR 0.5, rho_bio 0, 0.5, 0.9 pooled) and site variance 6.25 times the protein's, heterogeneous (Supplementary Note 4)"),
  prophosqua_per_dataset = list(fread(paste0(d, "prophosqua_per_dataset.tsv")), "results/prophosqua_msstats_tmt/prophosqua_per_dataset.tsv", "The same, one row per dataset and arm"),
  prophosqua_atg16l1 = list(fread(paste0(d, "prophosqua_atg16l1.tsv")), "results/prophosqua_msstats_tmt/prophosqua_atg16l1.tsv", "Atg16l1, common universe (sites tested by every analysis, per contrast; adjustment recomputed): calls at 5 % FDR"),
  msstats_tmt_moderated = list(fread(paste0(d, "msstats_tmt_moderated.tsv")), "results/prophosqua_msstats_tmt/msstats_tmt_moderated.tsv",
    "Atg16l1, common universe: MSstatsPTM with moderated = TRUE (passed to MSstatsTMT) against its default (FALSE) and the consensus and unpaired single models; calls at 5 % FDR, median degrees of freedom, run time of the moderated run in seconds (Supplementary Note 7)"),
  scaling = list(fread(paste0(d, "scaling.tsv")), "results/prophosqua_msstats_tmt/scaling.tsv",
    paste("Run time (seconds, one thread) and peak memory of the R process (GB) of the default processing and analysis on simulated experiments of 60,000 and 120,000 sites, 20,000 proteins, 20 samples. Machine:", readLines(paste0(d, "scaling_machine.txt")))))
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% names(new)]
for (nm in names(new)) { put(nm, new[[nm]][[1]]); r <- rbind(r, data.table(sheet = nm, source = new[[nm]][[2]], description = new[[nm]][[3]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE)
cat("Table S15: sheets added\n")
