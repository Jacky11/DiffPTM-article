# The correct-first analysis of prophosqua (simulations and Atg16l1), added to Table S15.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S15_additional_checks.xlsx"; wb <- loadWorkbook(f); hs <- createStyle(textDecoration = "bold")
put <- function(nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
d <- "results/prophosqua_correct_first/"; v <- paste(readLines(paste0(d, "versions.txt")), collapse = "; ")
new <- list(
  prophosqua_cf_summary = list(fread(paste0(d, "prophosqua_cf_summary.tsv")), "results/prophosqua_correct_first/prophosqua_cf_summary.tsv",
    paste0("Correct-first analysis of prophosqua 0.3.0 on DiffPTM's summaries (", v, "), two variants (correction with the observed protein values; with protein values imputed by prolfqua, the variant prophosqua reports), and the per-site model on the same datasets: 180 datasets of the main benchmark with 20 % missing values and 60 datasets with a site variance 6.25 times the protein's, heterogeneous over sites. Mean FDP and sensitivity at 5 % FDR with normal 95 % half-widths; sites tested and called; sites refitted with missing values at the limit of detection, calls and false calls on them; FDP of the calls on sites fitted from observed values (Supplementary Note 12)")),
  prophosqua_cf_paired = list(fread(paste0(d, "prophosqua_cf_paired_differences.tsv")), "results/prophosqua_correct_first/prophosqua_cf_paired_differences.tsv",
    "Correct-first analysis of prophosqua: paired differences from the per-site model on the same datasets, with bootstrap 95 % intervals; last column, the FDP of its calls on sites fitted from observed values minus the FDP of the per-site model"),
  prophosqua_cf_datasets = list(fread(paste0(d, "prophosqua_cf_per_dataset.tsv")), "results/prophosqua_correct_first/prophosqua_cf_per_dataset.tsv", "Correct-first analysis of prophosqua: one row per dataset and analysis"),
  prophosqua_cf_atg16l1 = list(fread(paste0(d, "atg16l1_cf_common_universe.tsv")), "results/prophosqua_correct_first/atg16l1_cf_common_universe.tsv",
    "Atg16l1, common universe of the article: calls at 5 % FDR of prophosqua's correct-first analysis (two variants; number of these sites refitted at the limit of detection) next to those of the other analyses"),
  prophosqua_cf_atg16l1_own = list(fread(paste0(d, "atg16l1_cf_own_sites.tsv")), "results/prophosqua_correct_first/atg16l1_cf_own_sites.tsv",
    "Atg16l1, sites tested by prophosqua's correct-first analysis itself (its own adjustment): sites and calls by type of fit (observed values, or refit with missing values at the limit of detection)"))
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% names(new)]
for (nm in names(new)) { put(nm, new[[nm]][[1]]); r <- rbind(r, data.table(sheet = nm, source = new[[nm]][[2]], description = new[[nm]][[3]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE); cat("Table S15: sheets added\n")
