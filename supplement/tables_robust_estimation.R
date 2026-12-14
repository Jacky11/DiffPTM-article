# Robust M-estimation decomposition (scripts/robust_estimation.R) added to Table S15.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S15_additional_checks.xlsx"; wb <- loadWorkbook(f)
hs <- createStyle(textDecoration = "bold")
put <- function(nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
desc <- "Per-site model versus msqrob2PTM, one component at a time, on the same simulated datasets (main benchmark settings rho_bio = 0, 0.5, 0.9 and 2 % or 5 % outlying site values at rho_bio = 0.5; 20 % missing PTM values; 3 and 5 samples; 15 datasets per entry). Arms: per_site (DiffPTM default); diff_ls_robprior (limma on the within-sample differences with msqrob2PTM's eligibility, least squares, robust empirical-Bayes prior); diff_ls (same, standard prior); msqrob2_ls (msqrob2PTM, robust = FALSE); msqrob2_M (msqrob2PTM, robust = TRUE, its default). mean_abs_shift and share_shifted: mean absolute difference from the per-site usage estimate, and share of sites whose estimate moves by more than 0.01 log2 (Supplementary Note 4)"
new <- list(robust_decomposition = list(fread("results/robust_estimation/robust_decomposition_summary.tsv"), "results/robust_estimation/robust_decomposition_summary.tsv", desc),
            robust_decomp_per_dataset = list(fread("results/robust_estimation/robust_decomposition_per_dataset.tsv"), "results/robust_estimation/robust_decomposition_per_dataset.tsv", "The same, one row per dataset and arm"))
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% names(new)]
for (nm in names(new)) { put(nm, new[[nm]][[1]]); r <- rbind(r, data.table(sheet = nm, source = new[[nm]][[2]], description = new[[nm]][[3]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE)
cat("Table S15: robust decomposition added\n")
