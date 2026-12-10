# Adds the simulations with 3 to 10 samples per condition (review29_design_sims.R, review29_design_summary.R) to Table S13
# (source_data/Table_S13_low_correlation.xlsx, sheets design_*). Run from draft/ after review28_tables.R and review29_tables.R,
# which rewrite the workbook.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) }); o <- "results/review29"
f13 <- "source_data/Table_S13_low_correlation.xlsx"; wb <- loadWorkbook(f13)
sh <- list(
  design_README = data.frame(sheet = c("design_real_range", "design_matched", "design_by_setting"),
    content = c("3 to 10 samples per condition, datasets pooled over rho_bio = 0 to 0.3 (80 per sample size): sensitivity, mean FDP and share of datasets with an FDP above 0.10 at each nominal FDR level, per analysis",
                "Same datasets: nominal level at which the mean FDP is 0.05, sensitivity at that level, sensitivity and mean FDP at a nominal 5 %, threshold of Eq. 10",
                "Same quantities per correlation (20 datasets per correlation and sample size)")),
  design_real_range = fread(file.path(o, "design_real_range.tsv")),
  design_matched = fread(file.path(o, "design_matched.tsv")),
  design_by_setting = fread(file.path(o, "design_by_setting.tsv")))
for (n in names(sh)) { if (n %in% names(wb)) removeWorksheet(wb, n); addWorksheet(wb, n); writeData(wb, n, sh[[n]]) }
saveWorkbook(wb, f13, overwrite = TRUE); cat("design sheets written;", length(names(wb)), "sheets in Table S13\n")
