# Calibration factor (theory check) and pairing threshold, added to the earlier Table S15 (Table S7 of the article).
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S15_additional_checks.xlsx"; wb <- loadWorkbook(f); hs <- createStyle(textDecoration = "bold")
put <- function(nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
d <- "results/calibration_factor/"
new <- list(
  theory_check_fixed = list(fread(paste0(d, "theory_check_fixed.tsv")), "results/calibration_factor/theory_check_fixed.tsv",
    "Calibration factor lambda^2 = (1 - r)(1 + c)/(1 - r c) and effective degrees of freedom (Supplementary Note 1, point 6) against 200,000 Gaussian datasets per setting: n samples per condition, variance ratio k, correlation rho, working correlation c; predicted and observed rejection rates of null sites at nominal 0.05 and 0.01"),
  theory_check_limma = list(fread(paste0(d, "theory_check_limma.tsv")), "results/calibration_factor/theory_check_limma.tsv",
    "limma consensus model (duplicateCorrelation, lmFit) on 12,000 null sites, rho = 0.5, variance ratio 6 at every site (homogeneous) or log-normal around 6 (heterogeneous): consensus correlation, mean effective correlation r and share of null sites with p < 0.05 per fifth of r, predicted and observed (ordinary and moderated t)"),
  pairing_threshold = list(fread(paste0(d, "pairing_threshold.tsv")), "results/calibration_factor/pairing_threshold.tsv",
    "Effective correlation r* above which the per-site paired model has a smaller critical ratio than the unpaired model: 1 - (t(d0 + 4n - 4)/t(d0 + 2n - 2))^2 at two-sided level alpha"))
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% names(new)]
for (nm in names(new)) { put(nm, new[[nm]][[1]]); r <- rbind(r, data.table(sheet = nm, source = new[[nm]][[2]], description = new[[nm]][[3]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE); cat("Table S15: sheets added\n")
