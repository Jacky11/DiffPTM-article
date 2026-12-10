# Review 17: plasmode (scripts/review17_plasmode.R), paired differences between forms (scripts/review17_paired_differences.R)
# and feature-filter check (scripts/review17_filter_check.R) added to Table S15.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S15_review5_checks.xlsx"; wb <- loadWorkbook(f)
hs <- createStyle(textDecoration = "bold")
put <- function(nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
d <- "results/review17/"
pl <- fread(paste0(d, "plasmode_summary.tsv")); rc <- fread(paste0(d, "plasmode_residual_correlation.tsv"))
new <- list(
  plasmode_summary = list(pl, "results/review17/plasmode_summary.tsv",
    paste("Simulation from the Atg16l1 residuals (plasmode; Supplementary Note 4): 20 datasets, two of the four infected conditions split between two groups",
          "(one channel of each mixture per group), condition means removed, known changes planted in group 1 (10 % of proteins, sites following; 10 % of",
          "sites in usage; +/-U(0.5, 2) log2). Block of each channel: source condition x mixture. Mean FDP and sensitivity at 5 % FDR, adjustment",
          "recomputed within each set of sites; fdp_ci: half-width of the normal 95 % interval over datasets. Residual site-protein correlation:",
          sprintf("median %.2f (IQR %.2f to %.2f), site/protein residual variance ratio: median %.1f, over %d sites.", rc$median_correlation, rc$iqr_lo, rc$iqr_hi, rc$median_variance_ratio, rc$sites))),
  plasmode_per_dataset = list(fread(paste0(d, "plasmode_per_dataset.tsv")), "results/review17/plasmode_per_dataset.tsv", "The same, one row per dataset, set of sites and model form"),
  paired_differences = list(rbind(fread(paste0(d, "paired_differences.tsv")), fread(paste0(d, "paired_differences_by_n.tsv")), fill = TRUE),
    "results/review17/paired_differences.tsv, paired_differences_by_n.tsv",
    "Differences between model forms computed dataset by dataset on the main benchmark (same datasets for every form), with percentile bootstrap 95 % intervals over datasets; datasets_where_first_higher: share of datasets in which the first form has the higher value (Table 3, Supplementary Note 4)"),
  filter_check = list(fread(paste0(d, "filter_check.tsv")), "results/review17/filter_check.tsv",
    "Atg16l1: feature filter in at least one condition (default) versus in every condition (>= 2 observed values); per-site model, four contrasts; calls at 5 % FDR compared on the sites tested in both analyses (Supplementary Note 3)"))
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% names(new)]
for (nm in names(new)) { put(nm, new[[nm]][[1]]); r <- rbind(r, data.table(sheet = nm, source = new[[nm]][[2]], description = new[[nm]][[3]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE)
cat("Table S15: review 17 sheets added\n")
