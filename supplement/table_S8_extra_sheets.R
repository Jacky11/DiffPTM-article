# Sheets of Table S8 that come from result files without a table script of their own: evaluation of
# normalisation_diagnostics() (development, validation, extension, real data), site clustering with 20 datasets per
# setting, pooled FDP. Run after the scripts that create the workbook (factorial.R) and before finalise_tables.R.
# The development sheets (first version of the rule, since revised) and the real-data sheet are kept as they were
# produced (results/normalisation_rule/static_sheets); the first version of the rule cannot be rerun.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S8_factorial_sensitivity.xlsx"; wb <- loadWorkbook(f); hs <- createStyle(textDecoration = "bold")
nr <- "results/normalisation_rule"
sheets <- list(normalisation_rule_dev = file.path(nr, "static_sheets/normalisation_rule_dev.tsv"),
               normalisation_rule_dev_summary = file.path(nr, "static_sheets/normalisation_rule_dev_summary.tsv"),
               normalisation_rule_val = file.path(nr, "validation/normalisation_rule_choices.tsv"),
               normalisation_rule_val_summary = file.path(nr, "validation/normalisation_rule_summary.tsv"),
               normalisation_rule_val_data = file.path(nr, "validation/normalisation_rule_per_dataset.tsv"),
               normalisation_rule_real = file.path(nr, "static_sheets/normalisation_rule_real.tsv"),
               normalisation_rule_extension = file.path(nr, "extension/normalisation_rule_summary.tsv"),
               clustering_20_datasets = "results/site_clustering/clustering_summary.tsv",
               pooled_fdp = "results/pairing_permutation/pooled_fdp.tsv")
for (s in names(sheets)) { if (s %in% names(wb)) removeWorksheet(wb, s); addWorksheet(wb, s); writeData(wb, s, fread(sheets[[s]]), headerStyle = hs) }
rd <- read.xlsx(wb, "README", colNames = FALSE); keep <- !grepl("^(normalisation_rule_\\*|clustering_20_datasets|pooled_fdp)", rd[[1]])
add <- c("normalisation_rule_*: evaluation of normalisation_diagnostics() (Supplementary Note 3 (iii)): _dev = first version of the rule, seeds 1-10 (choices; _dev_summary: FDP and sensitivity per normalisation; run with the previous software releases and kept, the rule having been revised since); _val = revised rule, seeds 11-20 (choices per setting; _val_summary; _val_data: one row per dataset and normalisation, with the diagnostic values); _extension = seeds 21-30, two further settings; _real = diagnostic on the real data.",
         "clustering_20_datasets: sites clustered on proteins, 20 datasets per setting, per-site model (Supplementary Note 4; scripts/site_clustering.R).",
         "pooled_fdp: false calls over all calls of the datasets of a setting, next to the mean of the per-dataset FDP (Supplementary Note 4; scripts/pooled_fdp.R).")
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", data.frame(x = c(rd[[1]][keep], add)), colNames = FALSE); setColWidths(wb, "README", 1, 160)
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1))
saveWorkbook(wb, f, overwrite = TRUE); cat("Table S8:", length(names(wb)), "sheets\n")
