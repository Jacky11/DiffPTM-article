# Two sheets of Table S15 written from result files: calls per protein (scripts/review8_pairing_permutation.R) and
# calls robust to replication, centring and protein coefficient (scripts/review15_robust_calls.R).
# Run after make_table_S15.R and the review*_tables.R scripts.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
f <- "source_data/Table_S15_review5_checks.xlsx"; wb <- loadWorkbook(f); hs <- createStyle(textDecoration = "bold")
add <- list(atg16l1_calls_per_protein = list("results/review8/atg16l1_calls_per_protein.tsv",
              "Atg16l1, per-site model, cKO vs WT at late infection, its own tested sites: number of calls, proteins carrying them and concentration of the calls on proteins (scripts/review8_pairing_permutation.R; Supplementary Note 7)"),
            atg16l1_robust_calls = list("results/review15/atg16l1_robust_calls.tsv",
              "Atg16l1, per-site model (default), sites replicated across the two TMT mixtures, Benjamini-Hochberg adjustment recomputed over them in every variant: calls at 5 % FDR with global centring and a unit protein coefficient; calls that remain with per-condition centring; with a protein coefficient of 0.8 and of 1.2; and under both checks (scripts/review15_robust_calls.R)"))
rd <- as.data.table(read.xlsx(wb, "README")); rd <- rd[!sheet %in% names(add)]
for (s in names(add)) { if (s %in% names(wb)) removeWorksheet(wb, s); addWorksheet(wb, s); writeData(wb, s, fread(add[[s]][[1]]), headerStyle = hs)
  rd <- rbind(rd, data.table(sheet = s, source = add[[s]][[1]], description = add[[s]][[2]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", rd, headerStyle = hs); setColWidths(wb, "README", 1:3, c(34, 50, 150))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1))
saveWorkbook(wb, f, overwrite = TRUE); cat("Table S15:", length(names(wb)), "sheets\n")
