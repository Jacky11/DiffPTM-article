# Table S16: assumptions examined and not examined, from the table printed in Supplementary Note 4
suppressPackageStartupMessages({ library(openxlsx); library(data.table) })
L <- readLines("manuscript/supplement.md"); i <- grep("^\\| Assumption or data feature", L); j <- i; while (grepl("^\\|", L[j + 1])) j <- j + 1
rows <- strsplit(sub("^\\| ?", "", sub(" ?\\|$", "", L[c(i, (i + 2):j)])), " ?\\| ?")
d <- as.data.table(do.call(rbind, rows[-1])); setnames(d, rows[[1]])
wb <- createWorkbook(); addWorksheet(wb, "assumptions"); writeData(wb, "assumptions", d, headerStyle = createStyle(textDecoration = "bold")); setColWidths(wb, "assumptions", 1:4, c(70, 14, 34, 70))
saveWorkbook(wb, "source_data/Table_S16_assumptions.xlsx", overwrite = TRUE); cat("S16 rows:", nrow(d), "\n")
