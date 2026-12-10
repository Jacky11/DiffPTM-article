# Table S4: spike-in dataset (MassIVE.quant RMSV000000669), usage results of every model form for every site and contrast,
# with the truth used for scoring (heavy spiked sites: design value; light human sites: no corrected change).
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
z <- readRDS("results/spikein_results_limma_published.rds")
r <- as.data.table(z$res)[analysis == "ptm_DPU" & !is.na(pvalue) & method %in% c("limma_fixed", "limma", "limma_unpaired", "msqrob2ptm", "msstatsptm", "msstatsptm_published"), .(feature_id, contrast, method, log2FC, se, statistic, pvalue, adj_pvalue)]
tr <- as.data.table(z$truth)[analysis == "ptm_DPU", .(feature_id, contrast, heavy_spiked_site = positive == 1, design_log2FC = true_log2fc)]
r <- merge(r, tr, by = c("feature_id", "contrast"), all.x = TRUE)
for (j in c("log2FC", "se", "statistic", "pvalue", "adj_pvalue", "design_log2FC")) set(r, j = j, value = signif(r[[j]], 4))
setorder(r, contrast, method, feature_id)
readme <- data.frame(item = c("Content", "feature_id", "contrast", "method", "log2FC, se, statistic, pvalue", "adj_pvalue", "heavy_spiked_site", "design_log2FC", "rows"),
  description = c("Usage (DPU) results of every model form on the MSstatsPTM ubiquitin spike-in (MassIVE.quant reanalysis container RMSV000000669; dataset doi:10.25345/C55H7BV9K), harmonised site and protein summaries, no imputation (Supplementary Note 6).",
                  "site identifier (protein accession and modified residue)", "first vs second mixture (log2FC = first minus second)",
                  "limma_fixed = per-site paired single model (DiffPTM default); limma = consensus single model; limma_unpaired = unpaired single model; msqrob2ptm; msstatsptm (harmonised input); msstatsptm_published = model published with the dataset",
                  "usage log2 fold change, its standard error, test statistic and p-value", "Benjamini-Hochberg adjusted p-value over the sites tested by the form in the contrast",
                  "TRUE for the heavy spiked sites, whose usage changes by the design value; FALSE for light human sites", "design value of the usage change used for scoring (0 for light sites)",
                  "sites not tested by a form are omitted; numbers rounded to 4 significant digits"))
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold")
addWorksheet(wb, "README"); writeData(wb, "README", readme, headerStyle = hs); setColWidths(wb, "README", 1:2, c(30, 140))
addWorksheet(wb, "usage_results"); writeData(wb, "usage_results", r, headerStyle = hs)
saveWorkbook(wb, "source_data/Table_S4_spikein_results.xlsx", overwrite = TRUE)
cat(nrow(r), "rows;", uniqueN(r$method), "methods;", uniqueN(r$contrast), "contrasts\n")
