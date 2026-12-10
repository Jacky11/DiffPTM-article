# Table S4 inputs: (1) usage results of the seven analyses (environment A, results/atg16l1/*.rds), every tested site, four
# contrasts; (2) calls of the seven analyses on the common sites, per contrast (BH over the common sites); (3) protein and site
# abundance results of the single model (limma), four contrasts.
# Usage: Rscript atg16l1_tables.R <DiffPTM source folder> <library> <input .rds> <results/atg16l1 folder> <out folder>
a <- commandArgs(TRUE); pkg <- a[1]; lib <- a[2]; input <- a[3]; resdir <- a[4]; out <- a[5]
.libPaths(c(lib, .libPaths())); suppressPackageStartupMessages({ library(data.table); library(limma) })
for (f in list.files(file.path(pkg, "R"), full.names = TRUE)) source(f)
inp <- readRDS(input); x <- inp$x; ctr <- inp$ctr; common <- as.data.table(inp$common)
dir.create(out, showWarnings = FALSE)
ALL <- c("per_site", "consensus", "unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first", "msqrob2PTM", "prophosqua_correct_first")
R <- rbindlist(lapply(ALL, function(m) { r <- as.data.table(readRDS(file.path(resdir, paste0(m, ".rds"))))
  keep <- intersect(c("feature_id", "contrast", "log2FC", "se", "df", "statistic", "pvalue", "adj_pvalue", "estimate_type", "n_protein_imputed"), names(r))
  r <- r[, ..keep]; r[, analysis := m]; r }), fill = TRUE)
R <- R[is.finite(pvalue)]
setcolorder(R, c("analysis", "feature_id", "contrast"))
fwrite(R, file.path(out, "usage_seven_analyses.tsv"), sep = "\t")
cat("usage rows", nrow(R), "\n"); print(R[, .(tested = .N, called_5pct = sum(adj_pvalue < 0.05, na.rm = TRUE)), by = .(analysis, contrast)])
cm <- merge(R[, .(analysis, feature_id, contrast, pvalue)], unique(common[, .(feature_id, contrast)]), by = c("feature_id", "contrast"))
cm[, adj := p.adjust(pvalue, "BH"), by = .(analysis, contrast)]
C <- cm[, .(common_sites = .N, called_5pct = sum(adj < 0.05)), by = .(contrast, analysis)]
C[, analysis := factor(analysis, ALL)]; setorder(C, contrast, analysis)
fwrite(C, file.path(out, "calls_common_sites.tsv"), sep = "\t"); print(C)
q <- function(e) suppressWarnings(suppressMessages(e))
D <- as.data.table(q(method_limma(x, ctr, analyses = c("protein_DPA", "ptm_DPA"))))
keep <- intersect(c("analysis", "feature_id", "contrast", "log2FC", "se", "df", "statistic", "pvalue", "adj_pvalue"), names(D))
D <- D[is.finite(pvalue), ..keep]
fwrite(D, file.path(out, "abundance_single_model.tsv"), sep = "\t")
print(D[, .(tested = .N, called_5pct = sum(adj_pvalue < 0.05)), by = .(analysis, contrast)])
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
