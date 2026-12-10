# Review 2, point 1: calls on a common tested universe with the Benjamini-Hochberg adjustment recomputed
# over that universe, for every method and contrast, on the Atg16l1 dataset.
# Three numbers per method and contrast: native (each method's own tested universe and adjustment),
# common/native-BH (restricted to the common sites, adjustment unchanged: what the article reported),
# common/recomputed-BH (restricted to the common sites, BH recomputed over them).
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
out <- "results/review"
# Since msqrob2 1.22.0, msqrob2PTM also returns a test for the sites quantified in a single TMT mixture, so the sites
# tested by every form are no longer the replicated sites only. The common universe is therefore defined explicitly:
# tested by every form and with complete site-protein pairs in both mixtures (`keep`).
cu <- function(res, dataset, methods = c("limma", "limma_unpaired", "msqrob2ptm", "msstatsptm"), extra = NULL, keep = NULL) {
  dpu <- as.data.table(res)[analysis == "ptm_DPU" & !is.na(pvalue) & method %in% methods]
  if (!is.null(extra)) dpu <- rbind(dpu, as.data.table(extra)[analysis == "ptm_DPU" & !is.na(pvalue)], fill = TRUE)
  common <- dpu[, .(n = uniqueN(method)), by = .(feature_id, contrast)][n == uniqueN(dpu$method), .(feature_id, contrast)]
  dpu[, common := paste(feature_id, contrast) %in% paste(common$feature_id, common$contrast)]
  if (!is.null(keep)) dpu[, common := common & paste(feature_id, contrast) %in% keep]
  dpu[, adj_common := NA_real_]
  dpu[common == TRUE, adj_common := p.adjust(pvalue, "BH"), by = .(method, contrast)]
  dpu[, .(dataset = dataset, tested_native = .N, called_native = sum(adj_pvalue < 0.05),
          tested_common = sum(common), called_common_nativeBH = sum(common & adj_pvalue < 0.05),
          called_common_recomputedBH = sum(common & adj_common < 0.05, na.rm = TRUE)), by = .(method, contrast)]
}
za <- readRDS("results/real/atg16l1_results.rds")
fa <- fread(file.path(out, "atg16l1_limma_fixed.tsv"))
args <- commandArgs(TRUE); suppressMessages(devtools::load_all(if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM"), quiet = TRUE))
st <- as.data.table(usage_summary(za$x, as.data.frame(fa), za$ctr)$sites)
keep <- st[single_mixture == FALSE, paste(feature_id, contrast)]
A <- cu(za$res, "Atg16l1", extra = fa, keep = keep)
fwrite(st[single_mixture == FALSE, .(feature_id, contrast)], file.path(out, "replicated_sites.tsv"), sep = "\t")   # used by the other scripts
A[, method := factor(method, levels = c("limma", "limma_fixed", "limma_unpaired", "msqrob2ptm", "msstatsptm"))]; setorder(A, contrast, method)
options(width = 200); print(A)
fwrite(A, file.path(out, "common_universe_calls.tsv"), sep = "\t")
# four-method common universe without limma_fixed (what Fig. 4A shows), for the record
A4 <- cu(za$res, "Atg16l1", keep = keep); print(A4[contrast %in% c("KO_vs_WT_Early", "KO_vs_WT_Late")])
fwrite(A4, file.path(out, "common_universe_calls_4methods.tsv"), sep = "\t")
wb <- loadWorkbook("source_data/Table_S7_agreement.xlsx")
if ("common_universe" %in% names(wb)) removeWorksheet(wb, "common_universe")
addWorksheet(wb, "common_universe"); writeData(wb, "common_universe", A4)
saveWorkbook(wb, "source_data/Table_S7_agreement.xlsx", overwrite = TRUE)
