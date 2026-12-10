# Review 4: for every biological comparison (spike-in, Atg16l1), the sites each strategy tested, the
# sites tested by all, the Benjamini-Hochberg denominators and the calls on the native and common universes
# (Table S12); and one table of running times with the conditions of measurement (Table S13).
# Run from the draft folder after the analyses: Rscript scripts/review4_universe_runtime.R
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
options(width = 220); out <- "results/review"
lab <- c(limma_fixed = "Per-site paired single model (default)", limma = "Consensus single model", limma_unpaired = "Unpaired single model",
         msqrob2ptm = "msqrob2PTM (harmonised)", msstatsptm = "MSstatsPTM (harmonised)")
handling <- c(limma = "all samples with both values (complete pairs)", limma_fixed = "complete pairs (unpaired values carry no information)",
              limma_unpaired = "every observed site and protein value", msqrob2ptm = "complete pairs (within-sample difference)",
              msstatsptm = "every observed site and protein value (separate fits)")
uni <- function(res, dataset, methods) {
  d <- as.data.table(res)[analysis == "ptm_DPU" & method %in% methods & !is.na(pvalue) & is.finite(log2FC)]
  common <- d[, .(n = uniqueN(method)), by = .(feature_id, contrast)][n == length(methods), .(feature_id, contrast)]
  if (dataset == "Atg16l1") common <- merge(common, data.table::fread("results/review/replicated_sites.tsv"), by = c("feature_id", "contrast"))
  d[, common := paste(feature_id, contrast) %in% paste(common$feature_id, common$contrast)]
  d[common == TRUE, adj_common := p.adjust(pvalue, "BH"), by = .(method, contrast)]
  d[, .(dataset = dataset, strategy = lab[method], eligible_sites = .N, BH_denominator_native = .N, calls_native = sum(adj_pvalue < 0.05),
        common_sites = sum(common), BH_denominator_common = sum(common), calls_common = sum(common & adj_common < 0.05, na.rm = TRUE),
        values_used = handling[method]), by = .(method, contrast)][order(contrast, match(method, names(lab)))]
}
za <- readRDS("results/real/atg16l1_results.rds"); zs <- readRDS("results/spikein_results_limma_published.rds")
fa <- if (file.exists(file.path(out, "atg16l1_limma_fixed.tsv"))) fread(file.path(out, "atg16l1_limma_fixed.tsv")) else NULL
m4 <- c("limma", "limma_unpaired", "msqrob2ptm", "msstatsptm")
U <- rbind(uni(rbind(as.data.table(zs$res), fill = TRUE), "Spike-in", c(m4, "limma_fixed")),
           uni(rbind(as.data.table(za$res), fa, fill = TRUE), "Atg16l1", c(m4, "limma_fixed")))
U[, method := NULL]
print(U[, .(dataset, contrast, strategy, eligible_sites, common_sites, calls_native, calls_common)])
fwrite(U, file.path(out, "universe_accounting.tsv"), sep = "\t")

# ---- runtimes ----
rt <- function(z, dataset, n_ctr, sites) { r <- as.data.table(z$runtime); setnames(r, names(r)[1:2], c("method", "seconds"))
  r[method %in% names(lab), .(dataset, strategy = lab[method], contrasts = n_ctr, sites_in_input = sites, seconds = round(seconds, 1))] }
srt <- if (is.list(zs$runtime) && !is.data.frame(zs$runtime)) data.table(method = names(zs$runtime), seconds = unlist(zs$runtime)) else as.data.table(zs$runtime)
R <- rbind(rt(list(runtime = srt), "Spike-in", nrow(make_ctr <- unique(as.data.table(zs$res)[analysis == "ptm_DPU", .(contrast)])), nrow(zs$x$ptm$intensity)),
           rt(za, "Atg16l1", nrow(za$ctr), nrow(za$x$ptm$intensity)))
ft <- file.path(out, "limma_fixed_runtime.tsv")                 # per-site paired fits of review_fixed_fits.R
if (file.exists(ft)) { ft <- fread(ft); R <- rbind(R, rbind(
  rt(list(runtime = ft[dataset == "atg16l1", .(method, seconds)]), "Atg16l1", nrow(za$ctr), nrow(za$x$ptm$intensity)))) }
nf <- if (file.exists(file.path(out, "msqrob2_not_fitted.tsv"))) fread(file.path(out, "msqrob2_not_fitted.tsv"))[, .(not_fitted = sum(eligible_not_fitted), eligible = sum(eligible)), by = dataset] else NULL
R[, notes := fcase(
  dataset == "Atg16l1" & strategy == lab["msstatsptm"], "run in 6 chunks of <= 4,000 sites with their proteins (memory); time summed over chunks",
  strategy == lab["msqrob2ptm"] & !is.null(nf), "", default = "")]
if (!is.null(nf)) for (k in seq_len(nrow(nf))) R[dataset == nf$dataset[k] & strategy == lab["msqrob2ptm"],
  notes := sprintf("%s eligible site-contrasts without a fit (robust fit not converged) of %s", nf$not_fitted[k], nf$eligible[k])]
R[, conditions := "statistical step only (import, filtering, normalisation and matching excluded; package start-up excluded); all contrasts of the dataset; one worker thread (data.table and BLAS single-threaded); x86-64 Linux container, Intel Xeon, 2 vCPU, 7 GB RAM; R 4.3.3; package versions of Table S6"]
print(R[, .(dataset, strategy, contrasts, sites_in_input, seconds, notes)])
fwrite(R, file.path(out, "runtime_table.tsv"), sep = "\t")
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold")
addWorksheet(wb, "README"); writeData(wb, "README", data.frame(item = c("universe_accounting", "runtimes"), description = c(
  "Table S12. For every biological comparison and strategy: sites tested (eligible), Benjamini-Hochberg denominator and calls at 5 % FDR on the strategy's own tested sites (native universe); sites replicated across both TMT mixtures and tested by all five analyses (common universe), BH denominator and calls with BH recomputed over the common sites; which values enter the fit.",
  "Table S13. Running times of the statistical step with the conditions of measurement.")), headerStyle = hs)
addWorksheet(wb, "universe_accounting"); writeData(wb, "universe_accounting", U, headerStyle = hs)
addWorksheet(wb, "runtimes"); writeData(wb, "runtimes", R, headerStyle = hs)
# real-data checks of scripts/review4_realdata.R (normalisation alternatives, protein groups, identity of estimates, msqrob2 fits)
ex <- c(normalisation_calls = "normalisation_alternatives_calls.tsv", normalisation_features = "normalisation_features.tsv",
        normalisation_condition_shift = "normalisation_condition_shift.tsv",
        estimate_identity = "estimate_identity.tsv", msqrob2_not_fitted = "msqrob2_not_fitted.tsv")
for (k in names(ex)) if (file.exists(file.path(out, ex[[k]]))) { addWorksheet(wb, k); writeData(wb, k, fread(file.path(out, ex[[k]])), headerStyle = hs) }
saveWorkbook(wb, "source_data/Table_S12_universes_runtimes.xlsx", overwrite = TRUE)
