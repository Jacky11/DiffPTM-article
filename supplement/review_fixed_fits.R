# Per-site paired single model (sample as a fixed effect) on the biological datasets, written to
# results/review/atg16l1_limma_fixed.tsv for the common-universe and agreement analyses.
# Run from the draft folder after real_atg16l1(_refit_single).R: Rscript scripts/review_fixed_fits.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table))
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
data.table::setDTthreads(1); if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1)
tm <- list()
for (d in c("atg16l1")) {
  z <- readRDS(file.path("results/real", paste0(d, "_results.rds"))); ctr <- if (!is.null(z$ctr)) z$ctr else make_contrasts(z$x)
  t0 <- proc.time()[["elapsed"]]
  r <- as.data.table(suppressWarnings(method_limma(z$x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "fixed"))); r[, method := "limma_fixed"]
  tm[[d]] <- data.table(dataset = d, method = "limma_fixed", seconds = proc.time()[["elapsed"]] - t0)
  fwrite(r, file.path("results/review", paste0(d, "_limma_fixed.tsv")), sep = "\t")
  cat(d, ": per-site paired calls", r[!is.na(adj_pvalue), sum(adj_pvalue < 0.05)], "\n")
}
fwrite(rbindlist(tm), "results/review/limma_fixed_runtime.tsv", sep = "\t")
