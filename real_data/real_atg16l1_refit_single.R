# Refit the single-model versions on Atg16l1 (fraction-specific mixture effects in the stacked usage model; review 4:
# default consensus pairing on complete pairs, previous all-observation fit kept as limma_allobs) and update
# results/real/atg16l1_results.rds.
suppressPackageStartupMessages(library(data.table))
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
f <- "results/real/atg16l1_results.rds"; z <- readRDS(f); x <- z$x; ctr <- z$ctr
tm <- function(expr) { t0 <- Sys.time(); r <- suppressWarnings(expr); list(r = as.data.table(r), s = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }
a <- tm(method_limma(x, ctr, pi0_method = "bh", blocking = "random")); a$r$method <- "limma"   # consensus single model
b <- tm(method_limma(x, ctr, pi0_method = "bh", pair_by_sample = FALSE)); b$r$method <- "limma_unpaired"
cc <- tm(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random", complete_pairs = FALSE)); cc$r$method <- "limma_allobs"
res <- rbind(z$res[!method %in% c("limma", "limma_unpaired", "limma_allobs")], a$r, b$r, cc$r, fill = TRUE)
if (!"limma_allobs" %in% z$runtime$method) z$runtime <- rbind(z$runtime, data.table(method = "limma_allobs", seconds = NA_real_), fill = TRUE)
z$runtime[method == "limma_allobs", seconds := cc$s]
z$runtime[method == "limma", seconds := a$s]; z$runtime[method == "limma_unpaired", seconds := b$s]
dpu <- res[analysis == "ptm_DPU" & !is.na(pvalue)]
z$calls <- dpu[, .(tested = .N, called_5pct = sum(adj_pvalue < 0.05, na.rm = TRUE)), by = .(method, contrast)]
z$cors <- dpu[, { w <- dcast(.SD, feature_id ~ method, value.var = "log2FC"); e <- setdiff(names(w), "feature_id")
  cm <- CJ(a = e, b = e)[a < b]; cm[, r := mapply(function(a, b) cor(w[[a]], w[[b]], use = "complete.obs"), a, b)]; cm }, by = contrast]
z$res <- res; saveRDS(z, f); fwrite(res, "results/real/atg16l1_all_results.tsv", sep = "\t")
print(dcast(z$calls, contrast ~ method, value.var = "called_5pct"))
print(dpu[, .(median_log2FC = round(median(log2FC), 3)), by = .(method, contrast)][order(contrast)])
print(z$cors[contrast == "KO_vs_WT_Uninfect"])
