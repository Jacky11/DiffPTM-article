# MSstatsPTM on TMT data with moderation. For TMT data, MSstatsPTM's groupComparisonPTM() passes
# `moderated` to MSstatsTMT (empirical-Bayes moderated t-tests); its default, used in the article, is FALSE. The
# Atg16l1 analysis is repeated with moderated = TRUE (same harmonised summaries, same contrasts), and the calls at 5 %
# FDR are compared on the common universe (sites tested by every analysis, adjustment recomputed over them).
# Usage: Rscript scripts/msstats_tmt_moderation.R <DiffPTM package> [sites per chunk]
args <- commandArgs(TRUE); suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(args[1], quiet = TRUE))
z <- readRDS("results/real/atg16l1_results.rds"); x <- z$x; ctr <- z$ctr
chunk_size <- if (length(args) > 1) as.integer(args[2]) else 4000L   # sites per MSstatsPTM run (memory); 2,000 with MSstats 4.22.0 on 8 GB
run <- function(moderated, chunk = chunk_size) {
  n <- nrow(x$ptm$intensity); parts <- split(seq_len(n), ceiling(seq_len(n) / chunk)); out <- list()
  for (k in seq_along(parts)) {
    xi <- x; xi$ptm <- subset_assay(x$ptm, parts[[k]])
    used <- unique(unlist(strsplit(xi$ptm$meta$matched_protein[nzchar(xi$ptm$meta$matched_protein)], ";", fixed = TRUE)))
    xi$protein <- subset_assay(x$protein, x$protein$meta$feature_id %in% used)
    out[[k]] <- as.data.table(suppressWarnings(suppressMessages(method_msstatsptm(xi, ctr, analyses = "ptm_DPU", data_type = "TMT", moderated = moderated))))
    while (sink.number() > 0) sink()
    rm(xi); invisible(gc())
  }
  rbindlist(out)[!is.na(pvalue)]
}
dir.create("results/prophosqua_msstats_tmt", showWarnings = FALSE); fit_file <- "results/prophosqua_msstats_tmt/msstats_tmt_moderated_fit.rds"   # the fit takes 10-20 min: kept
if (file.exists(fit_file)) { ff <- readRDS(fit_file); mod <- ff$mod; secs <- ff$secs } else {
  t0 <- Sys.time(); mod <- run(TRUE); secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); saveRDS(list(mod = mod, secs = secs), fit_file) }
message("moderated fit: ", nrow(mod), " tests, ", round(secs), " s")
cu <- fread("results/real/atg16l1_all_results.tsv")[analysis == "ptm_DPU" & !is.na(pvalue)]
tested <- cu[, .(n = uniqueN(method)), by = .(feature_id, contrast)]
common <- merge(tested[n == uniqueN(cu$method), .(feature_id, contrast)], data.table::fread("results/checks/replicated_sites.tsv"), by = c("feature_id", "contrast"))
calls <- function(d, nm) { d <- merge(d[, .(feature_id, contrast, pvalue, log2FC, df)], common, by = c("feature_id", "contrast"))
  d[, adj := p.adjust(pvalue, "BH"), by = contrast]; d[, .(form = nm, sites = .N, calls = sum(adj < 0.05), median_df = median(df, na.rm = TRUE)), by = contrast] }
B <- rbind(calls(cu[method == "msstatsptm"], "MSstatsPTM (moderated = FALSE, article)"), calls(mod, "MSstatsPTM (moderated = TRUE)"),
           calls(cu[method == "limma"], "consensus model"), calls(cu[method == "limma_unpaired"], "unpaired model"))
B[, run_seconds_moderated := round(secs)]
dir.create("results/prophosqua_msstats_tmt", showWarnings = FALSE); fwrite(B, "results/prophosqua_msstats_tmt/msstats_tmt_moderated.tsv", sep = "\t"); print(B)
m <- merge(mod[, .(feature_id, contrast, fc_mod = log2FC)], cu[method == "msstatsptm", .(feature_id, contrast, fc = log2FC)], by = c("feature_id", "contrast"))
cat("max |log2FC difference| moderated vs not:", max(abs(m$fc_mod - m$fc)), "\n")
