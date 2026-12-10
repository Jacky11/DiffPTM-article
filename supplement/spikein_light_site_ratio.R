# Spike-in: median change of the light (background) sites and of their proteins between mixtures, per contrast
# (Results, Supplementary Note 6). Usage: Rscript scripts/spikein_light_site_ratio.R <DiffPTM folder>
args <- commandArgs(TRUE); suppressPackageStartupMessages({ library(data.table); devtools::load_all(if (length(args)) args[1] else "../DiffPTM2", quiet = TRUE) })
sp <- readRDS("results/spikein_results_limma_published.rds"); x <- sp$x
m <- as.data.table(x$ptm$meta); light <- m$labeling == "light"
g <- as.character(groups_of(x, "ptm")); gp <- as.character(groups_of(x, "protein"))[match(colnames(x$ptm$protein_intensity), x$annotation$protein$sample)]
S <- x$ptm$intensity[light, ]; P <- x$ptm$protein_intensity[light, ]; lv <- sort(unique(g)); out <- list()
for (i in 1:3) for (j in (i + 1):4) {
  a <- lv[i]; b <- lv[j]
  sl <- rowMeans(S[, g == a, drop = FALSE], na.rm = TRUE) - rowMeans(S[, g == b, drop = FALSE], na.rm = TRUE)
  pl <- rowMeans(P[, gp == a, drop = FALSE], na.rm = TRUE) - rowMeans(P[, gp == b, drop = FALSE], na.rm = TRUE)
  ok <- is.finite(sl) & is.finite(pl)
  out[[length(out) + 1]] <- data.table(contrast = paste0(a, "_vs_", b), light_sites = sum(ok), median_site_log2fc = median(sl[ok]),
                                       median_protein_log2fc = median(pl[ok]), ratio_site_to_protein = median(sl[ok]) / median(pl[ok]),
                                       protein_fold_change = 2^abs(median(pl[ok])))
}
o <- rbindlist(out); print(o, digits = 3)
fwrite(o, "results/review/spikein_light_site_ratio.tsv", sep = "\t")
cat("heavy sites with known ratio:", sum(as.data.table(sp$truth)[analysis == "ptm_DPU", any(positive == 1), by = feature_id]$V1),
    "; their proteins:", uniqueN(m[feature_id %in% as.data.table(sp$truth)[analysis == "ptm_DPU" & positive == 1]$feature_id]$protein_ids), "\n")
