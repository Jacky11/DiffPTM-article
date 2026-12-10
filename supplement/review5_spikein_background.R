# Review 5, minor point 13: the 2-4 % light-site call rate on the spike-in. Is it a condition-level shift of usage
# (enrichment efficiency changing with the lysate amount), which centring usage per condition would remove, or
# site-specific? Per contrast: median corrected change of the light sites, light-site call rate and heavy-site
# sensitivity of the per-site model, with the data as analysed and after centring the usage d = y - p per condition
# (median over sites of each sample's d subtracted from the PTM assay; a uniform shift of the enriched fraction).
# Run from the draft folder: Rscript scripts/review5_spikein_background.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table)); options(width = 200)
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
z <- readRDS("results/spikein_results_limma_published.rds"); x <- z$x; truth <- as.data.table(z$truth)
ctr <- make_contrasts(x, "pairwise")
S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S)]
heavy <- unique(truth[positive == 1, feature_id])
light <- setdiff(rownames(S), heavy)
med_d <- apply((S - P)[light, , drop = FALSE], 2, median, na.rm = TRUE)       # per-sample usage level of the light sites
grp <- groups_of(x, "ptm"); shift <- ave(med_d, grp, FUN = mean)              # per-condition shift
xc <- x; xc$ptm$intensity <- sweep(S, 2, shift - mean(shift))
run <- function(xx, lab) { r <- as.data.table(q(method_limma(xx, ctr, analyses = "ptm_DPU", pi0_method = "bh")))
  m <- merge(r, truth, by = c("feature_id", "analysis", "contrast"))
  m[!is.na(adj_pvalue), .(centring = lab, light_median_change = round(median(log2FC[positive == 0]), 3),
                          light_call_rate = round(mean(adj_pvalue[positive == 0] < 0.05), 4),
                          heavy_sensitivity = round(mean(adj_pvalue[positive == 1] < 0.05), 3)), by = contrast] }
out <- rbind(run(x, "global (as analysed)"), run(xc, "usage centred per condition"))
tot <- out[, .(contrast = "all", light_median_change = NA_real_, light_call_rate = round(mean(light_call_rate), 4),
               heavy_sensitivity = round(mean(heavy_sensitivity), 3)), by = centring]
out <- rbind(out, tot); print(out)
cat("per-condition usage shift of the light sites (log2):\n"); print(round(tapply(med_d, grp, mean), 3))
fwrite(out, "results/review/spikein_background_centring.tsv", sep = "\t")
