# Precision of the median effective correlation of a dataset: 95 % interval obtained by resampling proteins with replacement
# (2,000 draws), so that the sites of one protein stay together. Sites enter with the residual degrees of freedom required
# in the article (rat 20, yeast 12, Atg16l1: sites quantified in both mixtures, 8).
# Usage: Rscript bootstrap_median_correlation.R <DiffPTM source folder> <library> <rat: motrpac_site_protein_correlation.tsv.gz>
#                                               <yeast experiment .rds> <Atg16l1 input .rds> <output .tsv>
a <- commandArgs(TRUE); .libPaths(c(a[2], .libPaths())); suppressPackageStartupMessages({ library(data.table); library(limma) })
for (f in list.files(file.path(a[1], "R"), full.names = TRUE)) source(f)
set.seed(20261209)
boot <- function(d, B = 2000) { p <- split(d$r, d$protein)
  m <- vapply(seq_len(B), function(b) median(unlist(p[sample.int(length(p), replace = TRUE)], use.names = FALSE)), 0)
  data.table(sites = nrow(d), proteins = length(p), median_r = median(d$r), lo = quantile(m, 0.025), hi = quantile(m, 0.975)) }
R <- fread(a[3])[residual_df >= 20]
out <- R[, boot(data.table(r = effective_correlation, protein = protein)), by = .(dataset)]
y <- as.data.table(site_protein_correlation(readRDS(a[4])))
out <- rbind(out, cbind(dataset = "yeast", boot(y[residual_df >= 12, .(r = effective_correlation, protein)])))
A <- readRDS(a[5]); at <- as.data.table(site_protein_correlation(A$x))
out <- rbind(out, cbind(dataset = "Atg16l1", boot(at[feature_id %in% unique(A$common$feature_id) & residual_df >= 8, .(r = effective_correlation, protein)])))
out[, half_width := (hi - lo) / 2]; fwrite(out, a[6], sep = "\t"); print(out)
