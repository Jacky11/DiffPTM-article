# Review 2: re-run every strategy on the spike-in with the current package version, so that all
# spike-in numbers in the article (Fig. 3, Fig. S6, Table 3, Tables S2/S7/S9, Notes 6 and 10) come from
# one run. Inputs: results/spikein_results_limma_published.rds (experiment x, truth, published model).
# Outputs: results/spikein.tsv, results/spikein_by_contrast.tsv, results/spikein_results_limma_published.rds
# (res replaced), results/review/spikein_rerun.log.
suppressPackageStartupMessages({ library(data.table) })
suppressMessages(devtools::load_all(Sys.getenv("DIFFPTM_PKG", "../DiffPTM"), quiet = TRUE))
z <- readRDS("results/spikein_results_limma_published.rds"); x <- z$x; truth <- z$truth
ctr <- make_contrasts(x, "pairwise")
pub <- z$res[z$res$method == "msstatsptm_published", ]
q <- function(e) suppressWarnings(suppressMessages(e))
res <- list(); rt <- list()
run <- function(label, expr) { t0 <- Sys.time(); r <- q(expr); rt[[label]] <<- as.numeric(difftime(Sys.time(), t0, units = "secs")); r$method <- label; res[[label]] <<- r; cat(sprintf("%-22s %6.1f s\n", label, rt[[label]])) }
run("limma", method_limma(x, ctr, pi0_method = "bh", blocking = "random"))  # consensus single model (complete pairs)
run("limma_allobs", method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random", complete_pairs = FALSE))
run("limma_fixed", method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "fixed"))
run("limma_unpaired", method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", pair_by_sample = FALSE))
# msqrob2PTM and MSstatsPTM do not depend on the single model's options: with reuse = TRUE their results of the
# previous run of this script (same package versions) are kept, which avoids refitting MSstatsPTM
reuse <- isTRUE(as.logical(Sys.getenv("SPIKEIN_REUSE", "FALSE"))) && all(c("msqrob2ptm", "msstatsptm") %in% z$res$method)
for (m in c("msqrob2ptm", "msstatsptm")) {
  if (reuse) { res[[m]] <- z$res[z$res$method == m, ]; rt[[m]] <- z$runtime[[m]]; cat(sprintf("%-22s reused\n", m)) }
  else if (m == "msqrob2ptm") run("msqrob2ptm", method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")) else run("msstatsptm", method_msstatsptm(x, ctr, analyses = "ptm_DPU"))
}
naive <- res$limma[res$limma$analysis == "ptm_DPA", ]; naive$analysis <- "ptm_DPU"; naive$method <- "no_correction"; res$no_correction <- naive
res <- lapply(res, function(r) { r <- r[r$analysis == "ptm_DPU", ]; r })
cols <- Reduce(intersect, c(list(names(pub)), lapply(res, names)))
all <- rbind(do.call(rbind, lapply(res, function(r) r[, cols])), pub[, cols])
all$runtime_s <- vapply(all$method, function(m) if (m %in% names(rt)) rt[[m]] else NA_real_, numeric(1))
ev <- evaluate_against_truth(all, truth, fdr = c(0.01, 0.05))
ev_c <- evaluate_against_truth(all, truth, fdr = 0.05, by_contrast = TRUE)
m <- merge(all, truth, by = c("feature_id", "analysis", "contrast"))
bg <- aggregate(cbind(background_rate = adj_pvalue < 0.05) ~ method, m[m$positive == 0 & !is.na(m$adj_pvalue), ], mean)
bg_c <- aggregate(cbind(background_rate = adj_pvalue < 0.05, n_light_tested = 1) ~ method + contrast, m[m$positive == 0 & !is.na(m$adj_pvalue), ], function(v) if (all(v %in% 0:1)) mean(v) else sum(v))
bg_c <- m[m$positive == 0 & !is.na(m$adj_pvalue), ] |> (\(d) aggregate(list(background_rate = d$adj_pvalue < 0.05), list(method = d$method, contrast = d$contrast), mean))()
nh <- m[m$positive == 1 & !is.na(m$adj_pvalue), ] |> (\(d) aggregate(list(n_heavy_tested = d$feature_id), list(method = d$method, contrast = d$contrast), length))()
ev <- merge(ev, bg, by = "method"); ev_c <- merge(merge(ev_c, bg_c, by = c("method", "contrast"), all.x = TRUE), nh, by = c("method", "contrast"), all.x = TRUE)
# Wilson intervals per contrast (40 heavy sites tested at most) and aggregate (descriptive)
wilson <- function(p, n, z = 1.96) { c <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); cbind(c - h, c + h) }
ok <- !is.na(ev_c$sensitivity) & !is.na(ev_c$n_heavy_tested)
ci <- wilson(ev_c$sensitivity[ok], ev_c$n_heavy_tested[ok]); ev_c$sens_lo <- ev_c$sens_hi <- NA_real_; ev_c$sens_lo[ok] <- ci[, 1]; ev_c$sens_hi[ok] <- ci[, 2]
fwrite(ev, "results/spikein.tsv", sep = "\t"); fwrite(ev_c, "results/spikein_by_contrast.tsv", sep = "\t")
z$res <- all; z$runtime <- rt; z$package_version <- as.character(utils::packageVersion("DiffPTM")); z$date <- Sys.Date()
saveRDS(z, "results/spikein_results_limma_published.rds")
options(width = 200)
print(ev[ev$fdr == 0.05, c("method", "n_tested", "n_called", "sensitivity", "auc", "fc_bias", "background_rate")], digits = 3)
print(ev_c[ev_c$fdr == 0.05 & !is.na(ev_c$sensitivity), c("method", "contrast", "n_heavy_tested", "sensitivity", "sens_lo", "sens_hi", "background_rate")], digits = 3)
# within-sample correlation (descriptive)
S <- x$ptm$intensity; P <- x$ptm$protein_intensity; grp <- x$annotation$ptm$condition
cS <- S; cP <- P; for (g in unique(grp)) { j <- grp == g; cS[, j] <- S[, j] - rowMeans(S[, j], na.rm = TRUE); cP[, j] <- P[, j] - rowMeans(P[, j], na.rm = TRUE) }
n <- rowSums(!is.na(cS) & !is.na(cP)); r <- sapply(which(n >= 6), function(i) cor(cS[i, ], cP[i, ], use = "complete"))
cat("within-sample correlation: median", round(median(r), 3), "over", length(r), "sites; pooled", round(cor(as.vector(cS), as.vector(cP), use = "complete"), 3), "\n")
