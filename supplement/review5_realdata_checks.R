# Review 5: (a) Atg16l1 native universe: where do the unpaired single model's extra calls come from (one-mixture
# sites, sites with unpaired values), and how do they overlap with the per-site model's calls? (b) Robustness of the
# per-site model's calls to the unit protein coefficient: refit with the protein scaled by beta = 0.8 and 1.2 (usage
# y - beta * p) and count the calls that stay significant; size of the protein change of the called sites.
# (c) Simulations: fraction of the true usage changes each form cannot test, and what MSstatsPTM calls among them.
# Run from the draft folder: Rscript scripts/review5_realdata_checks.R <DiffPTM package>
suppressPackageStartupMessages(library(data.table)); options(width = 200)
suppressMessages(devtools::load_all(commandArgs(trailingOnly = TRUE)[1], quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
z <- readRDS("results/real/atg16l1_results.rds"); x <- z$x
fx <- fread("results/review/atg16l1_limma_fixed.tsv")
res <- rbind(as.data.table(z$res)[method %in% c("limma_unpaired", "msstatsptm") & analysis == "ptm_DPU"], fx[analysis == "ptm_DPU"], fill = TRUE)
an <- x$annotation$ptm; mix <- an$mixture[match(colnames(x$ptm$intensity), an$sample)]
S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S)]
pairs_mix <- sapply(c("1", "2"), function(m) rowSums(!is.na(S[, mix == m]) & !is.na(P[, mix == m])))
unpaired_vals <- rowSums(xor(!is.na(S), !is.na(P)))
site_class <- data.table(feature_id = rownames(S), mixtures = fifelse(pairs_mix[, 1] > 0 & pairs_mix[, 2] > 0, "both mixtures", "one mixture"),
                         has_unpaired_values = unpaired_vals > 0)
A <- rbindlist(lapply(c("KO_vs_WT_Early", "KO_vs_WT_Late"), function(ct) {
  w <- dcast(res[contrast == ct], feature_id ~ method, value.var = "adj_pvalue")
  w <- merge(w, site_class, by = "feature_id", all.x = TRUE)
  cl <- function(v) !is.na(v) & v < 0.05
  w[, `:=`(fixed = cl(limma_fixed), unp = cl(limma_unpaired), mss = cl(msstatsptm))]
  rbind(w[, .(contrast = ct, group = "all sites", unpaired_calls = sum(unp), per_site_calls = sum(fixed), both = sum(unp & fixed),
              unpaired_only = sum(unp & !fixed), msstats_calls = sum(mss))],
        w[, .(contrast = ct, unpaired_calls = sum(unp), per_site_calls = sum(fixed), both = sum(unp & fixed), unpaired_only = sum(unp & !fixed),
              msstats_calls = sum(mss)), by = .(group = paste(mixtures, fifelse(has_unpaired_values, "with unpaired values", "complete pairs"), sep = ", "))])
}))
cat("== (a) Atg16l1 native universe: unpaired vs per-site calls ==\n"); print(A)
# ---- (b) unit coefficient ----
ctr <- z$ctr
B <- rbindlist(lapply(c(0.8, 1, 1.2), function(beta) {
  xb <- x; xb$ptm$protein_intensity <- beta * x$ptm$protein_intensity
  r <- as.data.table(q(method_limma(xb, ctr[ctr$name %in% c("KO_vs_WT_Early", "KO_vs_WT_Late"), ], analyses = "ptm_DPU", pi0_method = "bh")))
  r[, beta := beta]; r[, .(feature_id, contrast, beta, called = !is.na(adj_pvalue) & adj_pvalue < 0.05)]
}))
Bw <- dcast(B, feature_id + contrast ~ paste0("b", beta * 10), value.var = "called")
dpa <- as.data.table(z$res)[method == "limma" & analysis == "ptm_DPA", .(feature_id, contrast, site_fc = log2FC)]
use <- fx[analysis == "ptm_DPU", .(feature_id, contrast, usage_fc = log2FC)]
pc <- merge(dpa, use, by = c("feature_id", "contrast")); pc[, protein_fc := site_fc - usage_fc]
Bw <- merge(Bw, pc, by = c("feature_id", "contrast"), all.x = TRUE)
B2 <- Bw[b10 == TRUE, .(calls = .N, robust_to_beta_0.8_and_1.2 = sum(b8 & b12), fraction_robust = round(mean(b8 & b12), 3),
                        protein_change_above_1 = sum(abs(protein_fc) > 1, na.rm = TRUE),
                        robust_if_protein_change_above_1 = round(mean((b8 & b12)[abs(protein_fc) > 1], na.rm = TRUE), 3),
                        robust_if_protein_change_below_0.5 = round(mean((b8 & b12)[abs(protein_fc) < 0.5], na.rm = TRUE), 3)), by = contrast]
# review 6: Wilson 95 % intervals of the robust fractions (the |protein change| > 1 groups have 33-40 calls)
wilson <- function(k, n, z = 1.96) { p <- k / n; c <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  sprintf("%.2f-%.2f", c - h, c + h) }
B3 <- Bw[b10 == TRUE, .(n_all = .N, k_all = sum(b8 & b12), n_above1 = sum(abs(protein_fc) > 1, na.rm = TRUE), k_above1 = sum((b8 & b12)[abs(protein_fc) > 1], na.rm = TRUE),
                        n_below05 = sum(abs(protein_fc) < 0.5, na.rm = TRUE), k_below05 = sum((b8 & b12)[abs(protein_fc) < 0.5], na.rm = TRUE)), by = contrast]
B3[, `:=`(wilson_all = wilson(k_all, n_all), wilson_above1 = wilson(k_above1, n_above1), wilson_below05 = wilson(k_below05, n_below05))]
B2 <- merge(B2, B3, by = "contrast")
cat("\n== (b) per-site calls robust to beta in [0.8, 1.2] ==\n"); print(B2)
# ---- (c) untestable true usage changes in the simulations ----
files <- list.files(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "review4/grid"), "\\.rds$", full.names = TRUE)
C <- rbindlist(lapply(files, function(f) { o <- readRDS(f); if (is.null(o$sites)) return(NULL)
  s <- as.data.table(o$sites); id <- sub("^grid_", "", o$metrics$id[1])
  cb <- file.path(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "combination"), paste0(id, ".rds"))
  if (!file.exists(cb)) return(NULL)
  zc <- readRDS(cb); tr <- as.data.table(zc$truth)[analysis == "ptm_DPU" & positive == 1, .(feature_id, class)]
  ms <- as.data.table(zc$res)[method == "msstatsptm" & analysis == "ptm_DPU", .(feature_id, ms_tested = !is.na(pvalue), ms_called = !is.na(adj_pvalue) & adj_pvalue < 0.05)]
  ps <- s[method == "per_site" & analysis == "ptm_DPU", .(feature_id, ps_tested = !is.na(pvalue))]
  m <- merge(merge(tr, ps, by = "feature_id", all.x = TRUE), ms, by = "feature_id", all.x = TRUE)
  for (j in c("ps_tested", "ms_tested", "ms_called")) set(m, which(is.na(m[[j]])), j, FALSE)
  m[, .(n_rep = o$metrics$n_rep[1], rho = o$metrics$rho[1], true_changes = .N, untested_per_site = mean(!ps_tested), untested_msstats = mean(!ms_tested),
        msstats_calls_among_untested_per_site = sum(ms_called & !ps_tested), msstats_tested_among_untested_per_site = sum(ms_tested & !ps_tested))]
}))
C2 <- C[, .(datasets = .N, true_changes = mean(true_changes), untested_per_site = round(mean(untested_per_site), 3), untested_msstats = round(mean(untested_msstats), 3),
            msstats_calls_among_them = round(mean(msstats_calls_among_untested_per_site), 2)), by = n_rep]
cat("\n== (c) true usage changes not testable (simulation, 20 % missing) ==\n"); print(C2)
fwrite(A, "results/review/atg16l1_unpaired_calls_by_site_class.tsv", sep = "\t"); fwrite(B2, "results/review/atg16l1_beta_robustness.tsv", sep = "\t")
fwrite(C2, "results/review/sim_untestable_true_changes.tsv", sep = "\t")
