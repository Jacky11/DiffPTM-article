# Rat study: effective site-protein correlation estimated for each site, in each of the 11 datasets, with all animals
# (residuals around the mean of each of the ten sex-by-group cells). Sheets correlation_by_dataset and between_tissues of
# Table S11; inputs of Figures 2 (grey bands), 3A and 3B.
# Usage, from the folder that contains results/motrpac/experiments: Rscript scripts/motrpac_correlation.R <DiffPTM package> <folder "data" of MotrpacRatTraining6moData>
# Outputs in results/motrpac: motrpac_site_protein_correlation.tsv.gz (one row per site with at least two residual degrees
# of freedom), motrpac_correlation_by_dataset.tsv, motrpac_reproducibility_between_tissues.tsv.
suppressPackageStartupMessages(library(data.table)); args <- commandArgs(TRUE); suppressMessages(devtools::load_all(args[1], quiet = TRUE)); q <- function(e) suppressWarnings(suppressMessages(e))
D <- args[2]; ld <- function(n) { e <- new.env(); load(file.path(D, paste0(n, ".rda")), envir = e); get(n, envir = e) }
out <- "results/motrpac"; sets <- sub("[.]rds$", "", list.files(file.path(out, "experiments"), pattern = "[.]rds$")); set.seed(11)
# estimates expected from sampling error alone: every site has the median effective correlation r0, its own residual degrees of
# freedom and its own variance ratio k (same function as scripts/fig_distributions.R)
samp <- function(nu, k, r0) { o <- numeric(length(nu)); for (v in unique(nu)) { i <- which(nu == v); n <- length(i); rho <- pmax(pmin(r0 * (1 + k[i]) / (2 * sqrt(k[i])), 0.999), -0.999)
    u <- matrix(rnorm(n * v), n); w <- rho * u + sqrt(1 - rho^2) * matrix(rnorm(n * v), n); S <- sqrt(k[i]) * u; o[i] <- 2 * rowSums(S * w) / (rowSums(S^2) + rowSums(w^2)) }; o }
res <- lapply(sets, function(s) { x <- readRDS(file.path(out, "experiments", paste0(s, ".rds"))); a <- sub("_.*$", "", s); ti <- sub("^[^_]*_", "", s)
  sp <- as.data.table(site_protein_correlation(x)); v <- sp[residual_df >= 20]
  meta <- ld(paste0(a, "_META")); meta <- meta[meta$tissue == ti, ]; xm <- x                         # the same with the TMT mixture as an additional term
  xm$annotation$ptm$mixture <- xm$annotation$protein$mixture <- meta$tmt_plex[match(sub("^V", "", x$annotation$ptm$sample), as.character(meta$viallabel))]
  vm <- as.data.table(site_protein_correlation(xm))[residual_df >= 12]
  dg <- q(dpu_diagnostics(x)); pa <- pairing_advice(x, dg)
  list(sites = cbind(dataset = s, assay = a, tissue = ti, sp),
       summary = data.table(dataset = s, assay = a, tissue = ti, samples = ncol(x$ptm$intensity), sites = nrow(x$ptm$intensity), sites_df20 = nrow(v), median_rho = median(v$correlation),
         median_var_ratio = median(v$var_ratio), median_r = median(v$effective_correlation), r_q25 = quantile(v$effective_correlation, 0.25), r_q75 = quantile(v$effective_correlation, 0.75),
         sd_r = sd(v$effective_correlation), sampling_sd_r = sd(samp(v$residual_df, v$var_ratio, median(v$effective_correlation))), median_r_plex = median(vm$effective_correlation),
         median_sd_site = median(sqrt(v$var_site)), median_sd_protein = median(sqrt(v$var_protein)), rho_obs_median = dg$rho_obs_median, log_var_ratio_median = dg$log_var_ratio_median,
         prior_df_per_site = pa$prior_df_per_site, replicates_per_group = pa$replicates_per_group, effective_correlation = pa$effective_correlation, pairing_threshold = pa$pairing_threshold, pairing = pa$pairing)) })
S <- rbindlist(lapply(res, `[[`, "sites")); B <- rbindlist(lapply(res, `[[`, "summary"), fill = TRUE)
fwrite(S, file.path(out, "motrpac_site_protein_correlation.tsv.gz"), sep = "\t"); fwrite(B, file.path(out, "motrpac_correlation_by_dataset.tsv"), sep = "\t")
# between two tissues (phosphorylation): the same site, and the mean of each protein with at least three sites in both tissues
ph <- S[assay == "PHOSPHO" & residual_df >= 20]; ts <- sort(unique(ph$tissue)); cb <- combn(ts, 2)
BT <- rbindlist(lapply(seq_len(ncol(cb)), function(i) { a <- ph[tissue == cb[1, i]]; b <- ph[tissue == cb[2, i]]; m <- merge(a[, .(feature_id, ra = effective_correlation)], b[, .(feature_id, rb = effective_correlation)], by = "feature_id")
  pa_ <- a[, .(n = .N, ra = mean(effective_correlation)), by = protein][n >= 3]; pb_ <- b[, .(n = .N, rb = mean(effective_correlation)), by = protein][n >= 3]; mp <- merge(pa_, pb_, by = "protein")
  data.table(tissue_1 = cb[1, i], tissue_2 = cb[2, i], sites = nrow(m), spearman_sites = cor(m$ra, m$rb, method = "spearman"), proteins = nrow(mp), spearman_proteins = cor(mp$ra, mp$rb, method = "spearman")) }))
fwrite(BT, file.path(out, "motrpac_reproducibility_between_tissues.tsv"), sep = "\t"); print(B[, .(dataset, sites_df20, median_r, median_r_plex, effective_correlation, pairing_threshold)]); print(BT)
