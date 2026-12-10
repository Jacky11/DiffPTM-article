# Review-requested agreement analyses on the biological datasets:
# slope/intercept/RMSE of usage log2FC between strategies, absolute differences, SE ratios,
# p-value correlation, overlap of calls at several FDR levels, Bland-Altman figure,
# tested-universe breakdown and distribution of the within-sample correlation.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
source("scripts/theme.R")
out <- "results/review"; dir.create(out, showWarnings = FALSE)

lab <- c(limma_fixed = "Per-site paired single model (default)", limma = "Consensus single model", limma_unpaired = "Unpaired single model",
         msqrob2ptm = "msqrob2PTM (harmonised)", msstatsptm = "MSstatsPTM (harmonised)")

agreement <- function(res, dataset) {
  dpu <- res[analysis == "ptm_DPU" & !is.na(pvalue)]
  meths <- intersect(names(lab), unique(dpu$method))
  pairs <- CJ(a = meths, b = meths)[match(a, meths) < match(b, meths)]
  rbindlist(lapply(unique(dpu$contrast), function(ct) {
    d <- dpu[contrast == ct]
    rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
      A <- d[method == pairs$a[k]]; B <- d[method == pairs$b[k]]
      m <- merge(A, B, by = "feature_id", suffixes = c("_a", "_b"))
      fit <- lm(log2FC_b ~ log2FC_a, data = m)
      diff <- m$log2FC_b - m$log2FC_a
      ov <- function(alpha) {
        ca <- m$adj_pvalue_a < alpha; cb <- m$adj_pvalue_b < alpha
        list(sum(ca), sum(cb), sum(ca & cb), sum(ca & cb) / sum(ca | cb))
      }
      o5 <- ov(0.05); o1 <- ov(0.01); o10 <- ov(0.10)
      data.table(dataset = dataset, contrast = ct, a = pairs$a[k], b = pairs$b[k], n_common = nrow(m),
                 pearson_fc = cor(m$log2FC_a, m$log2FC_b), spearman_fc = cor(m$log2FC_a, m$log2FC_b, method = "spearman"),
                 slope = unname(coef(fit)[2]), intercept = unname(coef(fit)[1]),
                 rmse_fc = sqrt(mean(diff^2)), mean_diff = mean(diff), sd_diff = sd(diff),
                 median_abs_diff = median(abs(diff)), p95_abs_diff = unname(quantile(abs(diff), 0.95)),
                 frac_abs_diff_gt_0.25 = mean(abs(diff) > 0.25),
                 median_se_ratio_b_over_a = median(m$se_b / m$se_a), iqr_se_ratio_lo = unname(quantile(m$se_b / m$se_a, 0.25)),
                 iqr_se_ratio_hi = unname(quantile(m$se_b / m$se_a, 0.75)),
                 spearman_p = cor(m$pvalue_a, m$pvalue_b, method = "spearman"),
                 spearman_t = cor(abs(m$statistic_a), abs(m$statistic_b), method = "spearman"),
                 calls_a_1 = o1[[1]], calls_b_1 = o1[[2]], both_1 = o1[[3]], jaccard_1 = o1[[4]],
                 calls_a_5 = o5[[1]], calls_b_5 = o5[[2]], both_5 = o5[[3]], jaccard_5 = o5[[4]],
                 calls_a_10 = o10[[1]], calls_b_10 = o10[[2]], both_10 = o10[[3]], jaccard_10 = o10[[4]])
    }))
  }))
}

za <- readRDS("results/real/atg16l1_results.rds")
# the default per-site paired model (scripts/review_fixed_fits.R) joins the strategies of the result files
addfx <- function(z, d) { r <- as.data.table(z$res); fx <- fread(file.path(out, paste0(d, "_limma_fixed.tsv")))
  z$res <- rbind(r[method != "limma_fixed"], fx[, intersect(names(r), names(fx)), with = FALSE], fill = TRUE); z }
za <- addfx(za, "atg16l1")
ag <- agreement(za$res, "Atg16l1")
fwrite(ag, file.path(out, "agreement_metrics.tsv"), sep = "\t")

# Numbers quoted in the text
options(width = 220)
cat("\n== Agreement vs the default per-site paired single model ==\n")
print(ag[a == "limma_fixed", .(dataset, contrast, b, n_common, r = round(pearson_fc, 4), slope = round(slope, 3), intercept = round(intercept, 3),
                         rmse = round(rmse_fc, 3), med_abs = round(median_abs_diff, 3), p95_abs = round(p95_abs_diff, 3),
                         se_ratio = round(median_se_ratio_b_over_a, 2), rho_p = round(spearman_p, 3),
                         calls_a_5, calls_b_5, both_5, jacc5 = round(jaccard_5, 2))])

# ---- Bland-Altman style figure (Atg16l1 KO vs WT late) ------------------------------------
ba_data <- function(res, ct, dataset) {
  dpu <- res[analysis == "ptm_DPU" & !is.na(pvalue) & contrast == ct]
  A <- dpu[method == "limma_fixed"]
  rbindlist(lapply(c("limma", "limma_unpaired", "msqrob2ptm", "msstatsptm"), function(b) {
    m <- merge(A, dpu[method == b], by = "feature_id", suffixes = c("_a", "_b"))
    m[, .(dataset = dataset, other = lab[b], n_sites = nrow(m), mean_fc = (log2FC_a + log2FC_b) / 2, diff = log2FC_b - log2FC_a,
          se_ratio = se_b / se_a, called = fifelse(adj_pvalue_a < 0.05 & adj_pvalue_b < 0.05, "both",
                     fifelse(adj_pvalue_a < 0.05, "default only", fifelse(adj_pvalue_b < 0.05, "other only", "neither"))))]
  }))
}
ba <- ba_data(za$res, "KO_vs_WT_Late", "Atg16l1, cKO vs WT (late)")
ba[, other := factor(other, levels = lab[-1])]
ba[, called := factor(called, levels = c("neither", "both", "default only", "other only"))]
cols <- c(neither = "grey75", both = "#1b7837", `default only` = "#2166ac", `other only` = "#d6604d")
pA <- ggplot(ba, aes(mean_fc, diff, colour = called)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_point(size = 0.6, alpha = 0.6) +
  facet_grid(dataset ~ other, scales = "free") +
  geom_text(data = unique(ba[, .(dataset, other, n_sites)]), aes(x = -Inf, y = Inf, label = sprintf("n = %s sites tested by both", format(n_sites, big.mark = ","))), inherit.aes = FALSE, hjust = -0.05, vjust = 1.5, size = 2.6, colour = "grey30") +
  scale_colour_manual(values = cols, name = "Called at 5 % FDR") +
  labs(x = "Mean usage log2 fold change of the two strategies", y = "Difference (other − per-site paired default)") +
  theme_paper() + theme(legend.position = "bottom", strip.text.y = element_text(size = 7)) + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
pB <- ggplot(ba, aes(se_ratio, fill = other)) + geom_histogram(bins = 60, colour = NA) +
  geom_vline(xintercept = 1, colour = "grey40") + facet_grid(dataset ~ other, scales = "free_y") +
  scale_x_log10(breaks = c(0.5, 0.7, 1, 1.5, 2), limits = c(0.4, 2.6)) + scale_fill_manual(values = c("#2a78d6", "#92c5de", "#5aae61", "#f4a582"), guide = "none") +
  labs(x = "Standard error ratio (other / per-site paired default), log scale", y = "Sites") + theme_paper() + theme(strip.text.y = element_text(size = 7))
g <- (pA / pB) + patchwork::plot_layout(heights = c(1.3, 1)) + patchwork::plot_annotation(tag_levels = "A")
ggsave("figures/FigS_agreement.pdf", g, width = 11, height = 9); ggsave("figures/FigS_agreement.png", g, width = 11, height = 9, dpi = 200, bg = "white")

# ---- Tested universe breakdown (Atg16l1) ------------------------------------------------
universe <- function(z, dataset, min_n = 2) {
  x <- z$x; ann <- x$annotation$ptm; grp <- ann$condition[match(colnames(x$ptm$intensity), ann$sample)]
  meta <- as.data.table(x$ptm$meta)
  prot_ids <- rownames(x$protein$intensity)
  first_acc <- vapply(strsplit(meta$protein_ids, x$ptm$sep, fixed = TRUE), function(v) sub("-\\d+$", "", v[1]), "")
  in_proteome <- vapply(strsplit(meta$protein_ids, x$ptm$sep, fixed = TRUE), function(v) any(sub("-\\d+$", "", v) %in% sub("-\\d+$", "", unlist(strsplit(prot_ids, x$protein$sep, fixed = TRUE)))), NA)
  has_parent <- !is.na(meta$matched_protein) & nzchar(meta$matched_protein) & rowSums(!is.na(x$ptm$protein_intensity)) > 0
  multi <- meta$n_matched_protein > 1
  P <- x$ptm$protein_intensity; S <- x$ptm$intensity
  obs_per_group <- function(M) sapply(unique(grp), function(g) rowSums(!is.na(M[, grp == g, drop = FALSE])))
  sP <- obs_per_group(P); sS <- obs_per_group(S)
  prot_ok_all <- rowSums(sP >= min_n) == ncol(sP); site_ok_all <- rowSums(sS >= min_n) == ncol(sS)
  dpu <- z$res[analysis == "ptm_DPU" & !is.na(pvalue)]
  tested <- dcast(dpu[, .N, by = .(feature_id, method)], feature_id ~ method, value.var = "N")
  data.table(dataset = dataset,
             sites = nrow(meta),
             multiple_parents = sum(multi, na.rm = TRUE),
             no_parent_identifier_in_proteome = sum(!in_proteome),
             parent_identified_not_quantified = sum(in_proteome & !has_parent),
             parent_quantified = sum(has_parent),
             parent_quantified_lt_min_in_some_group = sum(has_parent & !prot_ok_all),
             site_lt_min_in_some_group = sum(!site_ok_all),
             tested_any_contrast_limma = sum(!is.na(tested$limma)),
             tested_any_contrast_msqrob2ptm = sum(!is.na(tested$msqrob2ptm)),
             tested_any_contrast_msstatsptm = sum(!is.na(tested$msstatsptm)))
}
u <- universe(za, "Atg16l1")
fwrite(u, file.path(out, "tested_universe.tsv"), sep = "\t"); print(t(u))

# ---- Within-sample correlation: distribution and n pairs -------------------------------------------
cor_dist <- function(z, dataset, min_pairs) {
  x <- z$x; ann <- x$annotation$ptm; grp <- ann$condition[match(colnames(x$ptm$intensity), ann$sample)]
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity
  cS <- S; cP <- P
  for (g in unique(grp)) { j <- grp == g
    cS[, j] <- S[, j, drop = FALSE] - rowMeans(S[, j, drop = FALSE], na.rm = TRUE)
    cP[, j] <- P[, j, drop = FALSE] - rowMeans(P[, j, drop = FALSE], na.rm = TRUE) }
  n_pairs <- rowSums(!is.na(cS) & !is.na(cP))
  r <- vapply(seq_len(nrow(S)), function(i) if (n_pairs[i] >= min_pairs) suppressWarnings(cor(cS[i, ], cP[i, ], use = "complete.obs")) else NA_real_, 0)
  pooled <- cor(as.vector(cS), as.vector(cP), use = "complete.obs")
  set.seed(1); bm <- replicate(2000, median(sample(r[!is.na(r)], replace = TRUE)))
  data.table(dataset = dataset, min_pairs = min_pairs, n_sites_total = nrow(S), n_sites_with_estimate = sum(!is.na(r)),
             median_n_pairs = median(n_pairs[!is.na(r)]),
             median_rho = median(r, na.rm = TRUE), boot_ci_lo = quantile(bm, 0.025), boot_ci_hi = quantile(bm, 0.975),
             q10 = quantile(r, 0.1, na.rm = TRUE), q25 = quantile(r, 0.25, na.rm = TRUE), q75 = quantile(r, 0.75, na.rm = TRUE), q90 = quantile(r, 0.9, na.rm = TRUE),
             frac_positive = mean(r > 0, na.rm = TRUE), pooled_rho = pooled)
}
cd <- rbind(cor_dist(za, "Atg16l1", 10), cor_dist(za, "Atg16l1", 16))
fwrite(cd, file.path(out, "correlation_distribution.tsv"), sep = "\t"); print(cd)

# ---- Spike-in: binomial confidence intervals for sensitivity per contrast -------------------------
sp <- fread("results/spikein_by_contrast.tsv")[fdr == 0.05 & analysis == "ptm_DPU" & !is.na(sensitivity)]
wilson <- function(p, n, z = 1.96) { c <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); c(c - h, c + h) }
sp[, n_heavy := 40L]
sp[, c("sens_lo", "sens_hi") := as.list(wilson(sensitivity, 40)), by = seq_len(nrow(sp))]
fwrite(sp, file.path(out, "spikein_sensitivity_ci.tsv"), sep = "\t"); print(sp[, .(method, contrast, sensitivity, sens_lo = round(sens_lo, 2), sens_hi = round(sens_hi, 2))])
spo <- fread("results/spikein.tsv")[fdr == 0.05]
spo[, c("sens_lo", "sens_hi") := as.list(wilson(sensitivity, 200)), by = seq_len(nrow(spo))]
print(spo[, .(method, sensitivity, sens_lo = round(sens_lo, 3), sens_hi = round(sens_hi, 3), background_rate)])

# ---- Excel for supplement ----
wb <- createWorkbook()
addWorksheet(wb, "README"); writeData(wb, "README", data.frame(c(
  "Agreement between strategies on the biological datasets (usage analysis, sites tested by both strategies of a pair).",
  "agreement: per dataset, contrast and pair of strategies (a, b): Pearson/Spearman correlation of log2FC, OLS slope and intercept of b on a, RMSE and mean/SD of b - a (Bland-Altman), median and 95th percentile of |b - a|, median SE ratio b/a, Spearman correlation of p-values and |t|, calls and overlap at FDR 1, 5, 10 %.",
  "tested_universe: breakdown of the sites by matching and observation status.",
  "correlation: distribution of the per-site within-sample site-protein correlation.",
  "spikein_ci: Wilson 95 % confidence intervals of the heavy-site sensitivity (40 sites per contrast).")))
addWorksheet(wb, "agreement"); writeData(wb, "agreement", ag)
addWorksheet(wb, "tested_universe"); writeData(wb, "tested_universe", u)
addWorksheet(wb, "correlation"); writeData(wb, "correlation", cd)
addWorksheet(wb, "spikein_ci"); writeData(wb, "spikein_ci", sp)
saveWorkbook(wb, "source_data/Table_S7_agreement.xlsx", overwrite = TRUE)
