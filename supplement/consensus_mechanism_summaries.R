# Summaries and Fig. S16 for (A) the mechanism of the excess FDP of the all-observation consensus fit,
# (B) two samples per condition, (C) departures from the simulation model (clustering, condition-specific rho,
# heterogeneous variances, unbalanced design and missingness, unmodelled batches, loading offsets with
# normalisation, outlying values). Inputs (folder DIFFPTM_BENCH): mechanism_*, additional/additional_{n2,scenarios}_*.
# Run from the draft folder: Rscript scripts/consensus_mechanism_summaries.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("scripts/theme.R"); options(width = 220); out <- "results/checks"; b <- Sys.getenv("DIFFPTM_BENCH", "benchmark/results")
ci <- function(v) 1.96 * stats::sd(v) / sqrt(length(v))
# Non-parametric (percentile) bootstrap interval of a mean over datasets, fixed seed
bci <- function(v, B = 4000) { if (length(v) < 2) return(c(NA_real_, NA_real_)); set.seed(1)
  unname(stats::quantile(replicate(B, mean(sample(v, replace = TRUE))), c(0.025, 0.975))) }
lab <- c(per_site = "per-site paired (default)", consensus_complete = "consensus, complete pairs", consensus = "consensus, all observations",
         unpaired = "unpaired (moderated)", unpaired_ordinary = "unpaired, ordinary t", msqrob2ptm = "msqrob2PTM", msqrob2ptm_nonrobust = "msqrob2PTM, least squares",
         msstatsptm = "MSstatsPTM", no_correction = "no correction")
cols <- setNames(c("#0b3d7a", "#2a78d6", "#c3d9f2", "#7fb0ea", "#bdbdbd", "#1baf7a", "#8fd8bb", "#eb6834", "#8c8c8c"), lab)

# ---- A. mechanism ----
mm <- fread(file.path(b, "mechanism_metrics.tsv"))[analysis == "ptm_DPU" & fdr == 0.05]
mm[, zero := n_called == 0]; mm[is.na(observed_fdr), observed_fdr := 0]
MS <- mm[, .(n = .N, sensitivity = mean(sensitivity), sens_ci = ci(sensitivity), mean_fdp = mean(observed_fdr), fdp_ci = ci(observed_fdr),
             median_fdp = median(observed_fdr), zero_call = sum(zero)), by = .(n_rep, rate, pi_mcar, rho, method)][order(n_rep, rate, pi_mcar, rho, method)]
s <- fread(file.path(b, "mechanism_sites.tsv.gz"))
s[, stratum := fifelse(site_only + protein_only > 0, "incomplete pairs", "complete pairs")]
ST <- s[positive == 0 & !is.na(pvalue), .(n_sites = .N, p_below_001 = mean(pvalue < 0.01), called_5pct = mean(adj_pvalue < 0.05, na.rm = TRUE)),
        by = .(n_rep, rate, pi_mcar, rho, method, stratum)][order(n_rep, rate, pi_mcar, rho, method, stratum)]
frac_inc <- s[method == "consensus" & !is.na(pvalue), .(fraction_incomplete = mean(stratum == "incomplete pairs")), by = .(n_rep, rate, pi_mcar, rho)]
ST <- merge(ST, frac_inc, by = c("n_rep", "rate", "pi_mcar", "rho"))
fwrite(MS, file.path(out, "mechanism_summary.tsv"), sep = "\t"); fwrite(ST, file.path(out, "mechanism_strata.tsv"), sep = "\t")
cat("== A. mechanism: mean FDP and sensitivity ==\n")
print(dcast(MS, n_rep + rate + pi_mcar + rho ~ method, value.var = "mean_fdp"), digits = 3)
print(dcast(MS, n_rep + rate + pi_mcar + rho ~ method, value.var = "sensitivity"), digits = 3)
cat("\n== null p < 0.01 by stratum (pooled over the high-correlation settings) ==\n")
print(ST[rho == 0.9, .(p_below_001 = round(weighted.mean(p_below_001, n_sites), 4), n = sum(n_sites)), by = .(method, stratum)][order(stratum, method)])

# ---- B. two samples per condition ----
n2 <- fread(file.path(b, "additional", "additional_n2_metrics.tsv"))[analysis == "ptm_DPU" & fdr == 0.05]
n2[, zero := n_called == 0]; n2[is.na(observed_fdr), observed_fdr := 0]
N2 <- n2[, .(n = .N, sensitivity = mean(sensitivity), sens_ci = ci(sensitivity), mean_fdp = mean(observed_fdr), fdp_ci = ci(observed_fdr),
             median_fdp = median(observed_fdr), fdp_given_calls = mean(observed_fdr[!zero]), zero_call = sum(zero), median_calls = as.numeric(median(n_called)),
             median_tested = as.numeric(median(n_tested))), by = .(method, rho)][order(method, rho)]
fwrite(N2, file.path(out, "n2_summary.tsv"), sep = "\t")
cat("\n== B. two samples per condition ==\n"); print(N2, digits = 3)

# ---- C. departures from the simulation model ----
sc <- rbind(fread(file.path(b, "additional", "additional_scenarios_metrics.tsv")), fread(file.path(b, "additional_loading", "additional_scenarios_metrics.tsv"))[scenario != "loading_normalised"],
            fill = TRUE)[analysis == "ptm_DPU" & fdr == 0.05]
sc <- unique(sc, by = c("id", "method"))   # the loading variants are also part of the default scenarios since the package update: keep one copy
sc[, zero := n_called == 0]; sc[is.na(observed_fdr), observed_fdr := 0]
sc[, design := fifelse(n_rep == 35, "3 vs 5", paste(n_rep, "vs", n_rep))]
SC <- sc[, .(n = .N, sensitivity = mean(sensitivity), sens_ci = ci(sensitivity), mean_fdp = mean(observed_fdr), fdp_ci = ci(observed_fdr),
             max_fdp = max(observed_fdr), zero_call = sum(zero), median_tested = as.numeric(median(n_tested))), by = .(scenario, design, method)]
cls <- rbind(fread(file.path(b, "additional", "additional_scenarios_classes.tsv")), fread(file.path(b, "additional_loading", "additional_scenarios_classes.tsv"))[scenario != "loading_normalised"])[, .(n = mean(n)), by = .(scenario, class)]
fwrite(SC, file.path(out, "scenarios_summary.tsv"), sep = "\t"); fwrite(sc, file.path(out, "scenarios_metrics.tsv"), sep = "\t")
fwrite(dcast(cls, scenario ~ class, value.var = "n"), file.path(out, "scenarios_classes.tsv"), sep = "\t")
cat("\n== C. scenarios: mean FDP ==\n"); print(dcast(SC, scenario + design ~ method, value.var = "mean_fdp"), digits = 2)
cat("\n== C. scenarios: sensitivity ==\n"); print(dcast(SC, scenario + design ~ method, value.var = "sensitivity"), digits = 2)
cat("\n== truth classes per scenario (mean counts) ==\n"); print(dcast(cls, scenario ~ class, value.var = "n"))

# ---- D. realistic variances: heterogeneous over sites (hetero), site variance > protein variance (site_var), both ----
rv <- rbind(fread(file.path(b, "additional", "additional_hetero_metrics.tsv")), fread(file.path(b, "additional", "additional_variance_metrics.tsv")), fill = TRUE)[analysis == "ptm_DPU" & fdr == 0.05]
rv[, zero := n_called == 0]; rv[is.na(observed_fdr), observed_fdr := 0]
RV <- rv[, .(n = .N, sensitivity = mean(sensitivity), sens_ci = ci(sensitivity), mean_fdp = mean(observed_fdr), fdp_ci = ci(observed_fdr),
             fdp_boot_lo = bci(observed_fdr)[1], fdp_boot_hi = bci(observed_fdr)[2], fdp_given_calls = if (any(!zero)) mean(observed_fdr[!zero]) else NA_real_, zero_call = sum(zero), median_calls = as.numeric(median(n_called))),
         by = .(scenario, n_rep, rho, method)][order(scenario, n_rep, rho, method)]
dfm <- rbind(fread(file.path(b, "additional", "additional_hetero_df.tsv")), fread(file.path(b, "additional", "additional_variance_df.tsv")), fill = TRUE)
DF <- dfm[, .(median_total_df = median(df)), by = .(scenario, n_rep, method)]
fwrite(RV, file.path(out, "realistic_variance_summary.tsv"), sep = "\t"); fwrite(DF, file.path(out, "realistic_variance_df.tsv"), sep = "\t")
cat("\n== D. realistic variances: mean FDP ==\n"); print(dcast(RV, scenario + n_rep + rho ~ method, value.var = "mean_fdp"), digits = 2)
cat("\n== D. sensitivity ==\n"); print(dcast(RV, scenario + n_rep + rho ~ method, value.var = "sensitivity"), digits = 2)
# pooled over rho and 3/5 samples, with bootstrap intervals over datasets (Table 3)
RVP <- rv[n_rep >= 3, .(datasets = .N, mean_fdp = mean(observed_fdr), fdp_lo = bci(observed_fdr)[1], fdp_hi = bci(observed_fdr)[2],
                        sensitivity = mean(sensitivity), sens_lo = bci(sensitivity)[1], sens_hi = bci(sensitivity)[2]), by = .(scenario, method)]
fwrite(RVP, file.path(out, "realistic_variance_pooled.tsv"), sep = "\t")
cat("\n== D. pooled with bootstrap intervals ==\n"); print(RVP, digits = 3)
cat("\n== D. pooled over rho (n_rep >= 3) ==\n"); print(dcast(RV[n_rep >= 3, .(fdp = weighted.mean(mean_fdp, n), sens = weighted.mean(sensitivity, n)), by = .(scenario, method)], scenario ~ method, value.var = c("fdp", "sens")), digits = 2)

# ---- E. negative within-sample correlation ----
ng <- fread(file.path(b, "additional", "additional_negative_metrics.tsv"))[analysis == "ptm_DPU" & fdr == 0.05]
ng[is.na(observed_fdr), observed_fdr := 0]
NG <- ng[, .(n = .N, sensitivity = mean(sensitivity), sens_lo = bci(sensitivity)[1], sens_hi = bci(sensitivity)[2], mean_fdp = mean(observed_fdr),
             fdp_lo = bci(observed_fdr)[1], fdp_hi = bci(observed_fdr)[2], zero_call = sum(n_called == 0)), by = .(n_rep, rho, method)][order(n_rep, rho, method)]
fwrite(NG, file.path(out, "negative_correlation_summary.tsv"), sep = "\t")
cat("\n== E. negative correlation ==\n"); print(NG, digits = 3)

# ---- Fig. S16 ----
pa <- ST[rho == 0.9 & method %in% c("per_site", "consensus_complete", "consensus"),
         .(p = weighted.mean(p_below_001, n_sites)), by = .(method, stratum, setting = sprintf("%d vs %d\n%d %% missing%s", n_rep, n_rep, round(100 * rate), fifelse(rate == 0.4, sprintf("\nMCAR %g", pi_mcar), "\n")))]
pa[, stratum := fifelse(stratum == "complete pairs", "complete", "unpaired\nvalues")]
pa[, method := factor(lab[method], levels = lab)]
pA <- ggplot(pa, aes(stratum, p, fill = method)) + geom_col(position = position_dodge(0.75), width = 0.7) + geom_hline(yintercept = 0.01, linetype = 3) +
  facet_wrap(~ setting, nrow = 1) + scale_fill_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "null sites with p < 0.01 (nominal 0.01)", title = expression("A  Null p-values by pair completeness (" * rho[bio] * " = 0.9)")) +
  theme_paper(8) + theme(legend.position = "bottom", axis.text.x = element_text(size = 6.5), strip.text = element_text(size = 7))
pb <- N2[method != "no_correction"]; pb[, method := factor(lab[method], levels = lab)]
pB <- ggplot(pb, aes(mean_fdp, sensitivity, colour = method, shape = factor(rho))) +
  geom_vline(xintercept = 0.05, linetype = 3) + geom_errorbarh(aes(xmin = mean_fdp - fdp_ci, xmax = mean_fdp + fdp_ci), height = 0, alpha = 0.5) +
  geom_point(size = 2.2) + scale_colour_manual(values = cols, name = NULL) + scale_shape_discrete(name = expression(rho[bio])) +
  labs(x = "mean FDP (nominal 5 % FDR)", y = "sensitivity", title = "B  Two samples per condition") + theme_paper(8) + theme(legend.position = "right")
keep <- c("per_site", "consensus_complete", "consensus", "unpaired", "unpaired_ordinary", "msqrob2ptm", "msqrob2ptm_nonrobust")
pc <- SC[method %in% keep]; pc[, method := factor(lab[method], levels = lab[keep])]
sc_lab <- c(baseline = "baseline", clustering = "sites clustered on proteins", rho_by_condition = "correlation 0.9 / 0.1 by condition",
            heterogeneous_variance = "heterogeneous variances", unbalanced_3v5 = "unbalanced design", unbalanced_missingness = "missingness 20 % / 40 %",
            batch = "unmodelled batches", loading_none = "PTM loading offsets, not normalised", loading_normalised = "PTM loading offsets, per-condition centring",
            loading_global = "PTM loading offsets, global centring", outliers_2pc = "2 % outlying values", outliers_5pc = "5 % outlying values")
pc[, scenario := factor(sc_lab[scenario], levels = rev(sc_lab))]
pC1 <- ggplot(pc, aes(mean_fdp, scenario, colour = method)) + geom_vline(xintercept = 0.05, linetype = 3) +
  geom_point(size = 1.8, position = position_dodge(width = 0.7)) + facet_wrap(~ design, nrow = 1) + scale_colour_manual(values = cols, name = NULL) +
  labs(x = "mean FDP (nominal 5 % FDR)", y = NULL, title = "C  Departures from the simulation model") + theme_paper(8)
pC2 <- ggplot(pc, aes(sensitivity, scenario, colour = method)) + geom_point(size = 1.8, position = position_dodge(width = 0.7)) + facet_wrap(~ design, nrow = 1) +
  scale_colour_manual(values = cols, name = NULL) + labs(x = "sensitivity", y = NULL) + theme_paper(8)
sv_lab <- c(hetero = "heterogeneous\nvariances", site_var = "site variance\n6 x protein's", site_var_hetero = "both")
keepD <- c("per_site", "consensus_complete", "unpaired", "msqrob2ptm", "msstatsptm")
pd <- RV[method %in% keepD & n_rep >= 3]; pd[, method := factor(lab[method], levels = lab[keepD])]
pd[, scen := factor(sv_lab[scenario], levels = sv_lab)]; pd[, design := paste(n_rep, "vs", n_rep)]
pD <- ggplot(pd, aes(mean_fdp, sensitivity, colour = method, shape = factor(rho))) + geom_vline(xintercept = 0.05, linetype = 3) +
  geom_errorbarh(aes(xmin = fdp_boot_lo, xmax = fdp_boot_hi), height = 0, alpha = 0.4) + geom_point(size = 2) + facet_grid(design ~ scen) + scale_colour_manual(values = cols, name = NULL) + scale_shape_discrete(name = expression(rho[bio])) +
  coord_cartesian(xlim = c(0, 0.3)) + labs(x = "mean FDP (nominal 5 % FDR)", y = "sensitivity",
  title = "D  Realistic variances (bars: bootstrap 95 % intervals over datasets)") + theme_paper(8)
keepE <- c("per_site", "consensus_complete", "unpaired", "unpaired_ordinary", "msqrob2ptm")
pe <- NG[method %in% keepE]; pe[, method := factor(lab[method], levels = lab[keepE])]; pe[, design := paste(n_rep, "vs", n_rep)]
pE <- ggplot(pe, aes(mean_fdp, sensitivity, colour = method, shape = factor(rho))) + geom_vline(xintercept = 0.05, linetype = 3) +
  geom_errorbarh(aes(xmin = fdp_lo, xmax = fdp_hi), height = 0, alpha = 0.4) + geom_point(size = 2) + facet_wrap(~ design, nrow = 1) +
  scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = c(17, 15), name = expression(rho[bio])) +
  labs(x = "mean FDP (nominal 5 % FDR)", y = "sensitivity", title = "E  Negative within-sample correlation") + theme_paper(8)
gl <- guides(colour = guide_legend(nrow = 3, byrow = TRUE))
pB <- pB + gl; pC1 <- pC1 + gl; pC2 <- pC2 + gl; pD <- pD + gl; pE <- pE + gl
g <- pA / (pB) / (pC1 / pC2 + plot_layout(guides = "collect")) / pD + plot_layout(heights = c(0.7, 0.7, 1.8, 1.1)) & theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(3, "mm"))
ggsave("figures/FigS_consensus_mechanism_sims.pdf", g, width = 190, height = 340, units = "mm"); ggsave("figures/FigS_consensus_mechanism_sims.png", g, width = 190, height = 340, units = "mm", dpi = 200, bg = "white")
# two pages for the Supplementary Information (A-C, D)
g1 <- pA / pB / (pC1 / pC2 + plot_layout(guides = "collect")) + plot_layout(heights = c(0.7, 0.7, 1.8)) & theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(3, "mm"))
ggsave("figures/FigS_consensus_mechanism_sims_p1.png", g1, width = 190, height = 250, units = "mm", dpi = 200, bg = "white")
g2 <- pD / pE + plot_layout(heights = c(1.4, 0.8)) & theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(3, "mm"))
ggsave("figures/FigS_consensus_mechanism_sims_p2.png", g2, width = 190, height = 200, units = "mm", dpi = 200, bg = "white")
cat("Fig. S16 written\n")
