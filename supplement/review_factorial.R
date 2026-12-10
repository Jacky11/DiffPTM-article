# Figures and numbers for the pairing x moderation factorial (Fig. S11) and the sensitivity analyses
# (Fig. S13: unit coefficient beta, heterogeneous rho, summarisation filter). Inputs: results/review/factorial_*.tsv,
# results/review/sensitivity_*.tsv (from inst/benchmark/run_factorial.R and run_sensitivity.R).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
source("scripts/theme.R")
options(width = 220)
out <- "results/review"

# ---------------------------------------------------------------- factorial ------------------------------------
fm <- fread(file.path(out, "factorial_metrics.tsv"))[analysis == "ptm_DPU" & fdr == 0.05]
# review 4: the consensus model on complete pairs on the same datasets, from the grid part of run_review4_sims.R
gcc <- fread(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "review4/review4_grid_metrics.tsv"))[method == "consensus_complete" & analysis == "ptm_DPU" & fdr == 0.05 & rate %in% c(0.2, 0.4)]
gcc[, `:=`(id = sub("^grid_", "", id), method = "paired_random_complete_moderated")][, scenario := NULL]
fm <- rbind(fm, gcc[, intersect(names(fm), names(gcc)), with = FALSE], fill = TRUE)
fm[is.na(observed_fdr), observed_fdr := 0]                                   # FDP = 0 when nothing is called
fm[, pairing := fifelse(grepl("^unpaired", method), "unpaired", fifelse(grepl("fixed", method), "per-site (default)",
                fifelse(grepl("complete", method), "consensus, complete pairs", "consensus, all observations")))]
fm[, moderation := fifelse(grepl("moderated", method), "moderated", "ordinary t")]
fs <- fm[, .(n = .N, sensitivity = mean(sensitivity), fdp = mean(observed_fdr, na.rm = TRUE), fdp_q90 = quantile(observed_fdr, 0.9, na.rm = TRUE),
             calls = as.numeric(median(n_called)), auc = mean(auc)), by = .(method, pairing, moderation, n_rep, rate, rho)][order(n_rep, rate, rho, pairing, moderation)]
fwrite(fs, file.path(out, "factorial_summary.tsv"), sep = "\t")
cat("\n== factorial, 20 % missing (pooled over MCAR fractions) ==\n")
print(fs[rate == 0.2, .(n_rep, rho, pairing, moderation, n, sens = round(sensitivity, 3), fdp = round(fdp, 3), calls)])
cat("\n== factorial, 40 % missing ==\n")
print(fs[rate == 0.4, .(n_rep, rho, pairing, moderation, n, sens = round(sensitivity, 3), fdp = round(fdp, 3), calls)])
# averages over the grid of each factor
cat("\n== main effects (mean sensitivity / FDP over the whole factorial grid) ==\n")
print(fm[, .(sens = round(mean(sensitivity), 3), fdp = round(mean(observed_fdr, na.rm = TRUE), 3)), by = .(pairing, moderation)])
print(fm[, .(sens = round(mean(sensitivity), 3), fdp = round(mean(observed_fdr, na.rm = TRUE), 3)), by = .(n_rep, pairing, moderation)][order(n_rep)])

fp <- fs[rate == 0.2]
fp[, pairing := factor(pairing, levels = c("unpaired", "per-site (default)", "consensus, complete pairs", "consensus, all observations"))]
fp[, rep_lab := paste0(n_rep, " vs ", n_rep, " samples")]
cols <- c("ordinary t" = "#c9c9c9", "moderated" = "#2a78d6")
pA <- ggplot(fp, aes(factor(rho), sensitivity, fill = moderation)) + geom_col(position = position_dodge(0.7), width = 0.65) +
  facet_grid(rep_lab ~ pairing) + scale_fill_manual(values = cols) + ylim(0, 1) +
  labs(x = expression("simulated correlation " * rho[bio]), y = "Sensitivity at 5 % FDR") + theme_paper()
pB <- ggplot(fp, aes(factor(rho), fdp, fill = moderation)) + geom_col(position = position_dodge(0.7), width = 0.65) +
  geom_hline(yintercept = 0.05, linetype = 3) + facet_grid(rep_lab ~ pairing) + scale_fill_manual(values = cols) +
  labs(x = expression("simulated correlation " * rho[bio]), y = "Mean false discovery proportion (nominal 5 %)") + theme_paper()
g <- (pA / pB) + patchwork::plot_layout(guides = "collect") + patchwork::plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
ggsave("figures/FigS_factorial.pdf", g, width = 10, height = 8); ggsave("figures/FigS_factorial.png", g, width = 10, height = 8, dpi = 200, bg = "white")

# ---------------------------------------------------------------- sensitivity ----------------------------------
sm <- rbind(fread(file.path(out, "sensitivity_metrics.tsv")), fread(file.path(out, "sensitivity_cc_metrics.tsv"))[method == "paired_random_complete"], fill = TRUE)[analysis == "ptm_DPU" & fdr == 0.05]
sb <- rbind(fread(file.path(out, "sensitivity_by_class.tsv")), fread(file.path(out, "sensitivity_cc_by_class.tsv"))[method == "paired_random_complete"], fill = TRUE)[analysis == "ptm_DPU" & fdr == 0.05]
sm[is.na(observed_fdr), observed_fdr := 0]
lab <- c(paired_fixed = "Per-site paired single model (default)", paired_random_complete = "Consensus single model", paired_random = "Consensus, all observations",
         unpaired = "Unpaired single model", msqrob2ptm = "msqrob2PTM (harmonised)", no_correction = "No correction")
short <- setNames(c("per-site (default)", "consensus", "consensus, all obs.", "unpaired", "msqrob2PTM", "no correction"), lab)
sm[, method_lab := factor(lab[method], levels = lab)]; sb[, method_lab := factor(lab[method], levels = lab)]
cols5 <- setNames(c("#0b3d7a", "#2a78d6", "#c3d9f2", "#7fb0ea", "#1baf7a", "#8c8c8c"), lab)
shorten <- function(d) { d[, method_lab := factor(short[as.character(method_lab)], levels = short)]; d }

# A. beta
A <- sm[part == "A", .(n = .N, sensitivity = mean(sensitivity), fdp = mean(observed_fdr, na.rm = TRUE), bias = mean(fc_bias, na.rm = TRUE), rmse = mean(fc_rmse, na.rm = TRUE)), by = .(method, method_lab, beta, n_rep)][order(method, n_rep, beta)]
print(names(sb))
Ab <- sb[part == "A" & class == "protein_driven", .(protein_driven_called = mean(call_rate)), by = .(method, beta, n_rep)]
A <- merge(A, Ab, by = c("method", "beta", "n_rep"))
cat("\n== A. unit coefficient ==\n"); print(A[method != "no_correction", .(method, n_rep, beta, sens = round(sensitivity, 3), fdp = round(fdp, 3), pd_called = round(protein_driven_called, 3), bias = round(bias, 3))])
# B. heterogeneous rho
B <- sm[part == "B", .(n = .N, sensitivity = mean(sensitivity), fdp = mean(observed_fdr, na.rm = TRUE), fdp_max = max(observed_fdr, na.rm = TRUE)), by = .(method, method_lab, het, n_rep)][order(method, n_rep, het)]
cat("\n== B. heterogeneous rho (U(0, 0.9) vs constant 0.45) ==\n"); print(B[, .(method, n_rep, het, n, sens = round(sensitivity, 3), fdp = round(fdp, 3), fdp_max = round(fdp_max, 3))])
# C. filter
C <- sm[part == "C", .(n = .N, sensitivity = mean(sensitivity), fdp = mean(observed_fdr, na.rm = TRUE), bias = mean(fc_bias, na.rm = TRUE), rmse = mean(fc_rmse, na.rm = TRUE),
                       coverage = mean(ci_coverage, na.rm = TRUE), n_sites = mean(n_sites), n_proteins = mean(n_proteins),
                       feat_ptm = mean(mean_features_ptm), feat_prot = mean(mean_features_protein)), by = .(method, method_lab, filter, n_rep)][order(method, n_rep, filter)]
Cb <- sb[part == "C" & class == "protein_driven", .(protein_driven_called = mean(call_rate)), by = .(method, filter, n_rep)]
C <- merge(C, Cb, by = c("method", "filter", "n_rep"))
cat("\n== C. summarisation filter (rho 0.9, 40 % missing) ==\n"); print(C[method != "no_correction", .(method, n_rep, filter, sens = round(sensitivity, 3), fdp = round(fdp, 3), pd = round(protein_driven_called, 3), rmse = round(rmse, 3), cov = round(coverage, 3), feat_ptm = round(feat_ptm, 2), feat_prot = round(feat_prot, 2), n_sites = round(n_sites))])

fwrite(A, file.path(out, "sensitivity_beta_summary.tsv"), sep = "\t"); fwrite(B, file.path(out, "sensitivity_het_summary.tsv"), sep = "\t"); fwrite(C, file.path(out, "sensitivity_filter_summary.tsv"), sep = "\t")

Ap <- A[method != "no_correction"]; Ap[, rep_lab := paste0(n_rep, " vs ", n_rep)]
Ap <- Ap[method != "paired_random"]
p1 <- ggplot(Ap, aes(beta, fdp, colour = method_lab)) + geom_hline(yintercept = 0.05, linetype = 3) + geom_line() + geom_point() + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = cols5) + labs(x = expression(paste("protein coefficient ", beta)), y = "Mean FDP (nominal 5 %)", title = "A  Unit-coefficient assumption") + theme_paper()
p2 <- ggplot(Ap, aes(beta, protein_driven_called, colour = method_lab)) + geom_line() + geom_point() + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = cols5) + labs(x = expression(paste("protein coefficient ", beta)), y = "Protein-driven sites called", title = " ") + theme_paper()
Bp <- shorten(B[method != "no_correction"]); Bp[, rep_lab := paste0(n_rep, " vs ", n_rep)]; Bp[, rho_lab := fifelse(het, "rho ~ U(0, 0.9)", "rho = 0.45")]
p3 <- ggplot(Bp, aes(method_lab, fdp, fill = rho_lab)) + geom_col(position = position_dodge(0.7), width = 0.65) + geom_hline(yintercept = 0.05, linetype = 3) + facet_wrap(~ rep_lab) +
  scale_fill_manual(values = c("#9ec3ec", "#2a78d6")) + labs(x = NULL, y = "Mean FDP (nominal 5 %)", title = "B  Heterogeneous correlation") + theme_paper() + theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7))
p4 <- ggplot(Bp, aes(method_lab, sensitivity, fill = rho_lab)) + geom_col(position = position_dodge(0.7), width = 0.65) + facet_wrap(~ rep_lab) +
  scale_fill_manual(values = c("#9ec3ec", "#2a78d6")) + labs(x = NULL, y = "Sensitivity", title = " ") + theme_paper() + theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7))
Cp <- shorten(C[method != "no_correction"]); Cp[, rep_lab := paste0(n_rep, " vs ", n_rep)]; Cp[, filt_lab := fifelse(filter, "features observed in every condition", "all features")]
p5 <- ggplot(Cp, aes(method_lab, fdp, fill = filt_lab)) + geom_col(position = position_dodge(0.7), width = 0.65) + geom_hline(yintercept = 0.05, linetype = 3) + facet_wrap(~ rep_lab) +
  scale_fill_manual(values = c("#c9c9c9", "#2a78d6")) + labs(x = NULL, y = "Mean FDP (nominal 5 %)", title = "C  Summarisation filter (rho = 0.9, 40 % missing)") + theme_paper() + theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7))
p6 <- ggplot(Cp, aes(method_lab, sensitivity, fill = filt_lab)) + geom_col(position = position_dodge(0.7), width = 0.65) + facet_wrap(~ rep_lab) +
  scale_fill_manual(values = c("#c9c9c9", "#2a78d6")) + labs(x = NULL, y = "Sensitivity", title = " ") + theme_paper() + theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7))
g2 <- (p1 + p2) / (p3 + p4) / (p5 + p6) + patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.box = "vertical")
ggsave("figures/FigS_sensitivity.pdf", g2, width = 9, height = 12); ggsave("figures/FigS_sensitivity.png", g2, width = 9, height = 12, dpi = 200, bg = "white")

wb <- createWorkbook()
addWorksheet(wb, "README"); writeData(wb, "README", data.frame(c("Pairing x moderation factorial with the limma single model (Fig. S11) and sensitivity analyses (Fig. S13).",
  "factorial: one row per dataset x arm x analysis x nominal FDR. factorial_summary: means per setting.",
  "beta / het_rho / filter: sensitivity analyses A, B, C (Supplementary Notes 4 and 9).")))
for (nm in c("factorial_summary" = "factorial_summary.tsv", "factorial" = "factorial_metrics.tsv", "beta" = "sensitivity_beta_summary.tsv", "het_rho" = "sensitivity_het_summary.tsv", "filter" = "sensitivity_filter_summary.tsv", "sensitivity_all" = "sensitivity_metrics.tsv")) {
  sheet <- names(which(c("factorial_summary" = "factorial_summary.tsv", "factorial" = "factorial_metrics.tsv", "beta" = "sensitivity_beta_summary.tsv", "het_rho" = "sensitivity_het_summary.tsv", "filter" = "sensitivity_filter_summary.tsv", "sensitivity_all" = "sensitivity_metrics.tsv") == nm))
  addWorksheet(wb, sheet); writeData(wb, sheet, fread(file.path(out, nm)))
}
saveWorkbook(wb, "source_data/Table_S8_factorial_sensitivity.xlsx", overwrite = TRUE)
wb <- loadWorkbook("source_data/Table_S8_factorial_sensitivity.xlsx")
extra <- c(realised_missingness = "realised_missingness.tsv", sensitivity_complete_pairs = "sensitivity_cc_metrics.tsv",
           rho_simulated_vs_observed = "rho_simulated_vs_observed.tsv", rho_observed_per_dataset = "rho_simulated_vs_observed_per_dataset.tsv",
           global_shift_summary = "global_shift_summary.tsv", global_shift_per_dataset = "global_shift_per_dataset.tsv",
           mechanism_summary = "mechanism_summary.tsv", mechanism_strata = "mechanism_strata.tsv",
           two_replicates = "n2_summary.tsv", scenarios = "scenarios_summary.tsv", scenarios_per_dataset = "scenarios_metrics.tsv",
           realistic_variances = "realistic_variance_summary.tsv", realistic_variances_df = "realistic_variance_df.tsv",
           variance_ratio_diagnostics = "variance_ratio.tsv")
for (k in names(extra)) if (file.exists(file.path(out, extra[[k]]))) { addWorksheet(wb, k); writeData(wb, k, fread(file.path(out, extra[[k]]))) }
saveWorkbook(wb, "source_data/Table_S8_factorial_sensitivity.xlsx", overwrite = TRUE)
