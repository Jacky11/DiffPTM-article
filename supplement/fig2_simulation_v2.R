# Figure 2 and Supplementary Figures S2-S5 from the v2 simulation grid
# (results/sim2/sim2_metrics.tsv, sim2_by_class.tsv, sim2_fdp_curve.tsv, sim2_runtime.tsv; written by
# DiffPTM/inst/benchmark/run_simulation.R). Run from the draft folder: Rscript scripts/fig2_simulation_v2.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(openxlsx) })
source("scripts/theme.R")

arms <- data.table(
  arm   = c("limma_fixed|none", "limma|none", "limma_unpaired|none", "msqrob2ptm|none", "msstatsptm|none", "msstatsptm_native|aft",
            "msstatsptm_native|none", "limma_allobs|none", "limma_weighted|none", "no_correction|none",
            "limma|mle", "limma|slsa", "msqrob2ptm|mle", "msqrob2ptm|slsa"),
  label = c("Per-site paired single model (DiffPTM default)", "Consensus single model", "Unpaired single model", "msqrob2PTM (harmonised)",
            "MSstatsPTM (harmonised)", "MSstatsPTM native (AFT imputation)", "MSstatsPTM native (no imputation)",
            "Consensus, all observations", "Consensus, all observations, weighted", "No correction",
            "Consensus single model, imputed", "Consensus single model, imputed", "msqrob2PTM (harmonised)", "msqrob2PTM (harmonised)"),
  family = c("single", "single", "single", "msqrob2", "msstats", "msstats", "msstats", "single", "single", "none",
             "single", "single", "msqrob2", "msqrob2"),
  variant = c("main", "variant", "variant", "main", "main", "variant", "variant2", "variant2", "variant2", "main",
              "main", "main", "main", "main"),
  imputation = c("none", "none", "none", "none", "none", "AFT (MSstats)", "none", "none", "none", "none", "MLE", "SLSA", "MLE", "SLSA"))
fam_cols <- c(single = "#2a78d6", msqrob2 = "#1baf7a", msstats = "#eb6834", none = "#8c8c8c")
lab_cols <- c("Per-site paired single model (DiffPTM default)" = "#0b3d7a", "Consensus single model" = "#5b9be6", "Unpaired single model" = "#2a78d6",
              "msqrob2PTM (harmonised)" = "#1baf7a", "MSstatsPTM (harmonised)" = "#eb6834",
              "MSstatsPTM native (AFT imputation)" = "#eb6834", "MSstatsPTM native (no imputation)" = "#eb6834",
              "Consensus, all observations" = "#9ec3ec", "Consensus, all observations, weighted" = "#9ec3ec", "No correction" = "#8c8c8c")
lab_lty  <- c("Per-site paired single model (DiffPTM default)" = "solid", "Consensus single model" = "dotdash", "Unpaired single model" = "dashed",
              "msqrob2PTM (harmonised)" = "solid", "MSstatsPTM (harmonised)" = "solid",
              "MSstatsPTM native (AFT imputation)" = "dashed", "MSstatsPTM native (no imputation)" = "dotted",
              "Consensus, all observations" = "solid", "Consensus, all observations, weighted" = "dotted", "No correction" = "solid")

# results written by DiffPTM before 2026-11-05 call the method column "engine"
fread <- function(...) { d <- data.table::fread(...); if ("engine" %in% names(d)) data.table::setnames(d, "engine", "method"); d }
m <- fread("results/sim2/sim2_metrics.tsv")
m[, arm := paste(method, imputation, sep = "|")]
m <- merge(m, arms[, .(arm, label, family, variant, imp_lab = imputation)], by = "arm")
m[is.na(observed_fdr), observed_fdr := 0]                      # FDP = 0 when nothing is called (Benjamini-Hochberg convention; Supplementary Note 3)
m[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
dpu <- m[analysis == "ptm_DPU" & fdr == 0.05]
ci <- function(v) { v <- v[!is.na(v)]; c(mean = mean(v), lo = mean(v) - 1.96 * sd(v) / sqrt(length(v)), hi = mean(v) + 1.96 * sd(v) / sqrt(length(v)), n = length(v)) }
summ <- function(d, value, by) { r <- d[, as.list(ci(get(value))), by = by]; setnames(r, c("mean", "lo", "hi"), paste0(value, c("", "_lo", "_hi"))); r }
noimp <- c("limma_fixed|none", "limma|none", "limma_unpaired|none", "msqrob2ptm|none", "msstatsptm|none", "msstatsptm_native|aft")
x_rho <- scale_x_continuous(breaks = c(0, 0.5, 0.9))
# Concise legend labels (full names in Table 1) and numbers of datasets in the panels
disp <- c("Per-site paired single model (DiffPTM default)" = "per-site (DiffPTM default)", "Consensus single model" = "consensus", "Unpaired single model" = "unpaired",
          "msqrob2PTM (harmonised)" = "msqrob2PTM", "MSstatsPTM (harmonised)" = "MSstatsPTM", "MSstatsPTM native (AFT imputation)" = "MSstatsPTM native (workflow)")
n_txt <- function(d, lab = "point") { n_main <- max(d$n); n_other <- setdiff(unique(d$n), n_main)
  paste0("n = ", n_main, " datasets per ", lab, if (length(n_other)) paste0(" (native: ", paste(sort(n_other), collapse = ", "), ")") else "") }
sub_theme <- theme(plot.subtitle = element_text(size = 9, colour = "grey25", hjust = 0))
line_layers <- function(y, lo, hi) list(
  geom_errorbar(aes(ymin = .data[[lo]], ymax = .data[[hi]]), width = 0.05, linewidth = 0.35, alpha = 0.7, linetype = "solid"),
  geom_line(linewidth = 0.75), geom_point(size = 1.8),
  scale_colour_manual(values = lab_cols, labels = disp), scale_linetype_manual(values = lab_lty, labels = disp))

# ---- Figure 2 --------------------------------------------------------------------------------
# A, B: 20 % missing PTM values (all MCAR fractions pooled), no imputation
ab <- merge(summ(dpu[arm %in% noimp & rate == 0.2], "sensitivity", c("label", "rho", "rep_lab")),
            summ(dpu[arm %in% noimp & rate == 0.2], "observed_fdr", c("label", "rho", "rep_lab")), by = c("label", "rho", "rep_lab", "n"))
ab[, label := factor(label, levels = arms[arm %in% noimp, label])]
pA <- ggplot(ab, aes(rho, sensitivity, colour = label, linetype = label)) + line_layers("sensitivity", "sensitivity_lo", "sensitivity_hi") +
  facet_wrap(~ rep_lab) + x_rho + coord_cartesian(ylim = c(0, 1)) +
  labs(x = expression("simulated correlation " * rho[bio]), y = "sensitivity", tag = "A", subtitle = n_txt(ab)) + theme_paper(11.5) + sub_theme
pB <- ggplot(ab, aes(rho, observed_fdr, colour = label, linetype = label)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey40") + line_layers("observed_fdr", "observed_fdr_lo", "observed_fdr_hi") +
  facet_wrap(~ rep_lab) + x_rho + coord_cartesian(ylim = c(0, 0.15)) +
  labs(x = expression("simulated correlation " * rho[bio]), y = "mean FDP", tag = "B", subtitle = n_txt(ab)) + theme_paper(11.5) + sub_theme

# C: ranking vs calling at rho = 0 (where pairing cannot help): ROC AUC and sensitivity, 3 vs 3
cc <- dpu[arm %in% noimp & rho == 0 & rate == 0.2]
n_cc <- n_txt(cc[, .(n = .N), by = .(label, rep_lab)], "bar")
cc <- rbind(cc[, .(value = mean(auc, na.rm = TRUE), metric = "ROC AUC (ranking)"), by = .(label, rep_lab)],
            cc[, .(value = mean(sensitivity), metric = "sensitivity at FDR 5% (calling)"), by = .(label, rep_lab)])
short <- c("Per-site paired single model (DiffPTM default)" = "single, per-site", "Consensus single model" = "single, consensus", "Unpaired single model" = "single, unpaired",
           "msqrob2PTM (harmonised)" = "msqrob2PTM", "MSstatsPTM (harmonised)" = "MSstatsPTM", "MSstatsPTM native (AFT imputation)" = "MSstatsPTM native")
short <- c("Per-site paired single model (DiffPTM default)" = "per-site (default)", "Consensus single model" = "consensus", "Unpaired single model" = "unpaired",
           "msqrob2PTM (harmonised)" = "msqrob2PTM", "MSstatsPTM (harmonised)" = "MSstatsPTM", "MSstatsPTM native (AFT imputation)" = "MSstatsPTM native")
cc[, label := factor(label, levels = arms[arm %in% noimp, label])]
cc[, short := factor(short[as.character(label)], levels = unname(short))]
cc[, metric := factor(metric, levels = c("ROC AUC (ranking)", "sensitivity at FDR 5% (calling)"), labels = c("ROC AUC\n(ranking)", "sensitivity\n(calling)"))]
# Two separate panels (ranking, calling), no value labels on the bars
pc_one <- function(met, ylab, tag, sub = NULL, xlab = TRUE) ggplot(cc[metric == met], aes(short, value, fill = label)) + geom_col(width = 0.7) +
  facet_wrap(~ rep_lab) + scale_fill_manual(values = lab_cols, guide = "none") + coord_cartesian(ylim = c(0, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = ylab, tag = tag, subtitle = sub) + theme_paper(11.5) + sub_theme +
  theme(axis.text.x = if (xlab) element_text(angle = 35, hjust = 1, size = 9) else element_blank(), panel.grid.major.x = element_blank())
pC <- pc_one(levels(cc$metric)[1], "ROC AUC", "C", bquote(rho[bio] == 0 * ", 20% missing values, no imputation; " * .(n_cc)), xlab = FALSE) /
      (pc_one(levels(cc$metric)[2], "sensitivity", NULL) + theme(strip.text = element_blank()))

# D: imputation, observed FDR by missing rate (all rho, MCAR fractions pooled)
imp_arms <- c("limma|none", "limma|mle", "limma|slsa", "msqrob2ptm|none", "msqrob2ptm|mle", "msqrob2ptm|slsa")
dd <- summ(dpu[arm %in% imp_arms], "observed_fdr", c("family", "imp_lab", "rate", "rep_lab"))
dd[, method := factor(ifelse(family == "single", "Consensus single model", "msqrob2PTM (harmonised)"), levels = c("Consensus single model", "msqrob2PTM (harmonised)"))]
dd[, imp_lab := factor(imp_lab, levels = c("none", "MLE", "SLSA"))]
pD <- ggplot(dd, aes(rate, observed_fdr, colour = method, linetype = imp_lab, shape = imp_lab)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey40") +
  geom_errorbar(aes(ymin = observed_fdr_lo, ymax = observed_fdr_hi), width = 0.015, linewidth = 0.35, alpha = 0.7, linetype = "solid") +
  geom_line(linewidth = 0.75) + geom_point(size = 1.8) + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = c("Consensus single model" = "#2a78d6", "msqrob2PTM (harmonised)" = "#1baf7a"), labels = c("Consensus single model", "msqrob2PTM"), name = NULL) +
  scale_linetype_manual(values = c(none = "solid", MLE = "dashed", SLSA = "dotdash"), name = "imputation") +
  scale_shape_manual(values = c(none = 16, MLE = 17, SLSA = 15), name = "imputation") +
  scale_x_continuous(breaks = c(0.1, 0.2, 0.4), labels = scales::percent) + coord_cartesian(ylim = c(0, 0.22)) +
  labs(x = "missing values in the PTM assay", y = "mean FDP", tag = "D") + theme_paper(11.5) +
  theme(legend.title = element_text(size = 8))

pD <- pD + guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2), shape = guide_legend(order = 2)) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
        legend.text = element_text(size = 7), legend.key.width = unit(7, "mm"), legend.key.height = unit(3.5, "mm"))
# D, E: unit protein coefficient, 20 datasets per point (scripts/beta_sims.R: results/protein_coefficient_sims/beta_per_dataset.tsv)
sm <- fread("results/protein_coefficient_sims/beta_per_dataset.tsv"); setnames(sm, c("fdp", "protein_driven_called"), c("observed_fdr", "call_rate")); sb <- copy(sm)
beta_lab <- c(`per-site model` = "Per-site paired single model (DiffPTM default)", `consensus model` = "Consensus single model", `unpaired model` = "Unpaired single model", msqrob2PTM = "msqrob2PTM (harmonised)")
beta_cols <- lab_cols[beta_lab]; beta_lty <- lab_lty[beta_lab]
sm[, label := factor(beta_lab[method], levels = unname(beta_lab))]; sb[, label := factor(beta_lab[method], levels = unname(beta_lab))]
sm[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]; sb[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
ee <- summ(sm, "observed_fdr", c("label", "beta", "rep_lab")); ff <- summ(sb, "call_rate", c("label", "beta", "rep_lab"))
pE <- ggplot(ee, aes(beta, observed_fdr, colour = label, linetype = label)) + geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey40") +
  geom_errorbar(aes(ymin = observed_fdr_lo, ymax = observed_fdr_hi), width = 0.03, linewidth = 0.35, alpha = 0.7, linetype = "solid") +
  geom_line(linewidth = 0.75) + geom_point(size = 1.8) + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = beta_cols, labels = disp) + scale_linetype_manual(values = beta_lty, labels = disp) + scale_x_continuous(breaks = c(0.6, 0.8, 1, 1.2, 1.5)) +
  labs(x = expression("true protein coefficient " * beta), y = "mean FDP", tag = "D", subtitle = n_txt(ee)) + theme_paper(11.5) + sub_theme
pF <- ggplot(ff, aes(beta, call_rate, colour = label, linetype = label)) +
  geom_errorbar(aes(ymin = call_rate_lo, ymax = call_rate_hi), width = 0.03, linewidth = 0.35, alpha = 0.7, linetype = "solid") +
  geom_line(linewidth = 0.75) + geom_point(size = 1.8) + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = beta_cols, labels = disp) + scale_linetype_manual(values = beta_lty, labels = disp) + scale_x_continuous(breaks = c(0.6, 0.8, 1, 1.2, 1.5)) +
  labs(x = expression("true protein coefficient " * beta), y = "protein-driven sites\ncalled (fraction)", tag = "E", subtitle = n_txt(ff)) + theme_paper(11.5) + sub_theme
# Size: at most 18.2 x 15 cm, smallest text >= 6.5 pt. Top row: A, B, C; bottom row: D, E.
cmp <- function(p, tag) p + theme_paper(8) + labs(tag = tag) +
  theme(plot.subtitle = element_text(size = 6.5, colour = "grey25"), strip.text = element_text(size = 7.5, face = "bold"),
        axis.text = element_text(size = 6.5), axis.title = element_text(size = 7.5), plot.tag = element_text(size = 11, face = "bold"),
        legend.position = "bottom", legend.text = element_text(size = 7), legend.key.width = unit(6, "mm"),
        plot.margin = margin(2, 4, 2, 2))
relab <- function(d) { d[, rep_lab := sub(" samples", "", rep_lab)]; d }
for (d in list(ab, ee, ff)) relab(d)
cc2 <- copy(cc); relab(cc2); cc2[, metric2 := factor(ifelse(grepl("AUC", metric), "ROC AUC (ranking)", "sensitivity (calling)"), levels = c("ROC AUC (ranking)", "sensitivity (calling)"))]
cc2[, short := factor(short, levels = rev(levels(short)))]
pAc <- cmp(pA %+% ab, "A") + labs(subtitle = n_txt(ab), y = "sensitivity")
pBc <- cmp(pB %+% ab, "B") + labs(subtitle = n_txt(ab))
pCc <- ggplot(cc2, aes(value, short, shape = metric2)) + geom_point(size = 1.8, colour = "#333333") +
  facet_wrap(~ rep_lab) + scale_shape_manual(values = c(16, 1), name = NULL) + scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  labs(x = "value", y = NULL, subtitle = bquote(rho[bio] == 0 * "; n = 30 (native: 9)"))
pCc <- cmp(pCc, "C") + theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0), panel.spacing.x = unit(4, "mm"))
pDc <- cmp(pE %+% ee, "D") + labs(subtitle = n_txt(ee))
pEc <- cmp(pF %+% ff, "E") + labs(subtitle = n_txt(ff), y = "protein-driven sites called")
leg3 <- function(p) p + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
top <- (leg3(pAc) | leg3(pBc)) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
topC <- wrap_elements(full = top) | wrap_elements(full = pCc)
bottom <- (leg3(pDc) | leg3(pEc)) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig2 <- (topC + plot_layout(widths = c(2.05, 1))) / wrap_elements(full = bottom) + plot_layout(heights = c(1, 1))
ggsave("figures/Fig2_simulation.pdf", fig2, width = 182, height = 150, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros")
system("pdftoppm -r 300 -png -singlefile figures/Fig2_simulation.pdf figures/Fig2_simulation")

# ---- Supplementary Figure S2: full grid, no imputation ---------------------------------------
noimp_all <- c(noimp, "msstatsptm_native|none", "limma_allobs|none")
g <- merge(summ(dpu[arm %in% noimp_all], "sensitivity", c("label", "rho", "rep_lab", "rate", "pi_mcar")),
           summ(dpu[arm %in% noimp_all], "observed_fdr", c("label", "rho", "rep_lab", "rate", "pi_mcar")),
           by = c("label", "rho", "rep_lab", "rate", "pi_mcar", "n"))
g[, label := factor(label, levels = arms[arm %in% noimp_all, label])]
g[, row := paste0(100 * rate, "% missing")]; g[, col := paste0(rep_lab, "\nMCAR ", 100 * pi_mcar, "%")]
g[, col := factor(col, levels = unique(col[order(rep_lab, -pi_mcar)]))]
s2a <- ggplot(g, aes(rho, sensitivity, colour = label, linetype = label)) + geom_line(linewidth = 0.6) + geom_point(size = 1.2) +
  facet_grid(row ~ col) + scale_colour_manual(values = lab_cols) + scale_linetype_manual(values = lab_lty) + x_rho + ylim(0, 1) +
  labs(x = expression(rho), y = "sensitivity (usage, FDR 5%)", title = "Sensitivity") + theme_paper(8)
s2b <- ggplot(g, aes(rho, observed_fdr, colour = label, linetype = label)) + geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 0.6) + geom_point(size = 1.2) + facet_grid(row ~ col) + scale_colour_manual(values = lab_cols) +
  scale_linetype_manual(values = lab_lty) + x_rho + coord_cartesian(ylim = c(0, 0.2)) +
  labs(x = expression(rho), y = "mean FDP (nominal 5% FDR)", title = "Mean false discovery proportion") + theme_paper(8)
figS2 <- (s2a / s2b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("figures/FigS2_simulation_full_grid.pdf", figS2, width = 250, height = 300, units = "mm")
ggsave("figures/FigS2_simulation_full_grid.png", figS2, width = 250, height = 300, units = "mm", dpi = 200)

# ---- Supplementary Figure S3: imputation, full grid ------------------------------------------
gi <- merge(summ(dpu[arm %in% imp_arms], "sensitivity", c("family", "imp_lab", "rho", "rep_lab", "rate", "pi_mcar")),
            summ(dpu[arm %in% imp_arms], "observed_fdr", c("family", "imp_lab", "rho", "rep_lab", "rate", "pi_mcar")),
            by = c("family", "imp_lab", "rho", "rep_lab", "rate", "pi_mcar", "n"))
gi[, method := factor(ifelse(family == "single", "Consensus single model", "msqrob2PTM (harmonised)"), levels = c("Consensus single model", "msqrob2PTM (harmonised)"))]
gi[, imp_lab := factor(imp_lab, levels = c("none", "MLE", "SLSA"))]
gi[, row := paste0("rho = ", rho)]; gi[, col := paste0(rep_lab, "\nMCAR ", 100 * pi_mcar, "%")]
gi[, col := factor(col, levels = unique(col[order(rep_lab, -pi_mcar)]))]
s3 <- function(y, ylab, lims) ggplot(gi, aes(rate, .data[[y]], colour = method, linetype = imp_lab, shape = imp_lab)) +
  { if (y == "observed_fdr") geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey40") } +
  geom_line(linewidth = 0.6) + geom_point(size = 1.2) + facet_grid(row ~ col) +
  scale_colour_manual(values = c("Consensus single model" = "#2a78d6", "msqrob2PTM (harmonised)" = "#1baf7a"), name = NULL) +
  scale_linetype_manual(values = c(none = "solid", MLE = "dashed", SLSA = "dotdash"), name = "imputation") +
  scale_shape_manual(values = c(none = 16, MLE = 17, SLSA = 15), name = "imputation") +
  scale_x_continuous(breaks = c(0.1, 0.2, 0.4), labels = scales::percent) + coord_cartesian(ylim = lims) +
  labs(x = "missing values in the PTM assay", y = ylab) + theme_paper(8)
figS3 <- (s3("observed_fdr", "FDP per dataset (nominal 5% FDR)", c(0, 0.3)) + labs(title = "False discovery proportion")) /
         (s3("sensitivity", "sensitivity (usage, FDR 5%)", c(0, 1)) + labs(title = "Sensitivity")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.title = element_text(size = 8))
ggsave("figures/FigS3_imputation_full_grid.pdf", figS3, width = 250, height = 260, units = "mm")
ggsave("figures/FigS3_imputation_full_grid.png", figS3, width = 250, height = 260, units = "mm", dpi = 200)

# ---- Supplementary Figure S4: other metrics and truth classes --------------------------------
main_arms <- c(noimp, "limma_allobs|none", "limma|mle", "msqrob2ptm|mle", "no_correction|none")
mm <- dpu[arm %in% main_arms]
short_lab <- c("limma_fixed|none" = "single, per-site (default)", "limma|none" = "single, consensus", "limma_unpaired|none" = "single, unpaired", "msqrob2ptm|none" = "msqrob2PTM",
               "msstatsptm|none" = "MSstatsPTM", "msstatsptm_native|aft" = "MSstatsPTM native", "limma_allobs|none" = "single, consensus, all obs.", "limma|mle" = "single, consensus + MLE",
               "msqrob2ptm|mle" = "msqrob2PTM + MLE", "no_correction|none" = "no correction")
mm[, arm_lab := factor(short_lab[arm], levels = unname(short_lab))]
long <- melt(mm[, .(arm_lab, family, rep_lab, MCC, auc, pr_auc, null_ks, ci_coverage, fc_rmse)],
             id.vars = c("arm_lab", "family", "rep_lab"), variable.name = "metric")
long[, metric := factor(metric, levels = c("MCC", "auc", "pr_auc", "null_ks", "ci_coverage", "fc_rmse"),
                        labels = c("MCC", "ROC AUC", "avg precision", "KS, null p", "CI coverage", "RMSE log2FC"))]
s4a <- ggplot(long[!is.na(value)], aes(arm_lab, value, fill = family)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3, width = 0.7) +
  facet_grid(metric ~ rep_lab, scales = "free_y") + scale_fill_manual(values = fam_cols, guide = "none") +
  labs(x = NULL, y = NULL, title = "Metrics over all simulated datasets (usage analysis)") + theme_paper(8) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5))
bc <- fread("results/sim2/sim2_by_class.tsv")
bc[, arm := paste(method, imputation, sep = "|")]
bc <- merge(bc[analysis == "ptm_DPU" & fdr == 0.05 & arm %in% main_arms], unique(mm[, .(arm, arm_lab, family)]), by = "arm")
bc[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
bcs <- bc[, .(call_rate = mean(call_rate, na.rm = TRUE)), by = .(arm_lab, family, class, rep_lab)]
bcs[, class := factor(class, levels = c("null", "protein_driven", "usage_driven", "compensated"),
                      labels = c("null", "protein-driven\n(should not be called)", "usage-driven", "compensated"))]
s4b <- ggplot(bcs[!is.na(class)], aes(arm_lab, call_rate, fill = family)) + geom_col(width = 0.7) + facet_grid(class ~ rep_lab, scales = "free_y") +
  scale_fill_manual(values = fam_cols, guide = "none") + labs(x = NULL, y = "fraction called (usage, FDR 5%)", title = "Calls per truth class") +
  theme_paper(8) + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5))
figS4 <- s4a | s4b
ggsave("figures/FigS4_simulation_metrics.pdf", figS4, width = 260, height = 230, units = "mm")
ggsave("figures/FigS4_simulation_metrics.png", figS4, width = 260, height = 230, units = "mm", dpi = 200)

# ---- Supplementary Figure S5: FDP curves; S6: runtime ----------------------------------------
fc <- fread("results/sim2/sim2_fdp_curve.tsv"); fc[, arm := paste(method, imputation, sep = "|")]
fc <- merge(fc[analysis == "ptm_DPU" & arm %in% main_arms], unique(mm[, .(arm, arm_lab, family)]), by = "arm")
fc[is.na(observed_fdr), observed_fdr := 0]; fc[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
fcs <- fc[rate == 0.2, .(observed_fdr = mean(observed_fdr)), by = .(arm_lab, family, nominal, rho, rep_lab)]
fcs[, rho_lab := paste0("rho = ", rho)]
figS5 <- ggplot(fcs[arm_lab != "no correction"], aes(nominal, observed_fdr, colour = arm_lab)) + geom_abline(linetype = "dotted", colour = "grey40") +
  geom_line(linewidth = 0.6) + facet_grid(rep_lab ~ rho_lab) +
  scale_colour_manual(values = c("single, consensus" = "#2a78d6", "single, per-site (default)" = "#0b3d7a", "single, consensus, all obs." = "#c3d9f2", "single, unpaired" = "#7fb0ea", "msqrob2PTM" = "#1baf7a", "MSstatsPTM" = "#eb6834", "MSstatsPTM native" = "#f3a37f", "single, consensus + MLE" = "#0b3d7a", "msqrob2PTM + MLE" = "#0d6b48")) +
  coord_equal(xlim = c(0, 0.2), ylim = c(0, 0.3)) + labs(x = "nominal FDR", y = "mean FDP", title = "Mean FDP vs nominal FDR (20% missing values)") +
  theme_paper(8) + guides(colour = guide_legend(ncol = 2))
ggsave("figures/FigS5_fdp_curves.pdf", figS5, width = 200, height = 150, units = "mm")
ggsave("figures/FigS5_fdp_curves.png", figS5, width = 200, height = 150, units = "mm", dpi = 200)
rt <- fread("results/sim2/sim2_runtime.tsv")
rt[, arm := sub(" ", "|", arm)]; rt <- merge(rt, arms[, .(arm, label, imp_lab = imputation)], by = "arm")
rt[, arm_lab := ifelse(imp_lab %in% c("MLE", "SLSA"), paste0(label, " + ", imp_lab), label)]
rt[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
figS6 <- ggplot(rt, aes(reorder(arm_lab, seconds, median), seconds)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
  scale_y_log10() + coord_flip() + facet_wrap(~ rep_lab) + labs(x = NULL, y = "seconds per simulated dataset (log scale; ~1,500 sites, 2,000 proteins)") + theme_paper(8)
ggsave("figures/FigS6_runtime.pdf", figS6, width = 200, height = 110, units = "mm")
ggsave("figures/FigS6_runtime.png", figS6, width = 200, height = 110, units = "mm", dpi = 200)

# ---- Source data ------------------------------------------------------------------------------
wb <- createWorkbook()
for (nm in c("Fig2A_B", "Fig2C", "FigS2_imputation_summary", "Fig2D_E", "FigS2", "FigS3", "FigS4_classes", "FigS5", "FigS6_runtime_summary")) addWorksheet(wb, nm)
writeData(wb, "Fig2A_B", ab); writeData(wb, "Fig2C", cc); writeData(wb, "FigS2_imputation_summary", dd); writeData(wb, "Fig2D_E", merge(ee, ff, by = c("label", "beta", "rep_lab", "n"), suffixes = c("", "_protein_driven"))); writeData(wb, "FigS2", g); writeData(wb, "FigS3", gi)
writeData(wb, "FigS4_classes", bcs); writeData(wb, "FigS5", fcs)
writeData(wb, "FigS6_runtime_summary", rt[, .(median_s = median(seconds), mean_s = mean(seconds), n = .N), by = .(arm_lab, rep_lab)])
saveWorkbook(wb, "source_data/SourceData_Fig2_FigS2-S6.xlsx", overwrite = TRUE)

# ---- Numbers quoted in the text ---------------------------------------------------------------
key <- dpu[, .(sens = mean(sensitivity), fdr = mean(observed_fdr), mcc = mean(MCC, na.rm = TRUE), auc = mean(auc, na.rm = TRUE),
               ks = mean(null_ks, na.rm = TRUE), cov = mean(ci_coverage, na.rm = TRUE), n = .N), by = .(arm, n_rep, rho)]
fwrite(key[order(arm, n_rep, rho)], "results/sim2/key_numbers_by_rho.tsv", sep = "\t")
cat("figures written\n")
