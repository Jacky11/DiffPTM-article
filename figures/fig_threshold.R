# Figure 5: in real data, pairing gains power only above its threshold.
# (A) The 14 datasets (yeast with six and with three replicates per strain): effective correlation r of the dataset (point)
#     and pairing threshold r* at the p-value cutoff that the Benjamini-Hochberg procedure applied (bar), and sites called by
#     the per-site model relative to the unpaired model on the same complete pairs.
# (B) Atg16l1 data, the seven analyses on the 8,261 sites replicated across both mixtures and tested by all.
# Inputs: results/motrpac/motrpac_six_by_dataset.tsv (scripts/motrpac_summary.R), results/pairing_other_datasets/pairing_other_datasets.tsv
# (scripts/pairing_other_datasets.R), results/real/atg16l1_fig_calls_seven_analyses.tsv (scripts/fig4_atg16l1.R).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
mod_col <- c(phosphorylation = "#0b3d7a", acetylation = "#1baf7a", ubiquitylation = "#eb6834")
tname <- c(CORTEX = "brain cortex", HEART = "heart", KIDNEY = "kidney", LIVER = "liver", LUNG = "lung", SKMGN = "muscle", WATSC = "white adipose"); mname <- c(PHOSPHO = "phosphorylation", ACETYL = "acetylation", UBIQ = "ubiquitylation")
six <- fread("results/motrpac/motrpac_six_by_dataset.tsv"); six[, c("assay", "tissue") := tstrsplit(dataset, "_")]
six <- six[, .(label = paste0("rat ", tname[tissue], c(PHOSPHO = "", ACETYL = ", acetylation", UBIQ = ", ubiquitylation")[assay], " (6 vs 6)"), modification = mname[assay], r, threshold = threshold_bh,
               ratio = calls_per_site / calls_unpaired_complete_pairs, per_site = calls_per_site, unpaired = calls_unpaired_complete_pairs)]
oth <- fread("results/pairing_other_datasets/pairing_other_datasets.tsv")[comparison %in% c("KO_vs_WT_Late", "ProSer_vs_Ctrl", "ProSer_vs_Ctrl (mean of 20 splits)", "all contrasts")]
oth <- oth[, .(label = c("mouse macrophages (4 vs 4, 2 mixtures)", "yeast (6 vs 6)", "yeast (3 vs 3)", "spike-in (2 vs 2)"), modification = c("phosphorylation", "phosphorylation", "phosphorylation", "ubiquitylation"), r, threshold = threshold_bh, ratio,
               per_site = calls_per_site, unpaired = calls_unpaired_complete_pairs)]
A <- rbind(oth, six); A[, d := r - threshold]; A <- A[order(d)]; A[, label := factor(label, levels = label)]; A[, gain := ratio > 1]
fwrite(A, "results/motrpac/fig_threshold_panelA.tsv", sep = "\t")
p1 <- ggplot(A, aes(y = label)) + geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_segment(aes(x = r, xend = threshold, yend = label), colour = "grey70", linewidth = 0.4) +
  geom_point(aes(x = threshold, shape = "threshold r*"), size = 3.2, colour = "grey10") + geom_point(aes(x = r, colour = modification, shape = "effective correlation r"), size = 2.3) +
  scale_shape_manual(values = c(`effective correlation r` = 16, `threshold r*` = 124), name = NULL) + scale_colour_manual(values = mod_col, name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.4, 0.1)) + coord_cartesian(xlim = c(-0.06, 0.43)) +
  labs(x = "effective correlation and its threshold", y = NULL, tag = "A") + theme_paper(9) +
  theme(axis.text.y = element_text(size = 7), legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 6.8), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0), panel.grid.major.y = element_line(colour = "grey94")) +
  guides(shape = guide_legend(order = 1, override.aes = list(size = c(2.3, 3.2))), colour = guide_legend(order = 2))
p2 <- ggplot(A, aes(y = label)) + geom_vline(xintercept = 1, colour = "grey40", linewidth = 0.35) +
  geom_segment(aes(x = 1, xend = ratio, yend = label, colour = gain), linewidth = 2.2) +
  geom_text(aes(x = ifelse(gain, ratio * 1.12, ratio / 1.12), label = sprintf("%.2f", ratio), hjust = ifelse(gain, 0, 1)), size = 2.3, colour = "grey15") +
  scale_colour_manual(values = c(`TRUE` = "#0b3d7a", `FALSE` = "#9bb7d9"), guide = "none") + scale_x_continuous(trans = "log2", breaks = c(0.125, 0.25, 0.5, 1, 2), labels = c("1/8", "1/4", "1/2", "1", "2")) +
  coord_cartesian(xlim = c(0.09, 2.6)) +
  labs(x = "sites called: per-site model /\nunpaired model on the same pairs", y = NULL) + theme_paper(9) + theme(axis.text.y = element_blank(), panel.grid.major.y = element_line(colour = "grey94"), axis.title.x = element_text(size = 8))
# B ---------------------------------------------------------------------------------------------------------
c7 <- fread("results/real/atg16l1_fig_calls_seven_analyses.tsv")
# the unpaired model on complete pairs, the default of DiffPTM (scripts/pairing_other_datasets.R), replaces the unpaired model on every observed value
uc <- fread("results/pairing_other_datasets/pairing_other_datasets.tsv")[dataset == "Atg16l1"]; c7[strategy == "unpaired", calls := uc$calls_unpaired_complete_pairs[match(contrast, uc$comparison)]]; stopifnot(!anyNA(c7$calls))
fwrite(c7, "results/real/atg16l1_fig_calls_seven_analyses_complete_pairs.tsv", sep = "\t")
lv <- c("per-site (DiffPTM default)", "consensus", "msqrob2PTM", "prophosqua correct-first", "unpaired", "prophosqua model-first", "MSstatsPTM")
cols7 <- c("per-site (DiffPTM default)" = "#0b3d7a", "consensus" = "#5b9be6", "msqrob2PTM" = "#1baf7a", "prophosqua correct-first" = "#5a2d91", "unpaired" = "#c3d9f2", "prophosqua model-first" = "#b99ad8", "MSstatsPTM" = "#eb6834")
c7[, strategy := factor(strategy, levels = lv)]; c7[, ctr := factor(gsub("\n", " ", ctr), levels = c("cKO vs WT uninfected", "cKO vs WT early", "cKO vs WT late", "late vs uninfected (WT)"), labels = c("cKO vs WT\nuninfected", "cKO vs WT\nearly", "cKO vs WT\nlate", "late vs\nuninfected (WT)"))]
c7[, kind := factor(ifelse(strategy %in% lv[1:4], "site paired with its protein", "not paired"), levels = c("site paired with its protein", "not paired"))]
pB <- ggplot(c7, aes(strategy, calls, fill = strategy)) + geom_col(width = 0.78) + facet_wrap(~ ctr, nrow = 1, scales = "free_y") +
  geom_vline(xintercept = 4.5, colour = "grey50", linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = cols7, name = NULL) + scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "sites called (5% FDR)", tag = "B", subtitle = "mouse macrophages (Atg16l1): the seven analyses on the same 8,261 sites.\nLeft of the dashed line: the four analyses that pair each site with its protein") +
  theme_paper(9) + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(), legend.position = "bottom", legend.text = element_text(size = 6.8), legend.key.size = unit(3, "mm"),
                         plot.subtitle = element_text(size = 7.2, colour = "grey25"), plot.title.position = "plot", strip.text = element_text(size = 7.5, face = "plain"), legend.margin = margin(0, 0, 0, 0)) + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
fig <- (p1 + p2 + plot_layout(widths = c(1.05, 1))) / wrap_elements(full = pB) + plot_layout(heights = c(1.45, 1))
ggsave("figures/Fig_threshold.pdf", fig, width = 177, height = 165, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros"); ggsave("figures/Fig_threshold.png", fig, width = 177, height = 165, units = "mm", dpi = 300, bg = "white")
print(A[, .(label, r = round(r, 3), threshold = round(threshold, 3), ratio = round(ratio, 2), gain)])
