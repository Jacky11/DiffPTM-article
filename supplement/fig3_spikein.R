# Figure 3 - MSstatsPTM ubiquitin spike-in. Inputs: results/spikein.tsv, results/spikein_by_contrast.tsv
# (all methods, run on the user's machine) and results/spikein_results_limma_published.rds (per-site
# estimates for panel C; limma + published model).
source("scripts/theme.R")
keep <- c("limma_fixed", "limma", "msstatsptm", "msqrob2ptm", "msstatsptm_published", "no_correction")   # unpaired single model: Tables S7/S9
ev  <- read.delim("results/spikein.tsv"); ev <- relabel(ev[ev$fdr == 0.05 & ev$method %in% keep, ])
evc <- read.delim("results/spikein_by_contrast.tsv"); evc <- relabel(evc[evc$method %in% keep, ])
pretty_c <- function(x) sub("_vs_", " vs ", x)
evc$contrast <- factor(pretty_c(evc$contrast), levels = pretty_c(unique(evc$contrast)))
design <- c("mix1 vs mix2" = 1, "mix1 vs mix3" = -1, "mix1 vs mix4" = 0, "mix2 vs mix3" = -2, "mix2 vs mix4" = -1, "mix3 vs mix4" = 1)
evc$design <- design[as.character(evc$contrast)]
evc$sensitivity[is.na(evc$sensitivity)] <- NA

# A. sensitivity on the 40 heavy sites per informative contrast (BH < 0.05)
a <- evc[evc$design != 0, ]
short <- function(x) gsub("mix", "", x)
a$xlab <- factor(sprintf("%s\n(%+d)", short(a$contrast), a$design), levels = unique(sprintf("%s\n(%+d)", short(a$contrast), a$design)))
pA <- ggplot(a, aes(xlab, sensitivity, fill = method)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = method_cols) + ylim(0, 1) +
  labs(x = NULL, y = "sensitivity, spiked sites", tag = "A", caption = "(design log2 FC)") + theme_paper() + theme(axis.text.x = element_text(size = 7.5))

# B. background call rate on light human sites and rank AUC, per method (all contrasts)
b <- rbind(data.frame(method = ev$method, metric = "background rate,\nlight sites\n(not an FDP)", value = ev$background_rate),
           data.frame(method = ev$method, metric = "ROC AUC", value = ev$auc))
b$metric <- factor(b$metric, levels = c("ROC AUC", "background rate,\nlight sites\n(not an FDP)"))
pB <- ggplot(b, aes(value, method, fill = method)) + geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(metric == "ROC AUC", sprintf("%.2f", value), sprintf("%.1f %%", 100 * value))), hjust = -0.15, size = 2.8, colour = "grey20") +
  facet_wrap(~ metric, scales = "free_x") + scale_fill_manual(values = method_cols, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.75)), n.breaks = 3) + scale_y_discrete(limits = rev, labels = function(l) sub(" \\(DiffPTM\\)", "\n(DiffPTM)", l)) +
  labs(x = NULL, y = NULL, tag = "B") + theme_paper() + theme(strip.text = element_text(size = 7.5), axis.text.y = element_text(size = 7), panel.spacing.x = unit(4, "mm"))

# C. estimated vs design log2FC on heavy sites, limma vs the published model
r <- readRDS("results/spikein_results_limma_published.rds")
tr <- r$truth[r$truth$positive == 1 | grepl("heavy", r$truth$feature_id), ]
res <- r$res[r$res$analysis == "ptm_DPU" & r$res$method %in% c("limma_fixed", "msstatsptm_published"), ]
m <- merge(res, tr, by = c("feature_id", "analysis", "contrast")); m <- relabel(m)
m$contrast <- factor(pretty_c(m$contrast), levels = levels(evc$contrast))
pC <- ggplot(m[!is.na(m$log2FC), ], aes(contrast, log2FC, colour = method)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_point(aes(y = true_log2fc), shape = 95, size = 8, colour = "grey30", show.legend = FALSE) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), size = 1.2, alpha = 0.7) +
  scale_colour_manual(values = method_cols, guide = "none") +
  labs(x = NULL, y = expression("estimated"~log[2]~"FC (DPU)"), tag = "C",
       caption = "grey bar = design value") + theme_paper() + theme(axis.text.x = element_text(angle = 20, hjust = 1))

pC <- pC + annotate("text", x = 0.55, y = 5.6, hjust = 0, size = 2.5, colour = "#0b3d7a", label = "left: per-site model (DiffPTM default)") +
  annotate("text", x = 2.6, y = 5.6, hjust = 0, size = 2.5, colour = "#6250d6", label = "right: MSstatsPTM (published)")
fig <- (pA + pB + plot_layout(widths = c(1, 1.15))) / pC + plot_layout(heights = c(1, 0.9), guides = "collect") & theme(legend.position = "bottom", legend.text = element_text(size = 7), legend.key.size = unit(3.5, "mm")) & guides(fill = guide_legend(nrow = 2))
ggsave("figures/Fig3_spikein.pdf", fig, width = 182, height = 150, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros")
system("pdftoppm -r 300 -png -singlefile figures/Fig3_spikein.pdf figures/Fig3_spikein")
openxlsx::write.xlsx(list(A = a, B = b, C = m[, c("feature_id", "contrast", "method", "log2FC", "true_log2fc", "adj_pvalue")]), "source_data/SourceData_Fig3.xlsx")
