# Fig. S10: agreement of the usage estimates and standard errors between model forms, Atg16l1 data.
# (Earlier version: review-requested agreement analyses on the biological datasets:
# slope/intercept/RMSE of usage log2FC between strategies, absolute differences, SE ratios,
# p-value correlation, overlap of calls at several FDR levels, Bland-Altman figure,
# tested-universe breakdown and distribution of the within-sample correlation.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
source("scripts/theme.R")
out <- "results/review"; dir.create(out, showWarnings = FALSE)

lab <- c(limma_fixed = "Per-site paired single model (default)", limma = "Consensus single model", limma_unpaired = "Unpaired single model",
         msqrob2ptm = "msqrob2PTM (harmonised)", msstatsptm = "MSstatsPTM (harmonised)")

# Fig. S10 only (Atg16l1); the agreement metrics of Table S7 are not recomputed here.
za <- readRDS("results/real/atg16l1_results.rds")
addfx <- function(z, d) { r <- as.data.table(z$res); fx <- fread(file.path(out, paste0(d, "_limma_fixed.tsv")))
  z$res <- rbind(r[method != "limma_fixed"], fx[, intersect(names(r), names(fx)), with = FALSE], fill = TRUE); z }
za <- addfx(za, "atg16l1")
# ---- Bland-Altman style figure (Atg16l1 cKO vs WT late) ------------------------------------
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
ggsave("figures/FigS_agreement.pdf", g, width = 11, height = 6.5); ggsave("figures/FigS_agreement.png", g, width = 11, height = 6.5, dpi = 200, bg = "white")

