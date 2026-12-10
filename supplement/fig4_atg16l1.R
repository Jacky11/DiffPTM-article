# Figure 4 and Fig. S7: Atg16l1 TMT phosphoproteome (results/real/atg16l1_results.rds)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(openxlsx) })
source("scripts/theme.R")
z <- readRDS("results/real/atg16l1_results.rds"); x <- z$x
lab <- c(limma_fixed = "per-site paired single model (default)", limma = "consensus single model", limma_unpaired = "unpaired single model",
         msqrob2ptm = "msqrob2PTM (harmonised)", msstatsptm = "MSstatsPTM (harmonised)")
cols <- setNames(c("#0b3d7a", "#7fb0ea", "#c3d9f2", "#1baf7a", "#eb6834"), lab)
# the default per-site paired model (scripts/review_fixed_fits.R) joins the strategies of the result file
fx <- fread("results/review/atg16l1_limma_fixed.tsv")
z$res <- rbind(as.data.table(z$res)[method != "limma_fixed"], fx[, intersect(names(z$res), names(fx)), with = FALSE], fill = TRUE)
ctr_lab <- c(KO_vs_WT_Uninfect = "cKO vs WT\nuninfected", KO_vs_WT_Early = "cKO vs WT\nearly", KO_vs_WT_Late = "cKO vs WT\nlate", Late_vs_Uninfect_WT = "late vs uninfected\n(WT)")
dpu <- z$res[analysis == "ptm_DPU" & !is.na(pvalue) & method %in% names(lab)]
# panel A: calls among the sites tested by all four analyses in each contrast (same sites for every strategy),
# with the Benjamini-Hochberg adjustment recomputed over that common universe (review 2, point 1)
common <- dpu[, .(n = uniqueN(method)), by = .(feature_id, contrast)][n == 5, .(feature_id, contrast)]
common <- merge(common, data.table::fread("results/review/replicated_sites.tsv"), by = c("feature_id", "contrast"))   # replicated across the two mixtures (msqrob2 1.22.0 also tests the others)
dc <- merge(dpu, common, by = c("feature_id", "contrast"))
dc[, adj_common := p.adjust(pvalue, "BH"), by = .(method, contrast)]
cl <- dc[, .(called = sum(adj_common < 0.05, na.rm = TRUE), called_native_adjustment = sum(adj_pvalue < 0.05, na.rm = TRUE), tested = .N), by = .(method, contrast)]
cl[, strategy := factor(lab[method], levels = unname(lab))]; cl[, ctr := factor(ctr_lab[contrast], levels = unname(ctr_lab))]
pA <- ggplot(cl, aes(ctr, called, fill = strategy)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "sites called (usage, FDR 5%)", title = "Model comparison on the common universe", subtitle = "8,261 sites replicated in both mixtures and tested by all five analyses; BH recomputed", tag = "A") + theme_paper(8) +
  theme(legend.position = "bottom", plot.subtitle = element_text(size = 7)) + guides(fill = guide_legend(nrow = 3))
# observed correlation: residuals after removing condition and mixture effects, on complete pairs
# (primary definition, scripts/review11_correlation.R)
rh <- fread("results/review11/correlation_per_site_primary.tsv")[dataset == "Atg16l1" & !is.na(rho), .(feature_id, rho)]
pB <- ggplot(rh, aes(rho)) + geom_histogram(binwidth = 0.05, boundary = 0, fill = "#8c8c8c", colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = median(rh$rho), linetype = "dashed") +
  annotate("text", x = median(rh$rho), y = Inf, vjust = 1.4, hjust = -0.05, size = 2.6, label = sprintf("median %.2f", median(rh$rho))) +
  labs(x = expression("site-protein correlation per site, " * hat(rho)[obs]), y = "sites", tag = "B") + theme_paper(8)
k <- "KO_vs_WT_Late"
w <- dcast(dpu[contrast == k & method %in% c("limma_fixed", "msstatsptm")][, method := sub("limma_fixed", "limma", method)], feature_id ~ method, value.var = c("log2FC", "adj_pvalue"))
w[, called := factor(fifelse(adj_pvalue_limma < 0.05 & adj_pvalue_msstatsptm < 0.05, "both",
                     fifelse(adj_pvalue_limma < 0.05, "single model only", fifelse(adj_pvalue_msstatsptm < 0.05, "MSstatsPTM only", "neither"))),
                     levels = c("both", "single model only", "MSstatsPTM only", "neither"))]
w[is.na(called), called := "neither"]
r_c <- w[, cor(log2FC_limma, log2FC_msstatsptm, use = "complete.obs")]
pC <- ggplot(w[order(called == "neither", decreasing = TRUE)], aes(log2FC_limma, log2FC_msstatsptm, colour = called)) +
  geom_abline(colour = "grey70", linewidth = 0.3) + geom_point(size = 0.5, alpha = 0.7) +
  scale_colour_manual(values = c(both = "#2a2a2a", "single model only" = "#0b3d7a", "MSstatsPTM only" = "#eb6834", neither = "#d4d4d4"), name = "FDR 5%") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, size = 2.6, label = sprintf("cKO vs WT, late: r = %.3f, n = %d", r_c, sum(complete.cases(w[, 2:3])))) +
  labs(x = "per-site paired single model (default), usage log2FC", y = "MSstatsPTM (harmonised) usage log2FC", tag = "C") + theme_paper(8) +
  theme(legend.position = c(0.99, 0.01), legend.justification = c(1, 0), legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6.5),
        legend.title = element_text(size = 7), legend.background = element_rect(fill = "white", colour = NA)) + coord_equal()
# a compensated site: usage changes, abundance does not (paired single model, cKO vs WT late)
li <- rbind(z$res[method == "limma" & contrast == k & analysis == "ptm_DPA"], z$res[method == "limma_fixed" & contrast == k & analysis == "ptm_DPU"], fill = TRUE)
cc <- dcast(li, feature_id ~ analysis, value.var = c("log2FC", "adj_pvalue", "pvalue"))
cc <- cc[adj_pvalue_ptm_DPU < 0.01 & pvalue_ptm_DPA > 0.5 & abs(log2FC_ptm_DPA) < 0.1][order(-abs(log2FC_ptm_DPU))]
n_compensated <- nrow(cc)
# for the illustration, a site with at least three complete site-protein pairs in each group
gl <- x$annotation$ptm$condition; pairs_in <- function(f, g) { i <- match(f, x$ptm$meta$feature_id); j <- gl == g
  sum(!is.na(x$ptm$intensity[i, j]) & !is.na(x$ptm$protein_intensity[i, j])) }
cc <- cc[vapply(feature_id, function(f) min(pairs_in(f, "WT_Late"), pairs_in(f, "KO_Late")), numeric(1)) >= 3]
site <- cc$feature_id[1]
i <- match(site, x$ptm$meta$feature_id); g <- x$annotation$ptm$condition
prof <- rbind(data.table(sample = colnames(x$ptm$intensity), condition = g, value = x$ptm$intensity[i, ], what = "site"),
              data.table(sample = colnames(x$ptm$intensity), condition = g, value = x$ptm$protein_intensity[i, ], what = "protein"),
              data.table(sample = colnames(x$ptm$intensity), condition = g, value = x$ptm$intensity[i, ] - x$ptm$protein_intensity[i, ], what = "usage"))
prof <- prof[condition %in% c("WT_Late", "KO_Late")]
prof[, condition := factor(sub("_Late", "", condition), levels = c("WT", "KO"), labels = c("WT", "cKO"))]
prof[, value := value - mean(value[condition == "WT"], na.rm = TRUE), by = what]
prof[, what := factor(what, levels = c("site", "protein", "usage"))]
gene <- x$ptm$meta$gene[i]
pD <- ggplot(prof, aes(condition, value)) + geom_hline(yintercept = 0, colour = "grey80") +
  geom_point(position = position_jitter(width = 0.08, seed = 1), size = 1.6, colour = "#2a2a2a") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, linewidth = 0.3, colour = "#0b3d7a") + facet_wrap(~ what) +
  labs(x = "late infection", y = "log2 intensity (relative to WT mean)", tag = "C",
       title = sprintf("%s %s: a compensated site", gene, sub("^[^_]*_", "", site))) + theme_paper(8)
fig <- (pA + theme(legend.position = "right") + guides(fill = guide_legend(ncol = 1))) / (pB | pD) + plot_layout(heights = c(1, 1.05))
ggsave("figures/Fig4_atg16l1.pdf", fig, width = 182, height = 150, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros")
system("pdftoppm -r 300 -png -singlefile figures/Fig4_atg16l1.pdf figures/Fig4_atg16l1")
# Fig. S7: per-contrast agreement (log2FC correlation) and calls tested
cl_all <- dpu[, .(called = sum(adj_pvalue < 0.05, na.rm = TRUE), tested = .N), by = .(method, contrast)]
cl_all[, strategy := factor(lab[method], levels = unname(lab))]; cl_all[, ctr := factor(ctr_lab[contrast], levels = unname(ctr_lab))]
S7a <- ggplot(cl_all, aes(ctr, called, fill = strategy)) + geom_col(position = position_dodge(0.8), width = 0.75) + scale_fill_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "sites called (usage, FDR 5%)", title = "Atg16l1: usage calls over the native tested universe of each strategy (own BH adjustment)") + theme_paper(8) + theme(legend.position = "bottom")
S7 <- ggplot(cl_all, aes(ctr, tested, fill = strategy)) + geom_col(position = position_dodge(0.8), width = 0.75) + scale_fill_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "sites tested for usage", title = "Atg16l1: sites tested per strategy and contrast") + theme_paper(8) + theme(legend.position = "bottom")
# abundance (DPA) does not involve the protein, so every single-model variant gives the same test: shown once, as the default
dpa <- z$res[analysis == "ptm_DPA" & !is.na(pvalue) & method %in% c("limma", "msqrob2ptm", "msstatsptm"), .(called = sum(adj_pvalue < 0.05, na.rm = TRUE)), by = .(method, contrast)]
dpa[method == "limma", method := "limma_fixed"]
dpa[, strategy := factor(lab[method], levels = unname(lab))]; dpa[, ctr := factor(ctr_lab[contrast], levels = unname(ctr_lab))]
S7b <- ggplot(dpa[!is.na(strategy)], aes(ctr, called, fill = strategy)) + geom_col(position = position_dodge(0.8), width = 0.75) + scale_fill_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "sites called (abundance, FDR 5%)", title = "Atg16l1: site abundance (DPA) calls") + theme_paper(8) + theme(legend.position = "bottom")
ggsave("figures/FigS_atg16l1.pdf", S7 / S7a / S7b + plot_layout(guides = "collect") & theme(legend.position = "bottom"), width = 180, height = 215, units = "mm")
ggsave("figures/FigS_atg16l1.png", S7 / S7a / S7b + plot_layout(guides = "collect") & theme(legend.position = "bottom"), width = 180, height = 215, units = "mm", dpi = 200)
wb <- createWorkbook(); for (nm in c("Fig4A_calls", "Fig4B_rho", "Fig4C_profile")) addWorksheet(wb, nm)
writeData(wb, "Fig4A_calls", cl); writeData(wb, "Fig4B_rho", rh); writeData(wb, "Fig4C_profile", prof)
saveWorkbook(wb, "source_data/SourceData_Figure4.xlsx", overwrite = TRUE)
cat("compensated site:", site, gene, "DPU", round(cc$log2FC_ptm_DPU[1], 2), "DPA", round(cc$log2FC_ptm_DPA[1], 2), "n compensated (usage FDR < 1 %, abundance |log2FC| < 0.1, p > 0.5)", n_compensated, "\n")
sd <- li[feature_id == site & analysis == "ptm_DPU"]; cat("usage se", round(sd$se, 3), "df", round(sd$df, 1), "CI", round(sd$log2FC + c(-1, 1) * qt(0.975, sd$df) * sd$se, 2), "\n")
print(dcast(cl, contrast ~ method, value.var = "called")); print(dcast(cl, contrast ~ method, value.var = "tested"))
cat("rho median", median(rh$rho), "IQR", quantile(rh$rho, c(.25, .75)), "n", nrow(rh), "\n")
print(z$cors); print(z$runtime)
