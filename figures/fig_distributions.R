# Figure 3: the effective site-protein correlation in 14 datasets.
# (A) Distribution over sites of the per-site estimates (site_protein_correlation()) in each dataset: observed (filled),
#     and expected from sampling error alone if every site had the median value (line); tick and number, median.
# (B) Rat study: Spearman correlation, between two tissues, of the mean estimate of each protein.
# (C) Rat study, seven phosphoproteomes: Gene Ontology terms whose proteins have a higher or lower effective correlation.
# Inputs: results/motrpac, results/yeast, results/real/atg16l1_results.rds, results/spikein_results_limma_published.rds.
# Run from the draft folder: Rscript scripts/fig_distributions.R <DiffPTM package>
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
suppressMessages(devtools::load_all(commandArgs(TRUE)[1], quiet = TRUE)); set.seed(11)
mod_col <- c(phosphorylation = "#0b3d7a", acetylation = "#1baf7a", ubiquitylation = "#eb6834")
tname <- c(CORTEX = "brain cortex", HEART = "heart", KIDNEY = "kidney", LIVER = "liver", LUNG = "lung", SKMGN = "muscle", WATSC = "white adipose"); mname <- c(PHOSPHO = "phosphorylation", ACETYL = "acetylation", UBIQ = "ubiquitylation")
# per-site estimates -----------------------------------------------------------------------------------------
z <- readRDS("results/real/atg16l1_results.rds"); zs <- readRDS("results/spikein_results_limma_published.rds"); zy <- readRDS("results/yeast/yeast_experiment.rds")
rep_sites <- fread("results/review/replicated_sites.tsv")$feature_id
get <- function(x, min_df, keep = NULL) { s <- as.data.table(site_protein_correlation(x)); if (!is.null(keep)) s <- s[feature_id %in% keep]; s[residual_df >= min_df, .(r = effective_correlation, df = residual_df, k = var_ratio)] }
P <- rbind(cbind(dataset = "mouse macrophages (Atg16l1)", modification = "phosphorylation", study = 1, get(z$x, 8, rep_sites)),
           cbind(dataset = "yeast cultures", modification = "phosphorylation", study = 2, get(zy$x, 12)),
           cbind(dataset = "spike-in (technical replicates)", modification = "ubiquitylation", study = 3, get(zs$x, 4)))
R <- fread("results/motrpac/motrpac_site_protein_correlation.tsv.gz")[residual_df >= 20]
P <- rbind(P, R[, .(dataset = paste0("rat ", tname[tissue]), modification = mname[assay], study = 4, r = effective_correlation, df = residual_df, k = var_ratio)])
P[, key := paste(dataset, modification)]
S <- P[, .(sites = .N, median = median(r), q25 = quantile(r, 0.25), q75 = quantile(r, 0.75), sd = sd(r), df = as.numeric(median(df)), median_k = median(k)), by = .(key, dataset, modification, study)]
S <- S[order(study, match(modification, names(mod_col)), -median)]
S[, label := sprintf("%s%s\n%s sites, %g df", dataset, ifelse(study == 4, c(phosphorylation = "", acetylation = ", acetylation", ubiquitylation = ", ubiquitylation")[modification], ""), format(sites, big.mark = ",", trim = TRUE), df)]
S[, label := factor(label, levels = label)]
# estimates expected from sampling error alone: every site has the median effective correlation r0, its own residual degrees
# of freedom and its own variance ratio k (the within-sample correlation that gives r0 at this ratio is r0 (1 + k) / (2 sqrt(k)),
# bounded by 0.999); one Gaussian draw per site
samp <- function(nu, k, r0) { out <- numeric(length(nu)); for (v in unique(nu)) { i <- which(nu == v); n <- length(i); rho <- pmax(pmin(r0 * (1 + k[i]) / (2 * sqrt(k[i])), 0.999), -0.999)
    u <- matrix(rnorm(n * v), n); w <- rho * u + sqrt(1 - rho^2) * matrix(rnorm(n * v), n); S <- sqrt(k[i]) * u
    out[i] <- 2 * rowSums(S * w) / (rowSums(S^2) + rowSums(w^2)) }; out }
dens <- function(v, lab, what) { d <- density(v, from = -1, to = 1, n = 256, adjust = 1.1); data.table(label = lab, what = what, x = d$x, y = d$y / max(d$y)) }
D <- rbindlist(lapply(seq_len(nrow(S)), function(i) { v <- P[key == S$key[i]]; sm <- unlist(lapply(1:3, function(b) samp(v$df, v$k, S$median[i])))
  o <- density(v$r, from = -1, to = 1, n = 256, adjust = 1.1); e <- density(sm, from = -1, to = 1, n = 256, adjust = 1.1); m <- max(o$y, e$y)
  S[i, `:=`(sd_sampling = sd(sm), q25_sampling = quantile(sm, 0.25), q75_sampling = quantile(sm, 0.75))]
  rbind(data.table(label = S$label[i], modification = S$modification[i], what = "observed", x = o$x, y = o$y / m), data.table(label = S$label[i], modification = S$modification[i], what = "sampling error alone", x = e$x, y = e$y / m)) }))
fwrite(S, "results/motrpac/effective_correlation_distributions.tsv", sep = "\t")
pA <- ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_area(data = D[what == "observed"], aes(x, y, fill = modification), alpha = 0.55) +
  geom_line(data = D[what == "sampling error alone"], aes(x, y, linetype = "expected from sampling error alone"), colour = "grey15", linewidth = 0.35) +
  geom_segment(data = S, aes(x = median, xend = median, y = 0, yend = 1.02), colour = "grey10", linewidth = 0.45) +
  geom_text(data = S, aes(x = 0.98, y = 0.62, label = sub("-0.00", "0.00", sprintf("median %.2f", median))), hjust = 1, size = 2.3, colour = "grey15") +
  facet_grid(label ~ ., switch = "y") + scale_fill_manual(values = mod_col, name = NULL) + scale_linetype_manual(values = "solid", name = NULL) +
  scale_x_continuous(breaks = seq(-1, 1, 0.5)) + scale_y_continuous(breaks = NULL) + coord_cartesian(xlim = c(-1, 1), ylim = c(0, 1.08), expand = FALSE) +
  labs(x = "effective correlation estimated for each site", y = NULL, tag = "A") + theme_paper(9) +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 1, size = 6.3, face = "plain", lineheight = 0.9), strip.placement = "outside", panel.spacing.y = unit(1.1, "mm"), panel.grid = element_blank(),
        legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 6.8), legend.key.size = unit(3, "mm"), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0)) +
  guides(fill = guide_legend(order = 1), linetype = guide_legend(order = 2))
# B ---------------------------------------------------------------------------------------------------------
rp <- fread("results/motrpac/motrpac_reproducibility_between_tissues.tsv"); tl <- tname[sort(names(tname))]; tl[tl == "brain cortex"] <- "cortex"; tn2 <- tname; tn2["CORTEX"] <- "cortex"
rp[, `:=`(a = factor(tn2[tissue_1], levels = tl), b = factor(tn2[tissue_2], levels = rev(tl)))]
pB <- ggplot(rp, aes(a, b, fill = spearman_proteins)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = sprintf("%.2f", spearman_proteins), colour = spearman_proteins > 0.33), size = 2.4) +
  scale_fill_gradient(low = "#e8f0fb", high = "#0b3d7a", limits = c(0, 0.5)) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  labs(x = NULL, y = NULL, tag = "B", subtitle = "rat, phosphorylation: correlation between\ntwo tissues of the mean value of each protein") + theme_paper(9) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1, size = 7), axis.text.y = element_text(size = 7), legend.position = "none", plot.subtitle = element_text(size = 7.5, colour = "grey25"), plot.title.position = "plot")
# C ---------------------------------------------------------------------------------------------------------
TT <- fread("results/motrpac/motrpac_function_terms.tsv.gz")[assay == "PHOSPHO"]
sel <- c("transmembrane transport", "extracellular matrix", "intermediate filament", "myofibril", "mitochondrial inner membrane", "cell surface",
         "chromatin binding", "protein kinase activity", "sequence-specific DNA binding", "mRNA metabolic process", "RNA biosynthetic process", "ubiquitin-like protein ligase activity")
e <- TT[name %in% sel]; ord <- e[, .(m = mean(mean_r)), by = name][order(m)]; e[, name := factor(name, levels = ord$name)]
oth <- e[, .(m = mean(mean_r_other))]$m
pC <- ggplot(e, aes(mean_r, name)) + geom_vline(xintercept = oth, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_point(aes(fill = fdr < 0.05), shape = 21, size = 1.7, colour = "#0b3d7a", stroke = 0.35, alpha = 0.9) +
  scale_fill_manual(values = c(`TRUE` = "#0b3d7a", `FALSE` = "white"), labels = c(`TRUE` = "differs from the other proteins (5% FDR)", `FALSE` = "does not differ"), name = NULL) +
  labs(x = "mean effective correlation of the proteins\n(one point per tissue, dashed line: other proteins)", y = NULL, tag = "C", subtitle = "rat, phosphorylation: Gene Ontology terms") + theme_paper(9) +
  theme(axis.text.y = element_text(size = 6.8), legend.position = "bottom", legend.text = element_text(size = 6.8), legend.key.size = unit(3, "mm"), axis.title.x = element_text(size = 7.5), panel.grid.major.y = element_line(colour = "grey94"),
        plot.subtitle = element_text(size = 7.5, colour = "grey25"), legend.margin = margin(0, 0, 0, 0), plot.title.position = "plot") + guides(fill = guide_legend(nrow = 2, reverse = TRUE)) + theme(legend.justification = "left", legend.box.margin = margin(0, 0, 0, -60))
fig <- pA + (pB / pC + plot_layout(heights = c(0.82, 1))) + plot_layout(widths = c(1.12, 1))
ggsave("figures/Fig_distributions.pdf", fig, width = 177, height = 168, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros"); ggsave("figures/Fig_distributions.png", fig, width = 177, height = 168, units = "mm", dpi = 300, bg = "white")
options(width = 200); S[, share_beyond_sampling := pmax(0, 1 - sd_sampling^2 / sd^2)]; fwrite(S, "results/motrpac/effective_correlation_distributions.tsv", sep = "\t")
print(S[, .(label = gsub("\n", " | ", label), median = round(median, 3), q25 = round(q25, 2), q75 = round(q75, 2), k = round(median_k, 1), sd = round(sd, 3), sd_sampling = round(sd_sampling, 3), share = round(share_beyond_sampling, 2))])
