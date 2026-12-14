# Figure 2: what the effective site-protein correlation r changes.
# (A) Expected variance estimate of the usage change relative to its true variance, against r (Eq. 9), for the three ways
#     of handling the pairing. (B) Threshold r* above which pairing gains power over an unpaired model (Eq. 10), against
#     the number of samples per condition (two conditions): without moderation, with prior degrees of freedom of 4 and 10
#     at p < 0.001, with the range of the threshold between p < 0.01 and p < 0.0001 at 4 prior degrees of freedom (ribbon),
#     and with the degrees of freedom of Eq. 11 for a site variance six times the protein's. The grey band is the range of
#     the median effective correlation of the 14 datasets (results/motrpac/effective_correlation_14_datasets.tsv).
# (C) Number of p-values below 0.001 relative to the number expected, against the site-to-protein variance ratio, for sites
#     without usage change, with complete pairs and an effective correlation of zero (simulations/df_check_unequal_variances.R;
#     4 million sites per point, no moderation): a paired t-test, a test with one variance pooled over site and protein, and a
#     test with two variances and Welch-Satterthwaite degrees of freedom. Points: the paired and pooled tests with moderated
#     variances (4 prior degrees of freedom, simulations/df_check_moderated.R). The grey band is the range of the
#     median variance ratio of the 14 datasets.
# The keys are placed under the panels.
# Run from the draft folder: Rscript scripts/fig_theory.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
DS <- fread("results/motrpac/effective_correlation_14_datasets.tsv"); band <- range(DS$median_r)
sub_th <- theme(plot.subtitle = element_text(size = 6.8, colour = "grey15", hjust = 0.5, lineheight = 0.9, margin = margin(0, 0, 2, 0)))
key_th <- theme(legend.position = "bottom", legend.direction = "vertical", legend.justification = "left", legend.box = "vertical", legend.box.just = "left", legend.text = element_text(size = 6.3, lineheight = 0.88, margin = margin(t = 1.3, b = 1.3)),
                legend.key.height = unit(3.4, "mm"), legend.key.width = unit(6, "mm"), legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0.3, "mm"), legend.box.margin = margin(-4, 0, 0, -14), axis.title.y = element_text(size = 7.6), axis.title.x = element_text(size = 7.8))
ink <- "grey15"; cols <- c(per = "#0b3d7a", con = "#5b9be6", unp = "#2a78d6")   # the colours of the analyses in Figures 4 to 6
# A ---------------------------------------------------------------------------------------------------------
r <- seq(-0.2, 0.7, 0.005); cc <- 0.3
a <- rbind(data.table(r, form = "per", v = 1), data.table(r, form = "unp", v = 1 / (1 - r)), data.table(r, form = "con", v = (1 - r * cc) / ((1 - r) * (1 + cc))))
a[, form := factor(form, levels = c("per", "con", "unp"))]
labA <- c(per = "per-site model (each site paired\nwith its own protein)", con = "consensus model (one correlation\nfor all sites, here 0.3)", unp = "unpaired model (no pairing)")
pA <- ggplot(a, aes(r, v, colour = form)) +
  annotate("rect", xmin = band[1], xmax = band[2], ymin = 0.55, ymax = 3.4, fill = "grey88") +
  annotate("text", x = mean(band), y = 0.635, label = "14 datasets", size = 2.5, colour = "grey30") +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) + geom_line(aes(linetype = form), linewidth = 0.9) +
  scale_linetype_manual(values = c(per = "solid", con = "solid", unp = "22"), labels = labA, name = NULL) +
  scale_colour_manual(values = cols, labels = c(per = "per-site model (each site paired\nwith its own protein)", con = "consensus model (one correlation\nfor all sites, here 0.3)", unp = "unpaired model (no pairing)"), name = NULL) +
  scale_y_continuous(trans = "log2", breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) + scale_x_continuous(breaks = seq(-0.2, 0.6, 0.2)) +
  coord_cartesian(ylim = c(0.58, 3.3), xlim = c(-0.2, 0.7), expand = FALSE) +
  labs(x = "effective correlation r of the site", y = expression("estimated variance / true variance (" * 1/lambda^2 * ")"), tag = "A", subtitle = "Source 1: covariance ignored (Eq. 9)") + theme_paper(9) + sub_th + key_th
# B ---------------------------------------------------------------------------------------------------------
thr <- function(n, d0, alpha = 0.001, k = 1) { nu <- 2 * n - 2; tq <- function(m) qt(1 - alpha / 2, m); 1 - (tq(d0 + nu * (1 + k)^2 / (1 + k^2)) / tq(d0 + nu))^2 }
n <- seq(2, 10, 0.25)
b <- rbind(data.table(n, kk = "d0", r = thr(n, 0)), data.table(n, kk = "d4", r = thr(n, 4)), data.table(n, kk = "d10", r = thr(n, 10)), data.table(n, kk = "k6", r = thr(n, 4, k = 6)))
b[, kk := factor(kk, levels = c("d0", "d4", "d10", "k6"))]; rib <- data.table(n, lo = thr(n, 4, 0.01), hi = thr(n, 4, 0.0001))
labB <- c(d0 = "no moderation", d4 = "4 prior degrees of freedom (ribbon:\nfrom p < 0.01 to p < 0.0001)", d10 = "10 prior degrees of freedom", k6 = "4 prior degrees of freedom, site variance\n6 times the protein's (Eq. 11)")
pB <- ggplot(b, aes(n, r)) +
  annotate("rect", xmin = 2, xmax = 10, ymin = band[1], ymax = band[2], fill = "grey88") +
  annotate("text", x = 9.9, y = 0.0, label = "14 datasets", size = 2.5, colour = "grey30", hjust = 1) +
  geom_ribbon(data = rib, aes(x = n, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey20", alpha = 0.14) +
  geom_line(aes(linetype = kk, colour = kk), linewidth = 0.7) +
  scale_linetype_manual(values = c(d0 = "dotted", d4 = "solid", d10 = "longdash", k6 = "dotdash"), labels = labB, name = NULL) + scale_colour_manual(values = c(d0 = ink, d4 = ink, d10 = ink, k6 = "grey45"), labels = labB, name = NULL) +
  scale_x_continuous(breaks = 2:10) + scale_y_continuous(breaks = seq(0, 0.8, 0.2)) + coord_cartesian(ylim = c(-0.06, 0.86), xlim = c(2, 10), expand = FALSE) +
  labs(x = "samples per condition (two conditions)", y = "threshold r* above which\npairing gains power", tag = "B", subtitle = "Pairing threshold (Eq. 10, p < 0.001)") + theme_paper(9) + sub_th + key_th
# C ---------------------------------------------------------------------------------------------------------
D <- fread("results/low_correlation/df_check_curve.tsv"); kb <- range(fread("results/motrpac/effective_correlation_distributions.tsv")$median_k)
cc <- melt(D[, .(n, k = as.numeric(k), paired = paired_ratio, pooled = pooled_ratio, welch = welch_ratio)], id.vars = c("n", "k"), variable.name = "test", value.name = "ratio")
cc[, test := factor(test, levels = c("paired", "welch", "pooled"))]; cc[, size := factor(n, levels = c(3, 5), labels = c("3 samples per condition", "5 samples per condition"))]
M <- fread("results/spread_small_changes/df_check_moderated.tsv")[alpha == 0.001]
mm <- melt(M[, .(n, k = as.numeric(k), paired = paired_ratio, pooled = pooled_ratio)], id.vars = c("n", "k"), variable.name = "test", value.name = "ratio")
mm[, test := factor(test, levels = c("paired", "welch", "pooled"))]; mm[, size := factor(n, levels = c(3, 5), labels = c("3 samples per condition", "5 samples per condition"))]
colsC <- c(paired = "#0b3d7a", welch = "#8e5bc4", pooled = "#2a78d6")
pC <- ggplot(cc, aes(k, ratio, colour = test)) +
  annotate("rect", xmin = kb[1], xmax = kb[2], ymin = 0.5, ymax = 6.2, fill = "grey88") + annotate("text", x = sqrt(kb[1] * kb[2]), y = 0.7, label = "14 datasets", size = 2.5, colour = "grey30") +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) + geom_line(aes(linetype = size), linewidth = 0.7) +
  geom_point(data = mm, aes(shape = size), size = 1.5, stroke = 0.6, fill = "white") +
  scale_colour_manual(values = colsC, breaks = c("pooled", "welch", "paired"), labels = c(pooled = "unpaired test, one pooled variance", welch = "unpaired test, two variances (Welch)", paired = "paired test"), name = NULL) +
  scale_linetype_manual(values = c("solid", "22"), labels = c("3 samples per condition", "5 samples per condition"), name = NULL) +
  scale_shape_manual(values = c(21, 24), labels = c("3 samples, moderated variances\n(4 prior degrees of freedom)", "5 samples, moderated variances"), name = NULL) +
  scale_x_continuous(trans = "log2", breaks = c(1, 2, 4, 8, 16, 32)) + scale_y_continuous(breaks = 1:6) + coord_cartesian(ylim = c(0.5, 6.2), xlim = c(1, 32), expand = FALSE) +
  labs(x = "site variance / protein variance", y = "p-values below 0.001 /\nnumber expected at this level", tag = "C", subtitle = "Source 2: degrees of freedom\noverstated (Eq. 11), sites without\nusage change, r = 0") + theme_paper(9) + sub_th + key_th +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = NA)), linetype = guide_legend(order = 2, override.aes = list(shape = NA)), shape = guide_legend(order = 3))
fig <- pA + pB + pC + plot_layout(widths = c(1, 1, 1))
ggsave("figures/Fig_theory.pdf", fig, width = 177, height = 110, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros"); ggsave("figures/Fig_theory.png", fig, width = 177, height = 110, units = "mm", dpi = 300, bg = "white")
cat("range of the median effective correlation:", round(band, 3), "\n"); print(dcast(b[n %in% 2:10], n ~ kk, value.var = "r"), digits = 2); print(rib[n %in% c(3, 5)])
