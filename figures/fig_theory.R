# Figure 2: what the effective site-protein correlation r changes.
# (A) Expected variance estimate of the usage change relative to its true variance, against r (Eq. 9), for the three ways
#     of handling the pairing; (B) threshold r* above which pairing gains power over an unpaired model (Eq. 10), against
#     the number of samples per condition (two conditions), without and with moderation. The band is the range of the
#     median effective correlation of the 14 datasets (results/motrpac/effective_correlation_14_datasets.tsv).
# (C) Type I error of a test at p < 0.001, relative to 0.001, against the site-to-protein variance ratio, for null sites with
#     complete pairs and an effective correlation of zero, without moderation (scripts/review28_df_check.R; 4 million sites
#     per point): a paired t-test, a test with one variance pooled over site and protein, and a test with two variances and
#     Welch-Satterthwaite degrees of freedom. The band is the range of the median variance ratio of the 14 datasets.
# Run from the draft folder: Rscript scripts/fig_theory.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
DS <- fread("results/motrpac/effective_correlation_14_datasets.tsv"); band <- range(DS$median_r)
ink <- "grey15"; cols <- c(per = "#0b3d7a", con = "#2a78d6", unp = "#eb6834")
# A ---------------------------------------------------------------------------------------------------------
r <- seq(-0.2, 0.7, 0.005); cc <- 0.3
a <- rbind(data.table(r, form = "per", v = 1), data.table(r, form = "unp", v = 1 / (1 - r)), data.table(r, form = "con", v = (1 - r * cc) / ((1 - r) * (1 + cc))))
a[, form := factor(form, levels = c("per", "con", "unp"))]
pA <- ggplot(a, aes(r, v, colour = form)) +
  annotate("rect", xmin = band[1], xmax = band[2], ymin = 0.55, ymax = 3.4, fill = "grey88") +
  annotate("text", x = mean(band), y = 0.635, label = "14 datasets", size = 2.5, colour = "grey30") +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.9) +
  scale_colour_manual(values = cols, labels = c(per = "site paired with its protein", con = "one correlation for all\nsites (here 0.3)", unp = "no pairing"), name = NULL) +
  scale_y_continuous(trans = "log2", breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) + scale_x_continuous(breaks = seq(-0.2, 0.6, 0.2)) +
  coord_cartesian(ylim = c(0.58, 3.3), xlim = c(-0.2, 0.7), expand = FALSE) +
  labs(x = "effective correlation r of the site", y = expression("estimated variance / true variance (" * 1/lambda^2 * ")"), tag = "A") + theme_paper(9) +
  theme(legend.position = c(0.01, 0.99), legend.justification = c(0, 1), legend.text = element_text(size = 6.6, lineheight = 0.85), legend.key.height = unit(3.4, "mm"), legend.key.width = unit(5, "mm"),
        legend.background = element_rect(fill = "white", colour = NA), legend.margin = margin(1, 3, 1, 1), axis.title.y = element_text(size = 8))
# B ---------------------------------------------------------------------------------------------------------
thr <- function(nu, d0, alpha = 0.001) { tq <- function(m) qt(1 - alpha / 2, m); 1 - (tq(d0 + 2 * nu) / tq(d0 + nu))^2 }
n <- seq(2, 10, 0.25); b <- rbindlist(lapply(c(0, 4, 10), function(d0) data.table(n = n, d0 = d0, r = thr(2 * n - 2, d0))))
lab <- data.table(d0 = c(0, 4, 10), n = c(4.6, 2.15, 2.15), r = c(0.64, 0.375, 0.0), txt = c("no moderation", "typical moderation\n(prior df = 4)", "strong moderation\n(prior df = 10)"), h = c(0, 0, 0))
pB <- ggplot(b, aes(n, r, group = d0)) +
  annotate("rect", xmin = 2, xmax = 10, ymin = band[1], ymax = band[2], fill = "grey88") +
  annotate("text", x = 9.9, y = 0.0, label = "14 datasets", size = 2.5, colour = "grey30", hjust = 1) +
  geom_line(aes(linetype = factor(d0)), colour = ink, linewidth = 0.7) +
  geom_text(data = lab, aes(label = txt, hjust = h), size = 2.4, lineheight = 0.88, colour = ink) +
    scale_linetype_manual(values = c(`0` = "dotted", `4` = "solid", `10` = "longdash"), guide = "none") + scale_x_continuous(breaks = 2:10) + scale_y_continuous(breaks = seq(0, 0.8, 0.2)) +
  coord_cartesian(ylim = c(-0.06, 0.86), xlim = c(2, 10), expand = FALSE) +
  labs(x = "samples per condition (two conditions)", y = "threshold r* above which\npairing gains power", tag = "B") + theme_paper(9)
# C ---------------------------------------------------------------------------------------------------------
D <- fread("results/review28/df_check_curve.tsv"); kb <- range(fread("results/motrpac/effective_correlation_distributions.tsv")$median_k)
cc <- melt(D[, .(n, k = as.numeric(k), paired = paired_ratio, pooled = pooled_ratio, welch = welch_ratio)], id.vars = c("n", "k"), variable.name = "test", value.name = "ratio")
cc[, test := factor(test, levels = c("paired", "welch", "pooled"))]; cc[, size := factor(n, levels = c(3, 5), labels = c("3 samples per condition", "5 samples per condition"))]
colsC <- c(paired = "#0b3d7a", welch = "#8e5bc4", pooled = "#eb6834")
pC <- ggplot(cc, aes(k, ratio, colour = test)) +
  annotate("rect", xmin = kb[1], xmax = kb[2], ymin = 0.5, ymax = 6.2, fill = "grey88") + annotate("text", x = sqrt(kb[1] * kb[2]), y = 0.7, label = "14 datasets", size = 2.5, colour = "grey30") +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) + geom_line(aes(linetype = size), linewidth = 0.7) +
  scale_colour_manual(values = colsC, breaks = c("pooled", "welch", "paired"), labels = c(pooled = "no pairing, one pooled variance", welch = "no pairing, two variances", paired = "site paired with its protein"), name = NULL) +
  scale_linetype_manual(values = c("solid", "22"), labels = c("3 samples per condition", "5 samples per condition"), name = NULL) +
  scale_x_continuous(trans = "log2", breaks = c(1, 2, 4, 8, 16, 32)) + scale_y_continuous(breaks = 1:6) + coord_cartesian(ylim = c(0.5, 6.2), xlim = c(1, 32), expand = FALSE) +
  labs(x = "site variance / protein variance", y = "false positives at p < 0.001,\nrelative to the nominal number", tag = "C") + theme_paper(9) +
  theme(legend.position = c(0.02, 1), legend.justification = c(0, 1), legend.text = element_text(size = 6.2), legend.key.height = unit(2.7, "mm"), legend.key.width = unit(4.5, "mm"), legend.background = element_rect(fill = "white", colour = NA),
        legend.margin = margin(0.5, 2, 0.5, 1), legend.spacing.y = unit(0, "mm"), legend.box.background = element_rect(fill = "white", colour = NA), axis.title.y = element_text(size = 8)) + guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2))
fig <- pA + pB + pC + plot_layout(widths = c(1, 1, 1))
ggsave("figures/Fig_theory.pdf", fig, width = 177, height = 68, units = "mm", device = cairo_pdf, family = "TeX Gyre Heros"); ggsave("figures/Fig_theory.png", fig, width = 177, height = 68, units = "mm", dpi = 300, bg = "white")
cat("range of the median effective correlation:", round(band, 3), "\n"); print(dcast(b[n %in% 2:10], n ~ d0, value.var = "r"), digits = 2)
