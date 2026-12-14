# Fig. S17: design of the Atg16l1 TMT experiment and replication of the sites across the two mixtures
# (inputs written by scripts/realdata_checks_per_site.R)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); source("scripts/theme.R")
des <- fread("results/joint_missing_checks/atg16l1_design.tsv"); rp <- fread("results/joint_missing_checks/atg16l1_site_replication.tsv"); uc <- fread("results/joint_missing_checks/atg16l1_usage_counts.tsv")
des[, c("genotype", "state") := tstrsplit(condition, "_")]
des[, group := factor(paste(fifelse(genotype == "KO", "cKO", "WT"), c(Uninfect = "uninfected", Early = "early", Late = "late")[state]),
                      levels = rev(c("WT uninfected", "cKO uninfected", "WT early", "cKO early", "WT late", "cKO late")))]
des[, k := seq_len(.N), by = .(group, mixture)]; des[, n := .N, by = .(group, mixture)]
des[, xpos := as.integer(mixture) + (k - (n + 1) / 2) * 0.22]
pA <- ggplot(des, aes(xpos, group)) +
  geom_tile(data = unique(des[, .(mixture, group)]), aes(x = as.integer(mixture), y = group), fill = "#f1f5fa", colour = "white", width = 0.94, height = 0.9) +
  geom_point(size = 4.2, colour = "#0b3d7a") +
  scale_x_continuous(breaks = 1:2, labels = c("TMT mixture 1\n(11 channels)", "TMT mixture 2\n(11 channels)"), limits = c(0.5, 2.5), position = "top") +
  labs(x = NULL, y = NULL, title = "Channels per group and mixture", tag = "A") + theme_paper(9) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 9, colour = "grey15"))
rp[, category := factor(sub("quantified in ", "", category), levels = rev(sub("quantified in ", "", category)))]
pB <- ggplot(rp, aes(sites, category)) + geom_col(fill = "#8c8c8c", width = 0.6) +
  geom_text(aes(label = sprintf("%s (%s with a\nquantified protein)", format(sites, big.mark = ","), format(with_quantified_protein, big.mark = ","))),
            hjust = 0, nudge_x = 200, size = 2.7, colour = "grey15", lineheight = 0.9) +
  scale_x_continuous(labels = function(v) format(v, big.mark = ","), breaks = c(0, 4000, 8000), limits = c(0, 15500), expand = expansion(mult = c(0, 0))) +
  labs(x = "phosphosites after filtering (21,770)", y = NULL, title = "Sites quantified in", tag = "B") + theme_paper(9) +
  theme(panel.grid.major.y = element_blank())
ctr_lab <- c(KO_vs_WT_Uninfect = "cKO vs WT\nuninfected", KO_vs_WT_Early = "cKO vs WT\nearly", KO_vs_WT_Late = "cKO vs WT\nlate", Late_vs_Uninfect_WT = "WT: late vs\nuninfected")
cls <- c("replicated across mixtures (primary)", "single mixture (exploratory)")
d <- rbind(uc[, .(contrast, what = "sites tested for usage", class = cls[1], n = tested_replicated_mixtures)], uc[, .(contrast, what = "sites tested for usage", class = cls[2], n = tested_single_mixture)],
           uc[, .(contrast, what = "sites called at 5 % FDR", class = cls[1], n = significant_replicated_mixtures)], uc[, .(contrast, what = "sites called at 5 % FDR", class = cls[2], n = significant_single_mixture)])
d[, ctr := factor(ctr_lab[contrast], levels = unname(ctr_lab))]; d[, what := factor(what, levels = c("sites tested for usage", "sites called at 5 % FDR"))]; d[, class := factor(class, levels = cls)]
pC <- ggplot(d, aes(ctr, n, fill = class)) + geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = format(n, big.mark = ",")), position = position_dodge(0.75), vjust = -0.35, size = 2.4) +
  facet_wrap(~what, scales = "free_y") + scale_fill_manual(values = setNames(c("#0b3d7a", "#9ec5ee"), cls), name = NULL) +
  scale_y_continuous(labels = function(v) format(v, big.mark = ","), expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "sites (per-site model)", title = "Usage tests and calls by replication class", tag = "C") + theme_paper(9) +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 7.5))
g <- (pA + pB + plot_layout(widths = c(1, 1.25))) / pC + plot_layout(heights = c(1, 1.15))
ggsave("figures/FigS_atg16l1_design.pdf", g, width = 190, height = 170, units = "mm"); ggsave("figures/FigS_atg16l1_design.png", g, width = 190, height = 170, units = "mm", dpi = 200, bg = "white")
