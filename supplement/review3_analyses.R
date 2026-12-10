# Review 3: additional analyses.
#   A. zero-call datasets, median FDP and tested sites per headline entry (FDP convention: 0 when nothing is called)
#   B. tested fraction per truth class and performance on the common tested universe (30 combination datasets)
#   C. simulated biological correlation rho vs observed per-site correlation and limma consensus correlation
#   D. a global shift of the PTM assay between conditions under the three normalisation choices
#   E. Atg16l1 TMT design table (channel, mixture, genotype, infection state, replicate) and sites per protein
# Run from the draft folder: Rscript scripts/review3_analyses.R
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
suppressMessages(devtools::load_all(Sys.getenv("DIFFPTM_PKG", "../DiffPTM"), quiet = TRUE))
options(width = 220); out <- "results/review"; dir.create(out, showWarnings = FALSE)
fdp0 <- function(v) ifelse(is.na(v), 0, v)
q <- function(e) suppressWarnings(suppressMessages(e))

# ---- A. zero-call datasets, medians, tested sites -------------------------------------------------
m <- fread("results/sim2/sim2_metrics.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none"]
head_m <- m[rate == 0.2 & method %in% c("limma", "limma_fixed", "limma_allobs", "limma_unpaired", "msqrob2ptm", "msstatsptm", "msstatsptm_native")]
A1 <- head_m[, .(n_datasets = .N, zero_call_datasets = sum(n_called == 0), mean_fdp = round(mean(fdp0(observed_fdr)), 3),
                 mean_fdp_excluding_zero_call = round(mean(observed_fdr, na.rm = TRUE), 3), median_fdp = round(median(fdp0(observed_fdr)), 3),
                 p10_fdp = round(quantile(fdp0(observed_fdr), 0.1), 3), p90_fdp = round(quantile(fdp0(observed_fdr), 0.9), 3),
                 median_tested = as.numeric(median(n_tested)), min_tested = as.numeric(min(n_tested)), max_tested = as.numeric(max(n_tested)),
                 median_calls = as.numeric(median(n_called)), mean_sensitivity = round(mean(sensitivity), 3)),
             by = .(method, n_rep, rho)][order(method, n_rep, rho)]
A2 <- m[, .(setting = "all simulations", n_datasets = .N, zero_call_datasets = sum(n_called == 0), mean_fdp = round(mean(fdp0(observed_fdr)), 3),
            mean_fdp_excluding_zero_call = round(mean(observed_fdr, na.rm = TRUE), 3), median_fdp = round(median(fdp0(observed_fdr)), 3)), by = method]
f <- fread(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "factorial_metrics.tsv"))[analysis == "ptm_DPU" & fdr == 0.05]
A3 <- f[, .(setting = "factorial", n_datasets = .N, zero_call_datasets = sum(n_called == 0), mean_fdp = round(mean(fdp0(observed_fdr)), 3),
            mean_fdp_excluding_zero_call = round(mean(observed_fdr, na.rm = TRUE), 3), max_fdp = round(max(fdp0(observed_fdr)), 3)), by = method]
cat("== A. headline entries ==\n"); print(A1); cat("\n== all simulations ==\n"); print(A2); cat("\n== factorial ==\n"); print(A3)
fwrite(A1, file.path(out, "zero_call_headline.tsv"), sep = "\t"); fwrite(rbind(A2, A3, fill = TRUE), file.path(out, "zero_call_all.tsv"), sep = "\t")
cat("\nper-site ordinary t, zero-call datasets by n_rep and rho:\n")
print(f[method == "paired_fixed_ordinary", .(n = .N, zero = sum(n_called == 0), mean_fdp = round(mean(fdp0(observed_fdr)), 3), mean_fdp_excl = round(mean(observed_fdr, na.rm = TRUE), 3)), by = .(n_rep, rho)][order(n_rep, rho)])

# ---- B. tested fraction per truth class; common tested universe ------------------------------------
files <- list.files(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "combination"), "\\.rds$", full.names = TRUE)
TF <- list(); PF <- list()
for (fn in files) {
  z <- readRDS(fn); r <- as.data.table(z$res)[analysis == "ptm_DPU"]; tr <- as.data.table(z$truth)[analysis == "ptm_DPU"]
  g4 <- file.path(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "review4/grid"), paste0("grid_", z$meta$id, ".rds"))   # review 4: default = complete-pairs consensus
  if (file.exists(g4)) { s4 <- as.data.table(readRDS(g4)$sites)[analysis == "ptm_DPU"]       # "limma" = consensus (complete pairs), "limma_fixed" = per-site (default)
    s4[method == "consensus_complete", method := "limma"]; s4[method == "per_site", method := "limma_fixed"]
    r <- r[method != "limma_fixed"]; r[method == "limma", method := "limma_allobs"]
    r <- rbind(r, s4[method %in% c("limma", "limma_fixed")][, intersect(names(r), names(s4)), with = FALSE], fill = TRUE) }
  r <- merge(r, tr[, .(feature_id, positive, class)], by = "feature_id")
  r[, tested := !is.na(pvalue)]
  common <- r[, .(all_tested = all(tested)), by = feature_id][all_tested == TRUE, feature_id]
  r[, common := feature_id %in% common]
  r[common == TRUE, adj_common := p.adjust(pvalue, "BH"), by = method]
  r[, called := tested & adj_pvalue < 0.05]
  tf <- r[, .(fraction_tested = mean(tested), n_class = .N), by = .(method, class)]
  tf <- rbind(tf, r[, .(class = "all", fraction_tested = mean(tested), n_class = .N), by = method])
  pn <- r[, .(universe = "native", n_tested = sum(tested), n_called = sum(called), sensitivity = sum(called & positive == 1) / sum(positive == 1),
              fdp = fdp0(sum(called & positive == 0) / sum(called))), by = method]
  pc <- r[common == TRUE, .(universe = "common", n_tested = .N, n_called = sum(adj_common < 0.05),
                            sensitivity = sum(adj_common < 0.05 & positive == 1) / sum(positive == 1),
                            fdp = fdp0(sum(adj_common < 0.05 & positive == 0) / sum(adj_common < 0.05))), by = method]
  pc[, n_common := length(common)]
  TF[[fn]] <- cbind(z$meta[, c("id", "n_rep", "rho")], tf); PF[[fn]] <- cbind(z$meta[, c("id", "n_rep", "rho")], rbind(pn, pc, fill = TRUE))
}
TF <- rbindlist(TF); PF <- rbindlist(PF)
B1 <- TF[, .(fraction_tested = round(mean(fraction_tested), 3)), by = .(method, n_rep, class)]
B1w <- dcast(B1, method + n_rep ~ class, value.var = "fraction_tested")
B2 <- PF[, .(n = .N, n_tested = round(mean(n_tested)), n_called = round(mean(n_called)), sensitivity = round(mean(sensitivity), 3), fdp = round(mean(fdp), 3)),
         by = .(method, universe, n_rep, rho)][order(method, universe, n_rep, rho)]
B3 <- PF[, .(n = .N, n_tested = round(mean(n_tested)), sensitivity = round(mean(sensitivity), 3), fdp = round(mean(fdp), 3)), by = .(method, universe)][order(universe, method)]
cat("\n== B. fraction of sites tested per truth class (30 datasets) ==\n"); print(B1w)
cat("\n== B. native vs common universe, by setting ==\n"); print(B2); cat("\n== averaged ==\n"); print(B3)
cat("common universe size:", paste(range(PF[universe == "common", n_common]), collapse = "-"), "of", paste(range(PF[universe == "native", ][, .(n = TF[id == id, n_class[1]])]$n), collapse = "-"), "\n")
fwrite(B1w, file.path(out, "sim_tested_fraction_by_class.tsv"), sep = "\t"); fwrite(B2, file.path(out, "sim_common_universe_by_setting.tsv"), sep = "\t")
fwrite(PF, file.path(out, "sim_common_universe_per_dataset.tsv"), sep = "\t"); fwrite(B3, file.path(out, "sim_common_universe_summary.tsv"), sep = "\t")

# ---- C. simulated rho vs observed and consensus correlation ----------------------------------------
obs_cor <- function(x, min_pairs = 6) {
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity; grp <- as.character(groups_of(x, "ptm"))
  cS <- S; cP <- P
  for (g in unique(grp)) { j <- grp == g; cS[, j] <- S[, j] - rowMeans(S[, j], na.rm = TRUE); cP[, j] <- P[, j] - rowMeans(P[, j], na.rm = TRUE) }
  n <- rowSums(!is.na(cS) & !is.na(cP)); ok <- which(n >= min_pairs)
  r <- vapply(ok, function(i) suppressWarnings(cor(cS[i, ], cP[i, ], use = "complete")), numeric(1))
  list(median = median(r, na.rm = TRUE), iqr = unname(quantile(r, c(0.25, 0.75), na.rm = TRUE)), n = length(ok),
       pooled = cor(as.vector(cS), as.vector(cP), use = "complete"))
}
consensus_cor <- function(x) {
  M <- cbind(x$ptm$intensity, x$ptm$protein_intensity)
  comp <- c(rep("ptm", ncol(x$ptm$intensity)), rep("prot", ncol(x$ptm$protein_intensity)))
  grp <- c(as.character(groups_of(x, "ptm")), as.character(groups_of(x, "protein")))
  design <- model.matrix(~ 0 + factor(paste(comp, grp, sep = "__")))
  block <- factor(c(colnames(x$ptm$intensity), colnames(x$ptm$protein_intensity)))
  q(limma::duplicateCorrelation(M, design, block = block)$consensus.correlation)
}
C <- rbindlist(lapply(seq_len(nrow(gc <- expand.grid(seed = 1:3, rho = c(0, 0.5, 0.9), n_rep = c(3, 5)))), function(i) {
  g <- gc[i, ]
  sim <- simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = g$seed)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  oc <- obs_cor(x, min_pairs = if (g$n_rep == 3) 6 else 8)
  # noise-free check: correlation of the simulated sample effects themselves is rho by construction; the observed
  # correlation is lowered by measurement noise (sd 0.2 per feature), feature offsets and median-polish summarisation
  data.table(seed = g$seed, n_rep = g$n_rep, rho_simulated = g$rho, n_sites = oc$n, observed_median = round(oc$median, 3),
             observed_q25 = round(oc$iqr[1], 3), observed_q75 = round(oc$iqr[2], 3), observed_pooled = round(oc$pooled, 3),
             consensus_limma = round(consensus_cor(x), 3))
}))
Cs <- C[, .(n_datasets = .N, observed_median = round(mean(observed_median), 3), observed_q25 = round(mean(observed_q25), 3), observed_q75 = round(mean(observed_q75), 3),
            observed_pooled = round(mean(observed_pooled), 3), consensus_limma = round(mean(consensus_limma), 3), sites = round(mean(n_sites))), by = .(n_rep, rho_simulated)][order(n_rep, rho_simulated)]
cat("\n== C. simulated vs observed correlation ==\n"); print(Cs)
fwrite(C, file.path(out, "rho_simulated_vs_observed_per_dataset.tsv"), sep = "\t"); fwrite(Cs, file.path(out, "rho_simulated_vs_observed.tsv"), sep = "\t")

# ---- D. global shift of the PTM assay between conditions ------------------------------------------
D <- rbindlist(lapply(1:3, function(seed) rbindlist(lapply(c(0, 0.5), function(shift) rbindlist(lapply(c("none", "median", "global_median"), function(norm) {
  sim <- simulate_ptm_features(n_rep = 3, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed)
  x0 <- sim_to_experiment(sim)
  grp <- as.character(groups_of(x0, "ptm")); j <- grp == levels(groups_of(x0, "ptm"))[1]
  x0$ptm$intensity[, j] <- x0$ptm$intensity[, j] + shift             # every site of condition 1 up by `shift` log2 units
  x0 <- normalise(x0, c("protein", "ptm"), norm)
  x <- match_ptm_to_protein(filter_min_observed(x0, min_n = 2), "id")
  truth <- truth_table(x); ctr <- make_contrasts(x)
  r <- q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh"))
  mm <- merge(r[!is.na(r$pvalue), ], truth[truth$analysis == "ptm_DPU", ], by = c("feature_id", "analysis"))
  ev <- evaluate_against_truth(r, truth, fdr = 0.05)
  data.table(seed = seed, shift = shift, normalisation = norm, n_tested = ev$n_tested, n_called = ev$n_called, sensitivity = round(ev$sensitivity, 3),
             fdp = round(fdp0(ev$observed_fdr), 3), null_sites_called = round(mean(mm$adj_pvalue[mm$positive == 0] < 0.05), 3),
             median_usage_log2fc_null_sites = round(median(mm$log2FC[mm$positive == 0]), 3),
             median_usage_log2fc_usage_sites_minus_truth = round(median((mm$log2FC - mm$true_log2fc)[mm$class == "usage_driven"]), 3))
}))))))
Ds <- D[, .(n = .N, n_called = round(mean(n_called)), sensitivity = round(mean(sensitivity), 3), fdp = round(mean(fdp), 3), null_sites_called = round(mean(null_sites_called), 3),
            median_usage_null = round(mean(median_usage_log2fc_null_sites), 3), bias_usage_sites = round(mean(median_usage_log2fc_usage_sites_minus_truth), 3)), by = .(shift, normalisation)]
cat("\n== D. global PTM shift (condition 1 sites + shift log2) by normalisation ==\n"); print(Ds)
fwrite(D, file.path(out, "global_shift_per_dataset.tsv"), sep = "\t"); fwrite(Ds, file.path(out, "global_shift_summary.tsv"), sep = "\t")

# ---- E. Atg16l1 design table and sites per protein --------------------------------------------------
za <- readRDS("results/real/atg16l1_results.rds"); ann <- as.data.table(za$x$annotation$ptm)
annp <- as.data.table(za$x$annotation$protein)
E <- ann[, .(channel = sample, mixture = mixture, genotype = sub("_.*", "", sample), infection = sub("^[A-Z]+_([A-Za-z]+)_.*", "\\1", sample),
             replicate = sub(".*_", "", sample), condition = condition,
             in_protein_assay = sample %in% annp$sample)]
E[, infection := factor(infection, levels = c("Uninfect", "Early", "Late"), labels = c("uninfected", "early infection", "late infection"))]
setorder(E, mixture, genotype, infection, replicate)
cat("\n== E. Atg16l1 design ==\n"); print(E)
cat("\nchannels per condition and mixture:\n"); print(dcast(E[, .N, by = .(condition, mixture)], condition ~ mixture, value.var = "N"))
# estimability: rank of the design with and without the mixture term
des <- model.matrix(~ 0 + condition + factor(mixture), E); cat("design rank (6 conditions + mixture):", qr(des)$rank, "of", ncol(des), "columns\n")
# sites per protein (sites with a quantified protein) and in the simulation
pid <- za$x$ptm$meta$matched_protein; pid[pid == ""] <- NA
spp <- table(table(pid[!is.na(pid)]))
cat("\nsites per quantified protein (Atg16l1):\n"); print(spp); cat("mean", round(mean(table(pid[!is.na(pid)])), 2), "median", median(table(pid[!is.na(pid)])), "max", max(table(pid[!is.na(pid)])), "\n")
sim <- simulate_ptm_features(n_rep = 3, rho = 0.5, seed = 1); sp_sim <- table(table(sim$truth$protein))
cat("sites per protein (simulation, proteins with >= 1 site):\n"); print(sp_sim)
wb <- createWorkbook(); addWorksheet(wb, "design"); writeData(wb, "design", E)
addWorksheet(wb, "channels_per_condition"); writeData(wb, "channels_per_condition", dcast(E[, .N, by = .(condition, mixture)], condition ~ mixture, value.var = "N"))
addWorksheet(wb, "sites_per_protein"); writeData(wb, "sites_per_protein", data.table(sites_per_protein = as.integer(names(spp)), proteins_atg16l1 = as.integer(spp)))
saveWorkbook(wb, "source_data/Table_S11_atg16l1_design.xlsx", overwrite = TRUE)
fwrite(E, file.path(out, "atg16l1_design.tsv"), sep = "\t")
cat("\ndone\n")

# ---- supplementary tables and Fig. S15 ------------------------------------------------------------
add_sheets <- function(path, sheets) {
  wb <- loadWorkbook(path)
  for (nm in names(sheets)) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]], headerStyle = createStyle(textDecoration = "bold")) }
  saveWorkbook(wb, path, overwrite = TRUE)
}
add_sheets("source_data/Table_S8_factorial_sensitivity.xlsx", list(rho_simulated_vs_observed = Cs, rho_observed_per_dataset = C, global_shift_summary = Ds, global_shift_per_dataset = D))
add_sheets("source_data/Table_S9_combination.xlsx", list(sim_tested_fraction_by_class = B1w, sim_common_universe_by_setting = B2, sim_common_universe_per_dataset = PF))
suppressPackageStartupMessages(library(ggplot2)); source("scripts/theme.R")
Cl <- melt(C[, .(seed, n_rep, rho_simulated, `per-site observed, median over sites` = observed_median, `limma consensus (duplicateCorrelation)` = consensus_limma)],
           id.vars = c("seed", "n_rep", "rho_simulated"), variable.name = "estimate")
Cl[, rep_lab := paste(n_rep, "vs", n_rep, "samples")]
real <- data.table(label = c("spike-in (0.03)", "Atg16l1 (0.23)"), y = c(0.03, 0.23))
pS15 <- ggplot(Cl, aes(rho_simulated, value, colour = estimate, shape = estimate)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey60") +
  geom_hline(data = real, aes(yintercept = y), colour = "grey45", linewidth = 0.4) +
  geom_text(data = real, aes(x = 0.02, y = y + 0.035, label = paste("observed in real data:", label)), inherit.aes = FALSE, hjust = 0, size = 2.6, colour = "grey30") +
  geom_errorbar(data = C[, .(rho_simulated, n_rep, observed_q25, observed_q75, rep_lab = paste(n_rep, "vs", n_rep, "samples"))],
                aes(x = rho_simulated, ymin = observed_q25, ymax = observed_q75), inherit.aes = FALSE, width = 0.03, colour = "#2a78d6", alpha = 0.35, linewidth = 0.4) +
  geom_point(size = 2.2, position = position_dodge(width = 0.06)) + facet_wrap(~ rep_lab) +
  scale_colour_manual(values = c("#2a78d6", "#eb6834")) + scale_x_continuous(breaks = c(0, 0.5, 0.9)) + coord_cartesian(ylim = c(-0.5, 1)) +
  labs(x = expression("simulated correlation of biological sample effects, " * rho[bio]), y = expression("correlation estimated from the observed values, " * hat(rho)[obs]),
       title = "Simulated vs observed within-sample correlation", subtitle = "three simulated datasets per point, 20 % missing PTM values; bars: interquartile range over sites") +
  theme_paper(8) + theme(legend.position = "bottom")
ggsave("figures/FigS_rho_observed.pdf", pS15, width = 170, height = 100, units = "mm"); ggsave("figures/FigS_rho_observed.png", pS15, width = 170, height = 100, units = "mm", dpi = 200)
cat("Fig. S15 and tables written\n")
