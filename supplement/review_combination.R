# Combining the strategies' calls: intersection, union and majority of the three strategies, evaluated
# against the truth on the simulated datasets of inst/benchmark/run_combination.R, on the spike-in
# (heavy sites) and, without truth, on the two biological datasets (numbers of sites called).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
source("scripts/theme.R"); options(width = 220)
out <- "results/review"; dir.create(out, showWarnings = FALSE)
bench <- file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "combination")
files <- list.files(bench, pattern = "\\.rds$", full.names = TRUE)

rules <- function(calls) {   # calls: data.table feature_id x method (TRUE/FALSE/NA -> FALSE)
  w <- dcast(calls, feature_id ~ method, value.var = "called", fill = FALSE)
  m <- c("limma", "msqrob2ptm", "msstatsptm")
  for (k in m) if (!k %in% names(w)) w[[k]] <- FALSE
  w[, `:=`(intersection_3 = limma & msqrob2ptm & msstatsptm,
           union_3 = limma | msqrob2ptm | msstatsptm,
           majority_3 = (limma + msqrob2ptm + msstatsptm) >= 2,
           paired_2_intersection = limma & msqrob2ptm,
           paired_2_union = limma | msqrob2ptm,
           single_and_msstats = limma & msstatsptm)]
  w
}

# The single-model member of the rules is DiffPTM's default, the per-site paired single model (key "limma" below);
# the consensus model is kept as "limma_consensus". In the simulations, the per-site and consensus (complete pairs)
# results of these 30 datasets (identical to the main grid's) come from inst/benchmark/run_review4_sims.R (part "grid").
swap_default <- function(z) {
  g <- file.path(file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "review4/grid"), paste0("grid_", z$meta$id, ".rds"))
  res <- as.data.table(z$res)
  if (!file.exists(g)) stop("missing grid results for ", z$meta$id)
  s <- as.data.table(readRDS(g)$sites)
  res <- res[!method %in% c("limma_fixed")]
  res[method == "limma", method := "limma_allobs"]
  rbind(res, s[method == "per_site"][, method := "limma"][, intersect(names(res), names(s)), with = FALSE],
        s[method == "consensus_complete"][, method := "limma_consensus"][, intersect(names(res), names(s)), with = FALSE], fill = TRUE)
}
ev <- rbindlist(lapply(files, function(f) {
  z <- readRDS(f); res <- swap_default(z); truth <- as.data.table(z$truth)
  tr <- truth[analysis == "ptm_DPU", .(feature_id, positive)]
  res[, called := !is.na(adj_pvalue) & adj_pvalue < 0.05]
  w <- rules(res[, .(feature_id, method, called)])
  w <- merge(tr, w, by = "feature_id", all.x = TRUE)
  for (j in setdiff(names(w), c("feature_id", "positive"))) set(w, which(is.na(w[[j]])), j, FALSE)
  tested <- dcast(res[, .(tested = !is.na(pvalue)), by = .(feature_id, method)], feature_id ~ method, value.var = "tested", fill = FALSE)
  common <- tested[limma & msqrob2ptm & msstatsptm, feature_id]
  rb <- rbindlist(lapply(setdiff(names(w), c("feature_id", "positive")), function(r) {
    c1 <- w[[r]]; pos <- w$positive == 1
    cc <- w$feature_id %in% common
    data.table(rule = r, n_called = sum(c1), TP = sum(c1 & pos), FP = sum(c1 & !pos), FN = sum(!c1 & pos),
               fdp = if (sum(c1)) sum(c1 & !pos) / sum(c1) else NA_real_, sensitivity = sum(c1 & pos) / sum(pos),
               n_called_common = sum(c1 & cc), fdp_common = if (sum(c1 & cc)) sum(c1 & cc & !pos) / sum(c1 & cc) else NA_real_,
               sensitivity_common = sum(c1 & cc & pos) / sum(pos & cc), n_common = length(common))
  }))
  # same number of calls from the single model alone (top-ranked sites): does the combination rank better?
  lp <- res[method == "limma" & !is.na(pvalue)][order(pvalue)]
  matched <- rbindlist(lapply(c("intersection_3", "majority_3", "paired_2_intersection", "single_and_msstats"), function(r) {
    n <- sum(w[[r]]); top <- lp$feature_id[seq_len(n)]; pos <- tr[feature_id %in% top, sum(positive == 1)]
    data.table(rule = r, n_calls_matched = n, fdp_limma_same_n = if (n) 1 - pos / n else NA_real_, sensitivity_limma_same_n = pos / sum(tr$positive == 1))
  }))
  rb <- merge(rb, matched, by = "rule", all.x = TRUE)
  cbind(z$meta, rb)
}))
fwrite(ev, file.path(out, "combination_per_dataset.tsv"), sep = "\t")
lab <- c(limma = "Per-site paired single model (default)", limma_consensus = "Consensus single model", limma_allobs = "Consensus single model, all observations", limma_unpaired = "Single model (unpaired)", msqrob2ptm = "msqrob2PTM (harmonised)", msstatsptm = "MSstatsPTM (harmonised)",
         intersection_3 = "Intersection of the three", majority_3 = "Majority (2 of 3)", union_3 = "Union of the three",
         paired_2_intersection = "Intersection single model ∩ msqrob2PTM", paired_2_union = "Union single model ∪ msqrob2PTM", single_and_msstats = "Intersection single model ∩ MSstatsPTM")
summ <- ev[, .(n_datasets = .N, sensitivity = mean(sensitivity), fdp = mean(fdp, na.rm = TRUE), fdp_q90 = quantile(fdp, 0.9, na.rm = TRUE),
               calls = mean(n_called), fp = mean(FP), sensitivity_common = mean(sensitivity_common), fdp_common = mean(fdp_common, na.rm = TRUE)),
           by = .(rule, n_rep, rho)][order(n_rep, rho, match(rule, names(lab)))]
fwrite(summ, file.path(out, "combination_summary.tsv"), sep = "\t")
cat("\n== simulation: mean over 5 datasets per setting ==\n")
print(summ[, .(rule, n_rep, rho, sens = round(sensitivity, 3), fdp = round(fdp, 3), calls = round(calls), fp = round(fp, 1), sens_common = round(sensitivity_common, 3), fdp_common = round(fdp_common, 3))])
cat("\n== combination vs single model at the same number of calls (mean over datasets) ==\n")
print(ev[!is.na(fdp_limma_same_n), .(fdp_rule = round(mean(fdp, na.rm = TRUE), 3), fdp_limma_same_n = round(mean(fdp_limma_same_n, na.rm = TRUE), 3), sens_rule = round(mean(sensitivity), 3), sens_limma_same_n = round(mean(sensitivity_limma_same_n), 3), calls = round(mean(n_called))), by = .(rule, n_rep, rho)][order(rule, n_rep, rho)])
cat("\n== averaged over the grid ==\n")
print(ev[, .(sens = round(mean(sensitivity), 3), fdp = round(mean(fdp, na.rm = TRUE), 3), fp = round(mean(FP), 1), calls = round(mean(n_called))), by = rule][order(match(rule, names(lab)))])
# Does the intersection ever beat the most conservative single strategy on both axes? Compare per dataset
cmp <- dcast(ev, id + n_rep + rho ~ rule, value.var = c("fdp", "sensitivity", "FP"))
cat("\nintersection_3 vs msstatsptm per dataset: FP fewer in", cmp[, sum(FP_intersection_3 < FP_msstatsptm)], "of", nrow(cmp), "; sensitivity higher in", cmp[, sum(sensitivity_intersection_3 > sensitivity_msstatsptm)], "\n")
cat("majority_3 vs limma: FP fewer in", cmp[, sum(FP_majority_3 < FP_limma)], "; sensitivity lower in", cmp[, sum(sensitivity_majority_3 < sensitivity_limma)], "; mean FDP", cmp[, round(mean(fdp_majority_3, na.rm = TRUE), 3)], "vs", cmp[, round(mean(fdp_limma, na.rm = TRUE), 3)], "\n")
cat("union_3 vs limma: FP more in", cmp[, sum(FP_union_3 > FP_limma)], "; mean FDP", cmp[, round(mean(fdp_union_3, na.rm = TRUE), 3)], "\n")

# nestedness of the call sets: fraction of MSstatsPTM calls also called by the single model, etc.
nest <- rbindlist(lapply(files, function(f) {
  z <- readRDS(f); res <- swap_default(z); res[, called := !is.na(adj_pvalue) & adj_pvalue < 0.05]   # limma = per-site model (default)
  w <- dcast(res[, .(feature_id, method, called)], feature_id ~ method, value.var = "called", fill = FALSE)
  cbind(z$meta, data.table(msstats_in_limma = w[msstatsptm == TRUE, mean(limma)], msqrob_in_limma = w[msqrob2ptm == TRUE, mean(limma)],
                           limma_in_msqrob = w[limma == TRUE, mean(msqrob2ptm)], jaccard_limma_msqrob = w[, sum(limma & msqrob2ptm) / sum(limma | msqrob2ptm)]))
}))
cat("\n== nestedness (mean over datasets) ==\n"); print(nest[, lapply(.SD, function(v) round(mean(v), 3)), .SDcols = msstats_in_limma:jaccard_limma_msqrob, by = .(n_rep, rho)])

# ---- spike-in (heavy sites truth; light sites: background rate) ----
sp <- readRDS("results/spikein_results_limma_published.rds")
res_sp <- as.data.table(sp$res)[analysis == "ptm_DPU"]
res_sp[method == "limma", method := "limma_consensus"]; res_sp[method == "limma_fixed", method := "limma"]   # default = per-site paired
# all strategies were re-run on the spike-in with the current package (scripts/review_spikein_rerun.R):
# the rds carries limma, limma_fixed, limma_unpaired, msqrob2ptm, msstatsptm (harmonised), the published model and no_correction
cat("\nspike-in methods available:", paste(unique(res_sp$method), collapse = ", "), "\n")
if (all(c("limma", "msqrob2ptm", "msstatsptm") %in% res_sp$method)) {
  tr <- as.data.table(sp$truth)[analysis == "ptm_DPU" & contrast != "mix1_vs_mix4"]
  res_sp[, called := !is.na(adj_pvalue) & adj_pvalue < 0.05]
  spk <- rbindlist(lapply(unique(tr$contrast), function(ct) {
    w <- rules(res_sp[contrast == ct, .(feature_id, method, called)])
    w <- merge(tr[contrast == ct, .(feature_id, positive)], w, by = "feature_id", all.x = TRUE)
    for (j in setdiff(names(w), c("feature_id", "positive"))) set(w, which(is.na(w[[j]])), j, FALSE)
    # rates on the sites tested by all three strategies in this contrast (common universe), heavy and light alike
    tested3 <- res_sp[contrast == ct & method %in% c("limma", "msqrob2ptm", "msstatsptm") & !is.na(pvalue), .N, by = feature_id][N == 3, feature_id]
    w <- w[feature_id %in% tested3]
    heavy <- grepl("heavy", w$feature_id)
    rbindlist(lapply(setdiff(names(w), c("feature_id", "positive")), function(r) data.table(contrast = ct, rule = r,
      heavy_called = sum(w[[r]] & heavy), heavy_total = sum(heavy), light_called = sum(w[[r]] & !heavy), light_total = sum(!heavy))))
  }))
  spk_s <- spk[, .(heavy_tested = sum(heavy_total), light_tested = sum(light_total), sensitivity = sum(heavy_called) / sum(heavy_total), background_rate = sum(light_called) / sum(light_total)), by = rule]
  fwrite(spk_s, file.path(out, "combination_spikein.tsv"), sep = "\t"); cat("\n== spike-in ==\n"); print(spk_s[order(match(rule, names(lab)))])
}

# ---- biological datasets: numbers of sites called per rule ----
real <- rbindlist(lapply(c(Atg16l1 = "results/real/atg16l1_results.rds"), function(f) {
  z <- readRDS(f); res <- as.data.table(z$res)[analysis == "ptm_DPU"]
  res[method == "limma", method := "limma_consensus"]
  fx <- fread(file.path(out, paste0(tolower(sub("^.*/(\\w+)_results.rds$", "\\1", f)), "_limma_fixed.tsv")))[analysis == "ptm_DPU"][, method := "limma"]
  res <- rbind(res, fx[, intersect(names(res), names(fx)), with = FALSE], fill = TRUE)
  res[, called := !is.na(adj_pvalue) & adj_pvalue < 0.05]
  rbindlist(lapply(unique(res$contrast), function(ct) {
    w <- rules(res[contrast == ct, .(feature_id, method, called)])
    data.table(contrast = ct, rule = setdiff(names(w), "feature_id"), n_called = sapply(setdiff(names(w), "feature_id"), function(r) sum(w[[r]])))
  }))
}), idcol = "dataset")
fwrite(real, file.path(out, "combination_real.tsv"), sep = "\t")
cat("\n== biological datasets ==\n"); print(dcast(real, dataset + contrast ~ rule, value.var = "n_called"))

# ---- figure ----
pd <- ev[rule %in% c("limma", "msqrob2ptm", "msstatsptm", "intersection_3", "majority_3", "union_3")]
cols <- setNames(c("#0b3d7a", "#1baf7a", "#eb6834", "#4d4d4d", "#8c8c8c", "#c9c9c9"), lab[c("limma", "msqrob2ptm", "msstatsptm", "intersection_3", "majority_3", "union_3")])
pd[, rule := factor(lab[rule], levels = names(cols))]; pd[, rep_lab := paste0(n_rep, " vs ", n_rep, " samples")]
pA <- ggplot(pd, aes(factor(rho), sensitivity, fill = rule)) + geom_boxplot(outlier.size = 0.5, linewidth = 0.3) + facet_wrap(~ rep_lab) +
  scale_fill_manual(values = cols) + labs(x = expression("simulated correlation " * rho[bio]), y = "Sensitivity at 5 % FDR") + theme_paper()
pB <- ggplot(pd, aes(factor(rho), fdp, fill = rule)) + geom_hline(yintercept = 0.05, linetype = 3) + geom_boxplot(outlier.size = 0.5, linewidth = 0.3) + facet_wrap(~ rep_lab) +
  scale_fill_manual(values = cols) + labs(x = expression("simulated correlation " * rho[bio]), y = "False discovery proportion per dataset") + theme_paper()
g <- (pA / pB) + patchwork::plot_layout(guides = "collect") + patchwork::plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
ggsave("figures/FigS_combination.pdf", g, width = 8, height = 7); ggsave("figures/FigS_combination.png", g, width = 8, height = 7, dpi = 200, bg = "white")

wb <- createWorkbook()
addWorksheet(wb, "README"); writeData(wb, "README", data.frame(c("Combining the calls of the three strategies (usage, nominal 5 % FDR): intersection, union, majority (2 of 3) and pairwise rules.",
  "per_dataset: simulated datasets (3 and 5 samples, 20 % missing, MCAR 0.5, rho 0/0.5/0.9, 5 seeds): calls, TP, FP, FN, FDP and sensitivity per rule; *_common: restricted to the sites tested by all three strategies.",
  "summary: means per setting. nestedness: fraction of one strategy's calls also called by another. spikein: heavy-site sensitivity and light-site call rate per rule. real: sites called per rule on the biological datasets.")))
for (nm in c("per_dataset", "summary")) { addWorksheet(wb, nm); writeData(wb, nm, if (nm == "per_dataset") ev else summ) }
addWorksheet(wb, "nestedness"); writeData(wb, "nestedness", nest)
if (exists("spk_s")) { addWorksheet(wb, "spikein"); writeData(wb, "spikein", spk_s) }
addWorksheet(wb, "real"); writeData(wb, "real", real)
saveWorkbook(wb, "source_data/Table_S9_combination.xlsx", overwrite = TRUE)
