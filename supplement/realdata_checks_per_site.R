# Checks on the real datasets with the per-site paired model (default).
#   (a) Atg16l1: normalisation diagnostic and usage calls with the other centring (centring_sensitivity());
#   (b) Atg16l1: calls resting on fewer than three complete pairs in a group; proteins carrying the calls and
#       proteins significant in the protein-level screening test (Simes, Benjamini-Hochberg over proteins);
#   (c) Atg16l1: design (channels per group and mixture), replication of the sites across the two mixtures, and
#       distribution of the number of sites per quantified protein.
# Usage: Rscript scripts/realdata_checks_per_site.R <DiffPTM package folder> <PTM_example folder>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); pkg <- args[1]; d <- args[2]
# the data are built exactly as in scripts/real_atg16l1.R (lines up to the filter)
src <- readLines("scripts/real_atg16l1.R"); stop_at <- grep("^x <- filter_min_observed\\(x, min_n = 2\\)", src)
eval(parse(text = src[grep("^suppressMessages\\(devtools::load_all", src):stop_at]))
out <- "results/joint_missing_checks"; dir.create(out, showWarnings = FALSE)
dg <- suppressWarnings(normalisation_diagnostics(x, ctr <- data.frame(name = c("KO_vs_WT_Uninfect", "KO_vs_WT_Early", "KO_vs_WT_Late", "Late_vs_Uninfect_WT"),
                  group1 = c("KO_Uninfect", "KO_Early", "KO_Late", "WT_Late"), group2 = c("WT_Uninfect", "WT_Early", "WT_Late", "WT_Uninfect"), stringsAsFactors = FALSE)))
cat("case", dg$case, "\n", dg$message, "\n"); fwrite(dg$table, file.path(out, "atg16l1_normalisation_diagnostics.tsv"), sep = "\t")
x <- match_ptm_to_protein(normalise(x, method = "global_median"), "id")
old <- readRDS("results/real/atg16l1_results.rds")$x
cat("same processed data as the main analysis:", isTRUE(all.equal(x$ptm$intensity, old$ptm$intensity)), isTRUE(all.equal(x$ptm$protein_intensity, old$ptm$protein_intensity)), "\n")
cs <- suppressWarnings(centring_sensitivity(x, ctr, pi0_method = "bh"))
print(cs$summary); fwrite(cs$summary, file.path(out, "atg16l1_centring_sensitivity.tsv"), sep = "\t")
# the same on the sites replicated across mixtures (primary result), adjustment recomputed over them
res <- suppressWarnings(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh"))
us <- usage_summary(x, res, ctr); st <- as.data.table(us$sites)
fx <- fread("results/checks/atg16l1_limma_fixed.tsv")[analysis == "ptm_DPU" & !is.na(adj_pvalue)]
cat("per-site calls identical to the main analysis:", identical(sort(st[significant == TRUE, paste(feature_id, contrast)]), sort(fx[adj_pvalue < 0.05, paste(feature_id, contrast)])), "\n")
print(us$counts); fwrite(us$counts, file.path(out, "atg16l1_usage_counts.tsv"), sep = "\t")
cst <- merge(as.data.table(cs$sites), st[, .(feature_id, contrast, single_mixture, few_pairs)], by = c("feature_id", "contrast"))
r <- merge(cst, as.data.table(res)[analysis == "ptm_DPU", .(feature_id, contrast, pvalue)], by = c("feature_id", "contrast"))
rep_tab <- cst[, .(tested = .N, significant = sum(significant), significant_other = sum(significant_other), significant_both = sum(robust_to_centring)), by = .(contrast, single_mixture)]
print(rep_tab); fwrite(rep_tab, file.path(out, "atg16l1_centring_by_replication.tsv"), sep = "\t")
# protein level, sites replicated across mixtures only
pr <- as.data.table(us$proteins)
simes <- function(p) { p <- sort(p); min(length(p) * p / seq_along(p)) }
stp <- merge(st[single_mixture == FALSE], as.data.table(res)[analysis == "ptm_DPU", .(feature_id, contrast, pvalue)], by = c("feature_id", "contrast"))
stp[, adj_rep := p.adjust(pvalue, "BH"), by = contrast]
pp <- stp[, .(n_sites = .N, n_sig = sum(adj_rep < 0.05), simes = simes(pvalue)), by = .(contrast, matched_protein)]; pp[, padj := p.adjust(simes, "BH"), by = contrast]
prot_tab <- rbind(pr[, .(universe = "all tested sites", proteins_tested = .N, proteins_with_significant_site = sum(n_sites_significant > 0), proteins_significant_screening = sum(protein_adj_pvalue < 0.05),
                         in_both = sum(n_sites_significant > 0 & protein_adj_pvalue < 0.05)), by = contrast],
                  pp[, .(universe = "sites replicated across mixtures, adjustment recomputed", proteins_tested = .N, proteins_with_significant_site = sum(n_sig > 0), proteins_significant_screening = sum(padj < 0.05),
                         in_both = sum(n_sig > 0 & padj < 0.05)), by = contrast])
print(prot_tab); fwrite(cbind(dataset = "Atg16l1", prot_tab), file.path(out, "atg16l1_protein_level.tsv"), sep = "\t")
# (c) design and replication of the sites
ann <- as.data.table(x$annotation$ptm); des <- dcast(ann, condition ~ paste0("mixture_", mixture), value.var = "sample", fun.aggregate = length); print(des)
fwrite(ann[, .(sample, condition, mixture)], file.path(out, "atg16l1_design.tsv"), sep = "\t")
S <- x$ptm$intensity; m1 <- rowSums(!is.na(S[, ann$mixture == "1"])) > 0; m2 <- rowSums(!is.na(S[, ann$mixture == "2"])) > 0
has_prot <- x$ptm$meta$n_matched_protein > 0
cat_tab <- data.table(category = c("quantified in both mixtures", "quantified in mixture 1 only", "quantified in mixture 2 only"),
                      sites = c(sum(m1 & m2), sum(m1 & !m2), sum(!m1 & m2)), with_quantified_protein = c(sum(m1 & m2 & has_prot), sum(m1 & !m2 & has_prot), sum(!m1 & m2 & has_prot)))
print(cat_tab); fwrite(cat_tab, file.path(out, "atg16l1_site_replication.tsv"), sep = "\t")
# distribution of the number of matched sites per quantified protein (used by scripts/joint_missing_checks.R, part protein)
mp <- x$ptm$meta$matched_protein; mp <- mp[!is.na(mp) & nzchar(mp)]
cnt <- table(factor(mp, levels = x$protein$meta$feature_id))
fwrite(data.table(sites_per_protein = as.integer(cnt))[, .(proteins = .N), by = sites_per_protein][order(sites_per_protein)], file.path(out, "atg16l1_sites_per_protein.tsv"), sep = "\t")
