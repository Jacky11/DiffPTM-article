# Review 15: how many Atg16l1 usage calls of the per-site model (default) remain under the three requirements that a
# usage call can be checked against: replication across the two TMT mixtures, the choice of centring (global vs
# per-condition), and the unit protein coefficient (beta = 0.8 and 1.2). On the sites replicated across mixtures, the
# Benjamini-Hochberg adjustment is recomputed over these sites for every variant.
# Usage: Rscript scripts/review15_robust_calls.R <DiffPTM package folder> <PTM_example folder>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); pkg <- args[1]; d <- args[2]
src <- readLines("scripts/real_atg16l1.R"); stop_at <- grep("^x <- filter_min_observed\\(x, min_n = 2\\)", src)
eval(parse(text = src[grep("^suppressMessages\\(devtools::load_all", src):stop_at]))
ctr <- data.frame(name = c("KO_vs_WT_Uninfect", "KO_vs_WT_Early", "KO_vs_WT_Late", "Late_vs_Uninfect_WT"),
                  group1 = c("KO_Uninfect", "KO_Early", "KO_Late", "WT_Late"), group2 = c("WT_Uninfect", "WT_Early", "WT_Late", "WT_Uninfect"), stringsAsFactors = FALSE)
xg <- match_ptm_to_protein(normalise(x, method = "global_median"), "id")
xc <- match_ptm_to_protein(normalise(x, method = "median"), "id")
q <- function(e) suppressWarnings(suppressMessages(e))
fit <- function(z, b = 1) { z$ptm$protein_intensity <- b * z$ptm$protein_intensity
  r <- as.data.table(q(method_limma(z, ctr, analyses = "ptm_DPU", pi0_method = "bh")))[analysis == "ptm_DPU" & !is.na(pvalue)]
  r[, .(feature_id, contrast, pvalue)] }
v <- list(global = fit(xg), per_condition = fit(xc), beta_0.8 = fit(xg, 0.8), beta_1.2 = fit(xg, 1.2))
us <- as.data.table(usage_summary(xg, as.data.frame(cbind(v$global, analysis = "ptm_DPU", method = "limma", log2FC = 0, adj_pvalue = p.adjust(v$global$pvalue))), ctr)$sites)
rep_sites <- us[single_mixture == FALSE, .(feature_id, contrast)]
called <- lapply(v, function(r) { r <- merge(r, rep_sites, by = c("feature_id", "contrast")); r[, adj := p.adjust(pvalue, "BH"), by = contrast]; r[adj < 0.05, paste(feature_id, contrast)] })
tab <- rbindlist(lapply(ctr$name, function(k) { s <- function(nm) grep(paste0(" ", k, "$"), called[[nm]], value = TRUE)
  g <- s("global"); pc <- s("per_condition"); b8 <- s("beta_0.8"); b12 <- s("beta_1.2")
  data.table(contrast = k, replicated_sites_tested = sum(rep_sites$contrast == k), calls = length(g),
             robust_to_centring = length(intersect(g, pc)), robust_to_beta = length(Reduce(intersect, list(g, b8, b12))),
             robust_to_both = length(Reduce(intersect, list(g, pc, b8, b12)))) }))
tab[, fraction_robust_to_both := round(robust_to_both / calls, 2)]
print(tab); fwrite(tab, "results/review15/atg16l1_robust_calls.tsv", sep = "\t")
