# Does the effective correlation depend on the normalisation? Median and quartiles of the per-site estimates,
# share below 0, median Pearson correlation and median variance ratio, under several normalisations.
#   yeast  : raw DIA-NN tables (data_yeast), each assay centred by global medians (default), by per-condition medians, or not at all
#   rat    : the normalised tables of MoTrPAC (as analysed), and the same with a further global median centring of each assay
#   Atg16l1: global median centring (as analysed) and per-condition median centring, on the 8,261 common sites
# Also the Atg16l1 flow of sites (matched, quantified in both mixtures, common set) and the residual degrees of freedom of the
# per-site estimates. Output: results/spread_small_changes/r_normalisation.tsv, atg16l1_flow.tsv
.libPaths(c(Sys.getenv("DIFFPTM_LIB", "environment/lib"), .libPaths())); suppressPackageStartupMessages(library(data.table))
for (f in list.files(file.path(Sys.getenv("DIFFPTM_PKG", "../DiffPTM"), "R"), full.names = TRUE)) source(f)
q <- function(e) suppressWarnings(suppressMessages(e))
summ <- function(x, label, method, min_df, keep = NULL) { s <- as.data.table(site_protein_correlation(x)); if (!is.null(keep)) s <- s[feature_id %in% keep]; s <- s[residual_df >= min_df]
  data.table(dataset = label, normalisation = method, min_df = min_df, sites = nrow(s), median_r = median(s$effective_correlation), q25_r = quantile(s$effective_correlation, 0.25),
             q75_r = quantile(s$effective_correlation, 0.75), below_0 = mean(s$effective_correlation < 0), median_rho = median(s$correlation), median_k = median(s$var_ratio)) }
R <- list()
ann0 <- read_annotation("data_yeast/annotation.tsv")
x0 <- q(new_ptm_experiment(import_protein("data_yeast/protein.tsv", "Generic"), import_ptm("data_yeast/ptm.tsv", "Generic"), annotation = list(protein = ann0, ptm = ann0)))
for (m in c("global_median", "median", "none")) R[[length(R) + 1]] <- summ(q(x0 |> filter_min_observed(min_n = 2) |> normalise(method = m) |> match_ptm_to_protein("id")), "yeast", m, 12)
for (s in sub("[.]rds$", "", list.files("results/motrpac/experiments", pattern = "[.]rds$"))) { x <- readRDS(file.path("results/motrpac/experiments", paste0(s, ".rds")))
  R[[length(R) + 1]] <- summ(x, s, "MoTrPAC (as analysed)", 20)
  R[[length(R) + 1]] <- summ(q(match_ptm_to_protein(normalise(x, method = "global_median"), "id")), s, "MoTrPAC + global median", 20) }
inp <- readRDS(Sys.getenv("DIFFPTM_ATG16L1_INPUT", "data/inputs_atg16l1_experiment.rds")); x <- inp$x; common <- unique(inp$common$feature_id)
R[[length(R) + 1]] <- summ(x, "Atg16l1", "global_median (as analysed)", 2, common)
R[[length(R) + 1]] <- summ(q(match_ptm_to_protein(normalise(x, method = "median"), "id")), "Atg16l1", "median", 2, common)
R <- rbindlist(R); dir.create("results/spread_small_changes", showWarnings = FALSE); fwrite(R, "results/spread_small_changes/r_normalisation.tsv", sep = "\t")
options(width = 220); print(R[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
# Atg16l1 flow
S <- x$ptm$intensity; P <- x$ptm$protein_intensity; mix <- x$annotation$ptm$mixture; matched <- rowSums(!is.na(P)) > 0
both <- rowSums(!is.na(S[, mix == 1]) & !is.na(P[, mix == 1])) > 0 & rowSums(!is.na(S[, mix == 2]) & !is.na(P[, mix == 2])) > 0
sp <- as.data.table(site_protein_correlation(x))[feature_id %in% common]
cm <- as.data.table(inp$common)
F <- data.table(step = c("sites", "matched to a quantified protein", "site and protein observed together in both mixtures", "common set (all contrasts)"),
                n = c(nrow(S), sum(matched), sum(matched & both), length(common)))
print(F); print(cm[, .N, by = contrast]); print(summary(sp$residual_df)); print(table(sp$residual_df))
fwrite(F, "results/spread_small_changes/atg16l1_flow.tsv", sep = "\t")
