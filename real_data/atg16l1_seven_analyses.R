# Atg16l1 phosphoproteome (two TMT mixtures): the seven analyses of the article on the same processed data.
# Input: an .rds with the processed DiffPTM experiment `x`, the contrasts `ctr` and the common set `common` (sites quantified in
# both mixtures and tested by every analysis, one row per site and contrast).
# Output (results/atg16l1): one .rds per analysis with its usage results for every site, then atg16l1_seven_analyses.tsv.gz
# (the common sites of the contrast KO_vs_WT_Late, BH adjusted over these sites) and atg16l1_calls.tsv.
# The TMT mixture enters every analysis: component-specific mixture terms in the single models (DiffPTM), a fixed mixture effect
# in msqrob2PTM and in both prophosqua analyses, the mixture term of the MSstatsTMT model in MSstatsPTM.
# Usage: Rscript atg16l1_seven_analyses.R <DiffPTM source folder> <library> <input .rds> [analyses, comma separated]
a <- commandArgs(TRUE); pkg <- a[1]; lib <- a[2]; input <- a[3]
ALL <- c("per_site", "consensus", "unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first", "msqrob2PTM", "prophosqua_correct_first")
which <- if (length(a) >= 4 && nzchar(a[4])) strsplit(a[4], ",")[[1]] else ALL
.libPaths(c(lib, .libPaths())); suppressPackageStartupMessages({ library(data.table); library(limma) })
for (f in list.files(file.path(pkg, "R"), full.names = TRUE)) source(f)
source("scripts/prophosqua_functions.R"); source("scripts/yeast_functions.R")
inp <- readRDS(input); x <- inp$x; ctr <- inp$ctr; common <- as.data.table(inp$common)
out <- "results/atg16l1"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
arms <- yeast_arms(x, ctr, ALL)
q <- function(e) suppressWarnings(suppressMessages(e))
mix <- x$annotation$ptm$mixture; mixP <- x$annotation$protein$mixture
arms$prophosqua_model_first <- function() q(prophosqua_test_diff(q(prolfqua_dea(x$ptm$intensity, groups_of(x, "ptm"), ctr, mix)),
  q(prolfqua_dea(x$protein$intensity, groups_of(x, "protein"), ctr, mixP)), stats::setNames(x$ptm$meta$matched_protein, x$ptm$meta$feature_id), "moderated"))
# MSstatsPTM (TMT model of MSstatsTMT) fits every site and every protein separately, so it is run on blocks of 4,000 sites, each
# with the proteins they map to, to limit memory, as in the original analysis of these data.
arms$MSstatsPTM <- function() { n <- nrow(x$ptm$intensity); parts <- split(seq_len(n), ceiling(seq_len(n) / 4000))
  rbindlist(lapply(seq_along(parts), function(k) { xi <- x; xi$ptm <- subset_assay(x$ptm, parts[[k]])
    used <- unique(unlist(strsplit(xi$ptm$meta$matched_protein[nzchar(xi$ptm$meta$matched_protein)], ";", fixed = TRUE)))
    xi$protein <- subset_assay(x$protein, x$protein$meta$feature_id %in% used)
    r <- as.data.table(q(method_msstatsptm(xi, ctr, analyses = "ptm_DPU", data_type = "TMT"))); rm(xi); invisible(gc()); message("MSstatsPTM block ", k, "/", length(parts)); r })) }
for (m in which) {
  f <- file.path(out, paste0(m, ".rds")); if (file.exists(f)) next
  t0 <- Sys.time(); r <- run_arm(arms[[m]]); if (is.null(r)) next
  saveRDS(r, f); cat(m, nrow(r), "rows,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
have <- ALL[file.exists(file.path(out, paste0(ALL, ".rds")))]
R <- rbindlist(lapply(have, function(m) { r <- as.data.table(readRDS(file.path(out, paste0(m, ".rds"))))
  if (!"contrast" %in% names(r)) setnames(r, intersect(c("comparison", "label"), names(r))[1], "contrast")
  pick <- function(n) { n <- intersect(n, names(r)); if (length(n)) r[[n[1]]] else NA_real_ }
  data.table(analysis = m, feature_id = pick(c("feature_id", "site")), contrast = r$contrast, log2FC = pick(c("log2FC", "diff_diff")),
             se = pick(c("se", "SE", "SE_I")), df = pick(c("df", "df_total", "df_I", "DF")), pvalue = pick(c("pvalue", "p.value", "pval")))
}))
late <- merge(R[contrast == "KO_vs_WT_Late"], common[contrast == "KO_vs_WT_Late", .(feature_id)], by = "feature_id")
late <- late[is.finite(pvalue)]
late[, adj_pvalue := p.adjust(pvalue, "BH"), by = analysis]
fwrite(late, file.path(out, "atg16l1_seven_analyses.tsv.gz"), sep = "\t")
est <- usage_estimate(x, "KO_Late", "WT_Late")
S <- late[, .(sites = .N, calls_5pct = sum(adj_pvalue < 0.05), largest_p_called = max(c(pvalue[adj_pvalue < 0.05], 0)), median_se = median(se, na.rm = TRUE),
              q25_se = quantile(se, 0.25, na.rm = TRUE), q75_se = quantile(se, 0.75, na.rm = TRUE), median_df = median(df, na.rm = TRUE),
              q25_df = quantile(df, 0.25, na.rm = TRUE), q75_df = quantile(df, 0.75, na.rm = TRUE)), by = analysis]
fwrite(S, file.path(out, "atg16l1_calls.tsv"), sep = "\t"); print(S)
# Values of one compensated site for Figure 1C (Suco T849, late infection): site, protein and usage in each channel.
sid <- "Q8C341_T849"; j <- x$annotation$ptm$condition %in% c("KO_Late", "WT_Late")
fwrite(data.table(sample = colnames(x$ptm$intensity)[j], condition = x$annotation$ptm$condition[j], mixture = x$annotation$ptm$mixture[j],
                  site = x$ptm$intensity[sid, j], protein = x$ptm$protein_intensity[sid, j]), file.path(out, "atg16l1_suco_t849.tsv"), sep = "\t")
# Sites whose site and protein were quantified in every channel of the two groups compared (Eq. 3 applies to them).
cp <- rownames(x$ptm$intensity)[rowSums(is.na(x$ptm$intensity[, j]) | is.na(x$ptm$protein_intensity[, j])) == 0]
fwrite(data.table(feature_id = intersect(cp, unique(late$feature_id))), file.path(out, "atg16l1_complete_pairs_late.tsv"), sep = "\t")
