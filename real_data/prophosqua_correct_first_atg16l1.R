# The correct-first analysis of prophosqua 0.3.0 on the Atg16l1 data (two variants; see
# scripts/prophosqua_correct_first_functions.R), with the mixture term of the two-mixture design.
# Calls at 5 % FDR on the common universe of the article (sites replicated across both mixtures and tested by every
# analysis of the article, per contrast; adjustment recomputed over them), next to those of the other forms (results/calibration_factor/atg16l1_current_releases.tsv),
# and on the sites that the analysis itself tests, by type of fit (observed values, or refit at the limit of detection).
# Usage: Rscript scripts/prophosqua_correct_first_atg16l1.R <DiffPTM package> <library with prolfqua> [official]
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; official <- length(args) > 2 && args[3] == "official"
.libPaths(c(lib, .libPaths())); suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
source("scripts/prophosqua_correct_first_functions.R"); q <- function(e) suppressWarnings(suppressMessages(e)); out <- "results/prophosqua_correct_first"; dir.create(out, showWarnings = FALSE)
z <- readRDS("results/real/atg16l1_results.rds"); x <- z$x; ctr <- z$ctr
cu <- fread("results/real/atg16l1_all_results.tsv")[analysis == "ptm_DPU" & !is.na(pvalue)]
tested <- cu[, .(n = uniqueN(method)), by = .(feature_id, contrast)]; common <- tested[n == uniqueN(cu$method), .(feature_id, contrast)]
common <- merge(common, fread("results/checks/replicated_sites.tsv"), by = c("feature_id", "contrast"))   # replicated across both mixtures (scripts/common_universe.R)
res <- list(); own <- list(); cmn <- list()
for (v in c("observed", "imputed")) { f <- file.path(out, paste0("atg16l1_cf_", v, ".rds"))
  r <- if (file.exists(f)) readRDS(f) else { t0 <- Sys.time(); r <- as.data.table(q(prophosqua_cf(x, ctr, v, official))); cat(v, format(Sys.time() - t0), "\n"); saveRDS(r, f); r }
  nm <- paste0("prophosqua correct-first, ", v, " protein values")
  own[[v]] <- r[!is.na(adj_pvalue), .(form = nm, sites = .N, calls = sum(adj_pvalue < 0.05)), by = .(contrast, fit = ifelse(estimate_type == "observed", "observed values", "refit at the limit of detection"))]
  d <- merge(r[!is.na(pvalue), .(feature_id, contrast, pvalue, estimate_type)], common, by = c("feature_id", "contrast")); d[, adj := p.adjust(pvalue, "BH"), by = contrast]
  cmn[[v]] <- d[, .(form = nm, sites = .N, calls = sum(adj < 0.05), sites_refit_at_lod = sum(estimate_type != "observed")), by = contrast] }
C <- rbindlist(cmn); O <- rbindlist(own)
ref <- fread("results/calibration_factor/atg16l1_current_releases.tsv"); C <- rbind(C, ref, fill = TRUE)
fwrite(C, file.path(out, "atg16l1_cf_common_universe.tsv"), sep = "\t"); fwrite(O, file.path(out, "atg16l1_cf_own_sites.tsv"), sep = "\t")
print(dcast(C, form ~ contrast, value.var = "calls")); print(dcast(O, form + fit ~ contrast, value.var = "calls")); print(dcast(O, form + fit ~ contrast, value.var = "sites"))
