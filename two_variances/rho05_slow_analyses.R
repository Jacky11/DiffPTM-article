# MSstatsPTM and prophosqua correct-first at rho_bio = 0.5 in the structure with variances that
# differ from site to site, on the 20 datasets per sample size of run_fdr_levels.R (seeds 1-20), instead of 3 and 10.
# Usage, from the folder that holds benchmark/results: Rscript rho05_slow_analyses.R <out.tsv>
suppressPackageStartupMessages(library(data.table))
f <- c(list.files("benchmark/results/fdr_levels_msstatsptm", "rho05", full.names = TRUE),
       list.files("benchmark/results/fdr_levels_correct_first", "rho05", full.names = TRUE))
half <- function(v) if (length(v) > 1) 1.96 * sd(v) / sqrt(length(v)) else NA_real_
D <- rbindlist(lapply(f, function(p) { z <- readRDS(p); s <- as.data.table(z$sites); g <- z$setting
  s[, { cl <- !is.na(adj_pvalue) & adj_pvalue < 0.05; .(n_rep = g$n_rep, rho = g$rho, seed = g$seed, calls = sum(cl),
        fdp = if (sum(cl)) sum(cl & positive == 0) / sum(cl) else 0, sensitivity = sum(cl & positive == 1) / sum(positive == 1)) }, by = method] }))
S <- D[, .(datasets = .N, sensitivity = mean(sensitivity), sens_ci = half(sensitivity), mean_fdp = mean(fdp), fdp_ci = half(fdp), calls = mean(calls)), by = .(n_rep, rho, method)]
fwrite(S, commandArgs(TRUE)[1], sep = "\t"); print(S)
