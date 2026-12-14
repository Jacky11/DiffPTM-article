# Pooled FDP (false calls over all calls of the datasets of a setting), a complement to the mean of the per-dataset
# FDP: main grid (3 vs 3, 20 % missing values) and realistic variance structures (3 and 5 samples).
# Output: results/pairing_permutation/pooled_fdp.tsv (Table S8, sheet pooled_fdp).
suppressPackageStartupMessages(library(data.table)); b <- Sys.getenv("DIFFPTM_BENCH", "benchmark/results")
m <- fread("results/sim2/sim2_metrics.tsv")[analysis == "ptm_DPU" & fdr == 0.05 & imputation == "none" & n_rep == 3 & rate == 0.2 &
     method %in% c("limma", "limma_fixed", "limma_unpaired", "msqrob2ptm", "msstatsptm")]
m[is.na(observed_fdr), observed_fdr := 0]
A <- m[, .(part = "main grid, 3 vs 3, 20 % missing", datasets = .N, mean_fdp = mean(observed_fdr), pooled_fdp = sum(FP) / max(sum(n_called), 1)), by = .(setting = paste0("rho_bio=", rho), method)]
rv <- rbind(fread(file.path(b, "additional", "additional_hetero_metrics.tsv")), fread(file.path(b, "additional", "additional_variance_metrics.tsv")), fill = TRUE)[analysis == "ptm_DPU" & fdr == 0.05 & n_rep %in% c(3, 5)]
rv[is.na(observed_fdr), observed_fdr := 0]
B <- rv[, .(part = "realistic variance structures, 3 and 5 samples", datasets = .N, mean_fdp = mean(observed_fdr), pooled_fdp = sum(FP) / max(sum(n_called), 1)), by = .(setting = scenario, method)]
R <- rbind(A, B)[, `:=`(mean_fdp = round(mean_fdp, 3), pooled_fdp = round(pooled_fdp, 3))][]
fwrite(R, "results/pairing_permutation/pooled_fdp.tsv", sep = "\t"); print(R)
