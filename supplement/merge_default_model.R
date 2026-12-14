# The default single model is now the consensus model fitted on complete site-protein pairs.
# Its usage results on the 540 datasets of the main grid (and those of the per-site paired model) come from
# inst/benchmark/run_additional_sims.R (part "grid"), which regenerates the datasets exactly. This script puts
# them into the main simulation tables: usage rows of the previous all-observation fit become "limma_allobs",
# the complete-pairs fit becomes "limma", the per-site paired model "limma_fixed". Abundance rows and the
# imputation arms are unchanged (after imputation every site-protein pair is complete, so the two fits coincide).
suppressPackageStartupMessages(library(data.table))
g <- file.path(Sys.getenv("DIFFPTM_BENCH", "benchmark/results"), "additional"); bk <- "results/sim2/before_default_change"; dir.create(bk, showWarnings = FALSE)
map <- c(consensus_complete = "limma", per_site = "limma_fixed")
for (nm in c("metrics", "by_class", "fdp_curve")) {
  f <- file.path("results/sim2", paste0("sim2_", nm, ".tsv"))
  if (!file.exists(file.path(bk, basename(f)))) file.copy(f, file.path(bk, basename(f)))
  main <- fread(file.path(bk, basename(f)))
  main[method == "limma" & analysis == "ptm_DPU" & imputation == "none", method := "limma_allobs"]
  new <- fread(file.path(g, paste0("additional_grid_", nm, ".tsv")))[method %in% names(map) & analysis == "ptm_DPU"]
  new[, `:=`(id = sub("^grid_", "", id), method = map[method], imputation = "none")][, scenario := NULL]
  out <- rbind(main, new[, intersect(names(main), names(new)), with = FALSE], fill = TRUE)
  fwrite(out, f, sep = "\t"); cat(nm, ":", nrow(main), "+", nrow(new), "rows\n")
}
f <- "results/sim2/sim2_runtime.tsv"
if (!file.exists(file.path(bk, basename(f)))) file.copy(f, file.path(bk, basename(f)))
rt <- fread(file.path(bk, basename(f)))
nr <- fread(file.path(g, "additional_grid_runtime.tsv"))[arm %in% names(map)]
nr[, `:=`(id = sub("^grid_", "", id), arm = paste(c(consensus_complete = "limma_complete_dpu", per_site = "limma_fixed")[arm], "none"))]
fwrite(rbind(rt, nr[, names(rt), with = FALSE]), f, sep = "\t")
# check that the regenerated datasets are those of the grid: the per-site paired model must equal the factorial's
fx <- fread("results/checks/factorial_metrics.tsv")[method == "paired_fixed_moderated" & analysis == "ptm_DPU" & fdr == 0.05]
gx <- fread(file.path(g, "additional_grid_metrics.tsv"))[method == "per_site" & analysis == "ptm_DPU" & fdr == 0.05][, id := sub("^grid_", "", id)]
ck <- merge(fx[, .(id, a = n_called, sa = sensitivity)], gx[, .(id, b = n_called, sb = sensitivity)], by = "id")
cat("regeneration check on", nrow(ck), "datasets: identical calls in", sum(ck$a == ck$b), ", max |sensitivity difference|", max(abs(ck$sa - ck$sb)), "\n")
