# Run time and memory of the default analysis at DIA scale. Simulated experiments with
# 60,000 and 120,000 sites on 20,000 proteins, 10 samples per condition (two conditions), 20 % missing values; the
# default processing (filter, global median centring, matching) and the per-site paired usage model with the
# abundance analyses, one thread. Peak memory: maximum resident set size of the R process (Linux).
# Usage: Rscript scripts/runtime_scaling.R <DiffPTM package>
args <- commandArgs(TRUE); suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(args[1], quiet = TRUE))
data.table::setDTthreads(1); q <- function(e) suppressWarnings(suppressMessages(e))
rss <- function() { s <- readLines("/proc/self/status"); as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^VmHWM", s, value = TRUE))) / 1024^2 }
R <- rbindlist(lapply(c(60000, 120000), function(ns) {
  sim <- q(simulate_ptm_features(n_proteins = 20000, n_sites = ns, n_rep = 10, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = 18))
  x <- sim_to_experiment(sim); ctr <- make_contrasts(x)
  t0 <- Sys.time()
  x <- filter_min_observed(x, min_n = 2); x <- q(normalise(x, method = "global_median")); x <- q(match_ptm_to_protein(x, "id"))
  t1 <- Sys.time(); r <- q(method_limma(x, ctr, pi0_method = "bh")); t2 <- Sys.time()
  data.table(sites = ns, proteins = 20000, samples = 20, processing_s = as.numeric(difftime(t1, t0, units = "secs")),
             statistics_s = as.numeric(difftime(t2, t1, units = "secs")), usage_tests = sum(r$analysis == "ptm_DPU" & !is.na(r$pvalue)),
             peak_memory_GB = rss())
}))
dir.create("results/prophosqua_msstats_tmt", showWarnings = FALSE); fwrite(R, "results/prophosqua_msstats_tmt/scaling.tsv", sep = "\t"); print(R)
cat(R.version.string, "|", Sys.info()[["sysname"]], "|", parallel::detectCores(), "cores |",
    round(as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE))) / 1024^2, 1), "GB RAM\n",
    file = "results/prophosqua_msstats_tmt/scaling_machine.txt")
