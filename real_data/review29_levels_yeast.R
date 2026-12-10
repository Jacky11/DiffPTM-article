# Review 29: the yeast hold-out and null comparisons of scripts/yeast_holdout.R (same splits), with the calls counted at
# several nominal FDR levels (1, 2, 5, 10 and 20 %). Arms: per-site, consensus and unpaired model on complete pairs.
# Usage: Rscript scripts/yeast_holdout.R <DiffPTM package> <library> [cores] [arms, comma-separated] [tag of the output]
# (the single-model forms and msqrob2PTM on all splits, tag "main"; the slower analyses can be run under another tag)
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
which_arms <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else c("per_site", "consensus", "unpaired_complete_pairs")
tag <- if (length(args) > 4) args[5] else "levels"; levels_fdr <- c(0.01, 0.02, 0.05, 0.10, 0.20); hd <- paste0("holdout_", tag)
out <- "results/yeast"; dir.create(file.path(out, hd), recursive = TRUE, showWarnings = FALSE)
set.seed(20261202)
jobs <- rbind(do.call(rbind, lapply(c("ProAla", "ArgSer", "ProSer"), function(m) do.call(rbind, lapply(1:20, function(i)
  data.frame(kind = "holdout", strain = m, split = i, a = paste(sort(sample(6, 3)), collapse = ""), b = paste(sort(sample(6, 3)), collapse = "")))))),
  do.call(rbind, lapply(c("Ctrl", "ProAla", "ArgSer", "ProSer"), function(m) { cb <- combn(6, 3); cb <- cb[, cb[1, ] == 1, drop = FALSE]
    data.frame(kind = "null", strain = m, split = seq_len(ncol(cb)), a = apply(cb, 2, paste, collapse = ""), b = "") })))
jobs$id <- sprintf("%s_%s_%02d", jobs$kind, jobs$strain, jobs$split)
if (length(args) > 5) jobs <- jobs[grepl(args[6], jobs$id), ]          # optional: only the jobs whose name matches
one <- function(j) {
  f <- file.path(out, hd, paste0(j$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  sub <- function(samples, cond = NULL) { ann <- ann0[match(samples, ann0$sample), ]; if (!is.null(cond)) ann$condition <- cond
    xs <- x0; xs$protein$intensity <- x0$protein$intensity[, samples, drop = FALSE]; xs$ptm$intensity <- x0$ptm$intensity[, samples, drop = FALSE]
    xs$annotation <- list(protein = ann, ptm = ann); xs$log <- character(0)
    q(xs |> filter_min_observed(min_n = 2) |> normalise() |> match_ptm_to_protein("id")) }
  rep_of <- function(s) sprintf("%02d", as.integer(strsplit(s, "")[[1]]))
  if (j$kind == "holdout") {
    ta <- rep_of(j$a); tb <- rep_of(j$b); all6 <- sprintf("%02d", 1:6)
    xt <- sub(c(paste0("Ctrl_", ta), paste0(j$strain, "_", tb)))
    xh <- sub(c(paste0("Ctrl_", setdiff(all6, ta)), paste0(j$strain, "_", setdiff(all6, tb))))
    est_h <- usage_estimate(xh, j$strain, "Ctrl"); g1 <- j$strain
  } else {
    ta <- rep_of(j$a); tb <- setdiff(sprintf("%02d", 1:6), ta)
    xt <- sub(c(paste0(j$strain, "_", ta), paste0(j$strain, "_", tb)), cond = rep(c("B", "A"), each = 3)); est_h <- NULL; g1 <- "B"
  }
  ctr <- make_contrasts(xt, "vs_reference", reference = if (j$kind == "holdout") "Ctrl" else "A")
  arms <- yeast_arms(xt, ctr, which_arms)
  res <- data.table::rbindlist(lapply(names(arms), function(a) { r <- run_arm(arms[[a]]); if (is.null(r)) return(NULL); r <- r[!is.na(pvalue)]
    if (!"adj_pvalue" %in% names(r) || all(is.na(r$adj_pvalue))) r[, adj_pvalue := stats::p.adjust(pvalue, "BH")]
    data.table::rbindlist(lapply(levels_fdr, function(al) { cl <- r[adj_pvalue < al]
      o <- data.table::data.table(method = a, level = al, tested = nrow(r), calls = nrow(cl), p_below_001 = mean(r$pvalue < 0.001))
      if (!is.null(est_h)) { h <- est_h[cl$feature_id]; ok <- !is.na(h) & cl$log2FC != 0
        o <- cbind(o, evaluable = sum(ok), concordant = sum(sign(h[ok]) == sign(cl$log2FC[ok]))) }
      o }), fill = TRUE) }), fill = TRUE)
  res <- cbind(data.table::as.data.table(j), res); saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source("scripts/prophosqua_functions.R"); source("scripts/yeast_functions.R")
  ann0 <<- read_annotation("data_yeast/annotation.tsv")
  x0 <<- new_ptm_experiment(import_protein("data_yeast/protein.tsv", "Generic"), import_ptm("data_yeast/ptm.tsv", "Generic"), annotation = list(protein = ann0, ptm = ann0)); NULL }, pkg, lib)
parallel::clusterExport(cl, c("out", "which_arms", "hd", "levels_fdr"), envir = environment())
parallel::clusterEvalQ(cl, { for (f in c("prolfqua_dea", "prophosqua_test_diff", "prolfqua_long", "prolfqua_lfqdata", "prolfqua_contrasts", "prophosqua_cf_fit", "prolfqua_impute_proteins", "prophosqua_cf", "yeast_arms", "run_arm", "usage_estimate")) assign(f, get(f), globalenv()); NULL })
R <- data.table::rbindlist(parallel::parLapplyLB(cl, split(jobs, seq_len(nrow(jobs))), one, chunk.size = 1), fill = TRUE); parallel::stopCluster(cl)
data.table::fwrite(R, file.path(out, paste0("yeast_per_split_", tag, ".tsv")), sep = "\t"); cat("done\n")
