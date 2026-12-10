# Review 29: the rat comparisons of scripts/motrpac_models.R (kinds "six" and "null", same test sets and seeds), with the
# calls counted at several nominal FDR levels (1, 2, 5, 10 and 20 %), to compare the analyses at the same observed rate of
# unexpected calls and of confirmed calls. Arms: per-site, consensus and unpaired model on complete pairs.
# Usage: Rscript scripts/motrpac_models.R <DiffPTM package> <library> [cores] [arms] [tag] [regular expression on job names]
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
which_arms <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else c("per_site", "consensus", "unpaired_complete_pairs")
tag <- if (length(args) > 4) args[5] else "levels"; levels_fdr <- c(0.01, 0.02, 0.05, 0.10, 0.20); out <- file.path("results/motrpac", paste0("models_", tag)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
sets <- basename(list.dirs("data_motrpac", recursive = FALSE)); sets <- sets[file.exists(file.path("data_motrpac", sets, "ptm.tsv"))]; grp <- c("SED", "1W", "2W", "4W", "8W")
set.seed(20261203)
jobs <- do.call(rbind, lapply(sets, function(s) rbind(
  data.frame(dataset = s, kind = "six", group = grp, draw = 1L, seed = NA_integer_),
  data.frame(dataset = s, kind = "three", group = rep(grp, each = 2), draw = rep(1:2, 5), seed = sample.int(1e6, 10)),
  data.frame(dataset = s, kind = "null", group = rep(grp, 2), draw = rep(1:2, each = 5), seed = sample.int(1e6, 10)))))   # null: draw 1 = females, draw 2 = males
jobs$id <- sprintf("%s_%s_%s_%d", jobs$dataset, jobs$kind, jobs$group, jobs$draw)
jobs <- jobs[jobs$kind %in% c("six", "null"), ]
if (length(args) > 5) jobs <- jobs[grepl(args[6], jobs$id), ]
one <- function(j) {
  f <- file.path(out, paste0(j$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  x0 <- readRDS(file.path("results/motrpac/experiments", paste0(j$dataset, ".rds"))); ann0 <- x0$annotation$ptm
  sex <- substr(ann0$condition, 1, 1); tr <- sub("^._", "", ann0$condition)
  sub <- function(samples, cond) { ann <- ann0[match(samples, ann0$sample), ]; ann$condition <- cond
    xs <- x0; xs$protein$intensity <- x0$protein$intensity[, samples, drop = FALSE]; xs$ptm$intensity <- x0$ptm$intensity[, samples, drop = FALSE]; xs$ptm$protein_intensity <- NULL
    xs$annotation <- list(protein = ann, ptm = ann); xs$log <- character(0)
    q(xs |> filter_min_observed(min_n = 2) |> match_ptm_to_protein("id")) }
  pick <- function(v, n) if (length(v) <= n) v else sort(sample(v, n))
  if (!is.na(j$seed)) set.seed(j$seed)
  est_h <- NULL
  if (j$kind %in% c("six", "three")) {
    fs <- ann0$sample[sex == "F" & tr == j$group]; ms <- ann0$sample[sex == "M" & tr == j$group]
    if (j$kind == "three") { fs <- pick(fs, 3); ms <- pick(ms, 3) }
    xt <- sub(c(fs, ms), rep(c("F", "M"), c(length(fs), length(ms)))); ctr <- make_contrasts(xt, "vs_reference", reference = "M")
    D <- x0$ptm$intensity - x0$ptm$protein_intensity[, colnames(x0$ptm$intensity), drop = FALSE]
    dd <- sapply(setdiff(grp, j$group), function(g) { a <- D[, sex == "F" & tr == g, drop = FALSE]; b <- D[, sex == "M" & tr == g, drop = FALSE]
      e <- rowMeans(a, na.rm = TRUE) - rowMeans(b, na.rm = TRUE); e[rowSums(!is.na(a)) < 2 | rowSums(!is.na(b)) < 2] <- NA; e })
    est_h <- rowMeans(dd, na.rm = TRUE); est_h[rowSums(!is.na(dd)) < 2] <- NA; names(est_h) <- rownames(D)
  } else {
    s <- ann0$sample[sex == c("F", "M")[j$draw] & tr == j$group]; if (length(s) < 6) return(NULL)      # only cells with six animals: 3 vs 3
    a <- sort(sample(s, floor(length(s) / 2))); b <- setdiff(s, a)
    xt <- sub(c(a, b), rep(c("B", "A"), c(length(a), length(b)))); ctr <- make_contrasts(xt, "vs_reference", reference = "A")
  }
  dg <- q(dpu_diagnostics(xt)); pa <- pairing_advice(xt, dg)
  arms <- yeast_arms(xt, ctr, which_arms)
  res <- data.table::rbindlist(lapply(names(arms), function(a) { r <- run_arm(arms[[a]]); if (is.null(r)) return(NULL); r <- r[!is.na(pvalue)]
    if (!"adj_pvalue" %in% names(r) || all(is.na(r$adj_pvalue))) r[, adj_pvalue := stats::p.adjust(pvalue, "BH")]
    data.table::rbindlist(lapply(levels_fdr, function(al) { cl <- r[adj_pvalue < al]
      o <- data.table::data.table(method = a, level = al, tested = nrow(r), calls = nrow(cl), p_below_001 = mean(r$pvalue < 0.001))
      if (!is.null(est_h)) { h <- est_h[cl$feature_id]; ok <- !is.na(h) & cl$log2FC != 0
        o <- cbind(o, evaluable = sum(ok), concordant = sum(sign(h[ok]) == sign(cl$log2FC[ok]))) }
      o }), fill = TRUE) }), fill = TRUE)
  res <- cbind(data.table::as.data.table(j), n_group1 = sum(xt$annotation$ptm$condition %in% c("F", "B")), n_samples = ncol(xt$ptm$intensity),
               r_test = pa$effective_correlation, threshold_test = pa$pairing_threshold, d0_test = pa$prior_df_per_site, pairs_per_group = pa$replicates_per_group, advice = pa$pairing, res)
  saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source("scripts/prophosqua_functions.R"); source("scripts/yeast_functions.R"); NULL }, pkg, lib)
parallel::clusterExport(cl, c("out", "which_arms", "grp", "levels_fdr"), envir = environment())
parallel::clusterEvalQ(cl, { for (f in c("prolfqua_dea", "prophosqua_test_diff", "prolfqua_long", "prolfqua_lfqdata", "prolfqua_contrasts", "prophosqua_cf_fit", "prolfqua_impute_proteins", "prophosqua_cf", "yeast_arms", "run_arm", "usage_estimate")) assign(f, get(f), globalenv()); NULL })
R <- data.table::rbindlist(parallel::parLapplyLB(cl, split(jobs, seq_len(nrow(jobs))), one, chunk.size = 1), fill = TRUE); parallel::stopCluster(cl)
data.table::fwrite(R, file.path("results/motrpac", paste0("motrpac_models_per_test_", tag, ".tsv")), sep = "\t"); cat("done\n")
