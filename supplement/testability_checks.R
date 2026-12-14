# (A) testability separated from sensitivity, and the adaptive FDR option; (B) pairing permutation
# of the Atg16l1 data with the primary definition of the observed correlation.
# (A) Main-grid setting (20 % missing PTM values, half at random), rho_bio 0 and 0.5, 3 and 5 samples, 20 datasets.
#     For each analysis: mean FDP, overall sensitivity (untested true changes missed), fraction of true changes
#     tested, sensitivity among tested true changes. For the per-site model, also the adaptive Benjamini-Hochberg
#     procedure with the pi0 estimator of Pounds and Cheng, pi0 = min(1, 2 mean(p)), adjusted p = pi0 x BH
#     (the "pounds" option of cp4p, offered by the interface).
args <- commandArgs(TRUE); pkg <- if (length(args)) args[1] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM")
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
score <- function(r, tr, form, adj = r$adj_pvalue) {
  m <- merge(tr, data.table(feature_id = r$feature_id, adj = adj), by = "feature_id", all.x = TRUE)
  called <- !is.na(m$adj) & m$adj < 0.05; pos <- m$positive; tested <- !is.na(m$adj)
  data.table(form = form, n_called = sum(called), fdp = if (sum(called)) sum(called & !pos) / sum(called) else 0,
             sensitivity = sum(called & pos) / sum(pos), true_changes_tested = sum(tested & pos) / sum(pos),
             sensitivity_among_tested = sum(called & pos) / sum(tested & pos))
}
one <- function(rho, n_rep, seed) {
  sim <- q(simulate_ptm_features(n_rep = n_rep, rho = rho, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed))
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id"); ctr <- make_contrasts(x)
  tr <- as.data.table(truth_table(x))[analysis == "ptm_DPU", .(feature_id, positive)]
  f <- q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh"))
  pi0 <- min(1, 2 * mean(f$pvalue, na.rm = TRUE))
  out <- list(score(f, tr, "per-site model"),
              cbind(score(f, tr, "per-site model, adaptive BH (Pounds)", adj = pi0 * f$adj_pvalue), pi0 = pi0),
              score(q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random")), tr, "consensus model"),
              score(q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none")), tr, "unpaired model"),
              tryCatch(score(q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")), tr, "msqrob2PTM"), error = function(e) NULL))
  cbind(rho_bio = rho, n_rep = n_rep, seed = seed, rbindlist(out, fill = TRUE))
}
dir.create("results/testability_checks", showWarnings = FALSE)
g <- CJ(rho = c(0, 0.5), n_rep = c(3, 5), seed = 1:20)
R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$rho[i], g$n_rep[i], g$seed[i]), mc.cores = 2), fill = TRUE)
fwrite(R, "results/testability_checks/testability_per_dataset.tsv", sep = "\t")
S <- R[, .(datasets = .N, calls = round(mean(n_called)), mean_fdp = round(mean(fdp), 3), fdp_ci = round(1.96 * sd(fdp) / sqrt(.N), 3),
           true_changes_tested = round(mean(true_changes_tested), 3), sensitivity_among_tested = round(mean(sensitivity_among_tested), 3),
           sensitivity = round(mean(sensitivity), 3), pi0 = round(mean(pi0), 3)), by = .(form, rho_bio, n_rep)]
fwrite(S, "results/testability_checks/testability_summary.tsv", sep = "\t"); print(S)

# (B) pairing permutation, Atg16l1: correlation of the residuals (condition + mixture) on complete pairs
x <- readRDS("results/real/atg16l1_partial.rds")$x; S0 <- x$ptm$intensity; P0 <- x$ptm$protein_intensity
cn <- colnames(S0); cond <- sub("_[0-9]+$", "", cn); mix <- ifelse(as.integer(sub(".*_", "", cn)) <= 2, 1, 2)
D <- model.matrix(~ 0 + factor(cond) + factor(mix))
res <- function(M, Dm) t(apply(M, 1, function(v) { o <- !is.na(v); r <- rep(NA_real_, length(v))
  if (sum(o) < 3) return(r); qq <- qr(Dm[o, , drop = FALSE]); if (sum(o) <= qq$rank) return(r); r[o] <- qr.resid(qq, v[o]); r }))
med_cor <- function(perm) { S <- S0; P <- P0[, perm]; ok <- !is.na(S) & !is.na(P); k <- rowSums(ok) >= 10
  S <- S[k, ]; P <- P[k, ]; S[!ok[k, ]] <- NA; P[!ok[k, ]] <- NA
  a <- res(S, D); b <- res(P, D[perm, , drop = FALSE])      # the protein keeps the design of its own channel
  r <- rowSums(a * b, na.rm = TRUE) / sqrt(rowSums(a^2, na.rm = TRUE) * rowSums(b^2, na.rm = TRUE)); c(median(r[is.finite(r)]), sum(k)) }
derange <- function(i) { if (length(i) < 2) return(i); repeat { j <- sample(i); if (all(j != i)) return(j) } }
obs <- med_cor(seq_along(cn)); set.seed(1)
perms <- lapply(1:200, function(b) { p <- seq_along(cn); for (gg in unique(cond)) { i <- which(cond == gg); p[i] <- derange(i) }; p })
pm <- do.call(rbind, parallel::mclapply(perms, med_cor, mc.cores = 2))
out <- data.table(pairing = c("used (same channel)", "permuted within condition (200)"), sites = c(obs[2], round(mean(pm[, 2]))),
                  median_correlation = round(c(obs[1], mean(pm[, 1])), 3), min = round(c(NA, min(pm[, 1])), 3), max = round(c(NA, max(pm[, 1])), 3))
fwrite(out, "results/testability_checks/atg16l1_pairing_permutation.tsv", sep = "\t"); print(out)
