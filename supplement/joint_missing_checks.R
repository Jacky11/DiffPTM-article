# Three checks on simulated data.
#   part "joint"   : missing values shared by a site and its protein (joint detection). In each sample, a protein and all
#                    its sites are lost together, at random (15 % of the protein x sample cells) or with a probability that
#                    decreases with the abundance of the protein in the sample (same average rate), on top of the
#                    missing values of the main grid.
#   part "protein" : sites allocated to proteins as in the Atg16l1 data (numbers of sites per protein drawn from the
#                    observed distribution, results/joint_missing_checks/atg16l1_sites_per_protein.tsv), next to the uniform
#                    allocation, with the classes of the sites drawn independently or shared by all the sites of a protein
#                    (true changes concentrated on a subset of proteins); site-level FDP of the per-site model, the consensus model and msqrob2PTM, and
#                    protein-level FDP of (i) the list of proteins with at least one significant site and (ii) the
#                    protein-level screening test of usage_summary() (Simes combination, Benjamini-Hochberg over proteins).
# rho_bio = 0.5, 20 % missing PTM values, half at random; three and five samples per condition; 20 datasets per entry.
# Usage: Rscript scripts/joint_missing_checks.R <joint|protein> [package folder]
args <- commandArgs(TRUE); part <- args[1]; pkg <- if (length(args) > 1) args[2] else Sys.getenv("DIFFPTM_PKG", "../DiffPTM")
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
dir.create("results/joint_missing_checks", showWarnings = FALSE)
forms <- function(x, ctr, unpaired = FALSE) c(list(`per-site model` = q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")),
                                `consensus model` = q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random")),
                                msqrob2PTM = q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU"))),
                           if (unpaired) list(`unpaired model` = q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", pair_by_sample = FALSE))))
site_metrics <- function(r, x) {
  tr <- as.data.table(truth_table(x))[analysis == "ptm_DPU"]; ev <- evaluate_against_truth(r, truth_table(x), fdr = 0.05); ev <- ev[ev$analysis == "ptm_DPU", ]
  m <- merge(tr, as.data.table(r)[analysis == "ptm_DPU", .(feature_id, log2FC, adj_pvalue)], by = "feature_id", all.x = TRUE)
  pos <- m[positive == TRUE]; tested <- !is.na(pos$adj_pvalue)
  data.table(n_called = ev$n_called, fdp = ifelse(is.na(ev$observed_fdr), 0, ev$observed_fdr), sensitivity = ev$sensitivity,
             true_changes_tested = mean(tested), sensitivity_among_tested = mean(pos$adj_pvalue[tested] < 0.05),
             bias = m[!is.na(log2FC), mean(log2FC - true_log2fc)])
}

if (part == "joint") {
  joint_loss <- function(sim, mode, rate = 0.15, seed = 1) {
    if (mode == "baseline") return(sim)
    set.seed(10000 + seed)
    P <- sim$protein_features; Q <- sim$ptm_features
    prot <- sim$protein_map$protein[match(rownames(P), sim$protein_map$feature)]; ids <- unique(prot)
    V <- rowsum(replace(P, is.na(P), 0), prot)[ids, , drop = FALSE] / pmax(rowsum(1 * !is.na(P), prot)[ids, , drop = FALSE], 1)   # mean observed peptide intensity
    V[rowsum(1 * !is.na(P), prot)[ids, , drop = FALSE] == 0] <- NA
    pr <- if (mode == "joint_random") matrix(rate, nrow(V), ncol(V)) else
      apply(V, 2, function(v) { qv <- rank(v, na.last = "keep") / sum(!is.na(v)); pmin(1, 2 * rate * (1 - qv)) })       # low abundance in the sample: lost more often
    pr[is.na(pr)] <- 0
    lost <- matrix(stats::runif(length(pr)) < pr, nrow(pr), dimnames = list(ids, colnames(P)))
    P[lost[prot, , drop = FALSE]] <- NA
    sp <- sim$ptm_map$protein[match(rownames(Q), sim$ptm_map$feature)]
    Q[lost[sp, , drop = FALSE]] <- NA
    sim$protein_features <- P; sim$ptm_features <- Q; sim
  }
  one <- function(mode, n_rep, seed) {
    sim <- joint_loss(q(simulate_ptm_features(n_rep = n_rep, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed)), mode, seed = seed)
    x0 <- sim_to_experiment(sim)
    x <- match_ptm_to_protein(filter_min_observed(x0, min_n = 2), "id"); ctr <- make_contrasts(x)
    S <- x$ptm$intensity; Pm <- x$ptm$protein_intensity
    fit <- forms(x, ctr, unpaired = TRUE)
    rbindlist(lapply(names(fit), function(nm) cbind(data.table(scenario = mode, n_rep = n_rep, seed = seed, form = nm,
      ptm_missing = mean(is.na(S)), site_without_protein = mean(!is.na(S) & is.na(Pm)) / mean(!is.na(S))), site_metrics(fit[[nm]], x))))
  }
  g <- CJ(mode = c("baseline", "joint_random", "joint_intensity"), n_rep = c(3, 5), seed = 1:20)
  R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$mode[i], g$n_rep[i], g$seed[i]), mc.cores = 2))
  fwrite(R, "results/joint_missing_checks/joint_missingness_per_dataset.tsv", sep = "\t")
  S <- R[, .(datasets = .N, ptm_missing = round(mean(ptm_missing), 3), site_without_protein = round(mean(site_without_protein), 3),
             mean_fdp = round(mean(fdp), 3), fdp_ci = round(1.96 * sd(fdp) / sqrt(.N), 3), sensitivity = round(mean(sensitivity), 3),
             true_changes_tested = round(mean(true_changes_tested), 3), sensitivity_among_tested = round(mean(sensitivity_among_tested), 3),
             bias = round(mean(bias), 3)), by = .(scenario, n_rep, form)]
  fwrite(S, "results/joint_missing_checks/joint_missingness_summary.tsv", sep = "\t"); print(S)
}

if (part == "protein") {
  emp <- fread("results/joint_missing_checks/atg16l1_sites_per_protein.tsv"); pool <- rep(emp$sites_per_protein, emp$proteins)
  one <- function(alloc, n_rep, seed) {
    if (alloc != "uniform allocation") { set.seed(20000 + seed); cnt <- sample(pool, 2000, replace = TRUE)
      sim <- q(simulate_ptm_features(n_rep = n_rep, n_sites = sum(cnt), rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed, site_clustering = cnt,
                                     class_by_protein = alloc == "Atg16l1 allocation, changes concentrated"))
    } else sim <- q(simulate_ptm_features(n_rep = n_rep, rho = 0.5, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = seed))
    per <- table(sim$truth$protein)
    x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id"); ctr <- make_contrasts(x)
    tr <- as.data.table(truth_table(x))[analysis == "ptm_DPU"]
    fit <- forms(x, ctr)
    rbindlist(lapply(names(fit), function(nm) {
      us <- usage_summary(x, fit[[nm]], ctr); st <- as.data.table(us$sites); st[, positive := tr$positive[match(feature_id, tr$feature_id)]]
      pt <- merge(as.data.table(us$proteins), st[, .(true_protein = any(positive == 1)), by = matched_protein], by = "matched_protein")
      naive <- pt[n_sites_significant > 0]; scr <- pt[protein_adj_pvalue < 0.05]
      cbind(data.table(allocation = alloc, n_rep = n_rep, seed = seed, form = nm, n_sites = nrow(sim$truth), mean_sites = mean(per), median_sites = as.numeric(median(per)), max_sites = max(per)),
            site_metrics(fit[[nm]], x)[, .(n_called, fdp, sensitivity)],
            data.table(proteins_tested = nrow(pt), true_proteins = sum(pt$true_protein),
                       naive_called = nrow(naive), naive_fdp = if (nrow(naive)) mean(!naive$true_protein) else 0, naive_sensitivity = sum(naive$true_protein) / sum(pt$true_protein),
                       simes_called = nrow(scr), simes_fdp = if (nrow(scr)) mean(!scr$true_protein) else 0, simes_sensitivity = sum(scr$true_protein) / sum(pt$true_protein)))
    }))
  }
  g <- CJ(alloc = c("uniform allocation", "Atg16l1 allocation", "Atg16l1 allocation, changes concentrated"), n_rep = c(3, 5), seed = 1:20)
  R <- rbindlist(parallel::mclapply(seq_len(nrow(g)), function(i) one(g$alloc[i], g$n_rep[i], g$seed[i]), mc.cores = 2))
  fwrite(R, "results/joint_missing_checks/protein_level_per_dataset.tsv", sep = "\t")
  ci <- function(v) round(1.96 * sd(v) / sqrt(length(v)), 3)
  S <- R[, .(datasets = .N, sites = round(mean(n_sites)), median_sites_per_protein = median(median_sites), mean_sites_per_protein = round(mean(mean_sites), 1), max_sites = max(max_sites),
             site_fdp = round(mean(fdp), 3), site_fdp_ci = ci(fdp), site_sensitivity = round(mean(sensitivity), 3),
             naive_protein_fdp = round(mean(naive_fdp), 3), naive_protein_fdp_ci = ci(naive_fdp), naive_protein_sensitivity = round(mean(naive_sensitivity), 3),
             simes_protein_fdp = round(mean(simes_fdp), 3), simes_protein_fdp_ci = ci(simes_fdp), simes_protein_sensitivity = round(mean(simes_sensitivity), 3)),
         by = .(allocation, n_rep, form)]
  fwrite(S, "results/joint_missing_checks/protein_level_summary.tsv", sep = "\t"); print(S)
}
