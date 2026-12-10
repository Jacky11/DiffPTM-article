# Review 17 (twelfth external review, point 1): a simulation built from the real Atg16l1 data ("plasmode").
# The noise is the real noise: for the 16 channels of the four infected conditions (four channels each, two per TMT
# mixture), the condition mean of every site and protein is removed, so that the residuals keep the real site and
# protein variances, their ratio and its spread over sites, the within-sample site-protein correlation, the real
# missing values (including sites quantified in one mixture), the mixture effects and the dependence between sites of
# a protein or of a pathway. Each dataset draws two of the four conditions and splits each of them between the two groups
# (one channel of each mixture per group; 8 channels, 4 per group), and
# plants known changes in group 1: 10 % of the proteins change by +/-U(0.5, 2) log2 units (their sites follow them one
# to one) and 10 % of the sites change in usage by +/-U(0.5, 2). Truth for usage: the sites with a planted usage change.
# Block: source condition x mixture (see below). 20 datasets; per-site, consensus and unpaired single models and msqrob2PTM; mean FDP and sensitivity over all tested
# sites and over the sites replicated across the two mixtures (adjustment recomputed).
# Usage: Rscript scripts/review17_plasmode.R <DiffPTM package> [cores]
args <- commandArgs(TRUE); pkg <- args[1]; cores <- if (length(args) > 1) as.integer(args[2]) else 2
suppressPackageStartupMessages(library(data.table)); suppressMessages(devtools::load_all(pkg, quiet = TRUE))
q <- function(e) suppressWarnings(suppressMessages(e))
out <- "results/review17"; dir.create(file.path(out, "rds"), recursive = TRUE, showWarnings = FALSE)
x0 <- readRDS("results/real/atg16l1_results.rds")$x
an <- x0$annotation$ptm
inf <- an$sample[an$condition %in% c("WT_Early", "KO_Early", "WT_Late", "KO_Late")]
resid <- function(M, ann) {                                    # remove the condition mean, keep the grand mean of the row
  M <- M[, inf, drop = FALSE]; cond <- ann$condition[match(inf, ann$sample)]
  gm <- rowMeans(M, na.rm = TRUE)
  for (g in unique(cond)) { j <- cond == g; M[, j] <- M[, j] - rowMeans(M[, j, drop = FALSE], na.rm = TRUE) }
  M + gm
}
R_ptm <- resid(x0$ptm$intensity, x0$annotation$ptm); R_pro <- resid(x0$protein$intensity, x0$annotation$protein)
mix <- an$mixture[match(inf, an$sample)]

one <- function(seed) {
  f <- file.path(out, "rds", sprintf("plasmode_%02d.rds", seed)); if (file.exists(f)) return(readRDS(f))
  set.seed(1700 + seed)
  # two of the four infected conditions; each gives one channel of each mixture to each group (an unbalanced split would
  # bias the null). Removing the condition mean makes the residuals of a condition sum to zero, which removes one degree
  # of freedom per source condition that a two-group model does not know about: the residual variance is then
  # underestimated (by 4/5 for the per-site model) and every model is anti-conservative. The block of each channel is
  # therefore its source condition crossed with its mixture (entered as the mixture term of every model): the block
  # effects absorb the constraint, and the test is exact for Gaussian residuals with complete data (also for the sites
  # quantified in one mixture only, whose two residuals per condition are exactly opposite).
  cond_all <- an$condition[match(inf, an$sample)]; cs <- sample(unique(cond_all), 2); g1 <- g2 <- character(0)
  for (cc in cs) for (mm in c("1", "2")) { ch <- sample(inf[cond_all == cc & mix == mm]); g1 <- c(g1, ch[1]); g2 <- c(g2, ch[2]) }
  s <- c(g1, g2)
  x <- x0
  x$ptm <- keep_samples(x$ptm, s); x$protein <- keep_samples(x$protein, s)
  x$ptm$intensity <- R_ptm[rownames(x$ptm$intensity), s]; x$protein$intensity <- R_pro[rownames(x$protein$intensity), s]
  for (k in c("protein", "ptm")) { a <- x$annotation[[k]]; a <- a[match(s, a$sample), ]
    a$condition <- rep(c("g1", "g2"), each = 4); a$mixture <- paste(a$mixture, cond_all[match(s, inf)], sep = "_")
    rownames(a) <- NULL; x$annotation[[k]] <- a }
  x$ptm$protein_intensity <- NULL
  x <- q(match_ptm_to_protein(x, "id"))
  # planted changes in group 1
  pro <- rownames(x$protein$intensity); n_p <- round(0.1 * length(pro))
  dp <- setNames(numeric(length(pro)), pro); ch <- sample(pro, n_p); dp[ch] <- sample(c(-1, 1), n_p, TRUE) * runif(n_p, 0.5, 2)
  x$protein$intensity[, g1] <- x$protein$intensity[, g1] + dp
  site <- rownames(x$ptm$intensity); mp <- x$ptm$meta$matched_protein
  has_p <- nzchar(mp) & !is.na(mp)
  du <- setNames(numeric(length(site)), site); us <- sample(site[has_p], round(0.1 * sum(has_p)))
  du[us] <- sample(c(-1, 1), length(us), TRUE) * runif(length(us), 0.5, 2)
  follow <- ifelse(has_p, dp[mp], 0); follow[is.na(follow)] <- 0
  x$ptm$intensity[, g1] <- x$ptm$intensity[, g1] + follow + du
  x$ptm$protein_intensity <- NULL; x <- q(match_ptm_to_protein(x, "id"))
  ctr <- make_contrasts(x)
  P <- x$ptm$protein_intensity; S <- x$ptm$intensity
  repl <- rowSums(!is.na(S[, s[mix[match(s, inf)] == "1"], drop = FALSE]) & !is.na(P[, s[mix[match(s, inf)] == "1"], drop = FALSE])) > 0 &
          rowSums(!is.na(S[, s[mix[match(s, inf)] == "2"], drop = FALSE]) & !is.na(P[, s[mix[match(s, inf)] == "2"], drop = FALSE])) > 0
  forms <- list(per_site = function() method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh"),
                consensus = function() method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "random"),
                unpaired = function() method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", pair_by_sample = FALSE),
                msqrob2PTM = function() method_msqrob2ptm(x, ctr, analyses = "ptm_DPU"))
  res <- rbindlist(lapply(names(forms), function(nm) {
    r <- tryCatch(as.data.table(q(forms[[nm]]()))[analysis == "ptm_DPU" & !is.na(pvalue)], error = function(e) NULL)
    if (is.null(r) || !nrow(r)) return(NULL)
    r[, truth := du[feature_id] != 0]; r[, replicated := repl[match(feature_id, site)]]
    # sensitivity: share of the planted usage changes of the set (sites with a matched protein, in the set) that are called
    eval_set <- function(d, adj, in_set) data.table(tested = nrow(d), calls = sum(adj < 0.05),
                                            fdp = if (sum(adj < 0.05)) sum(adj < 0.05 & !d$truth) / sum(adj < 0.05) else 0,
                                            sensitivity = sum(adj < 0.05 & d$truth) / sum(du != 0 & has_p & in_set))
    r1 <- r[replicated == TRUE]; r0 <- r[replicated == FALSE]
    rbind(cbind(set = "all tested sites", eval_set(r, r$adj_pvalue, rep(TRUE, length(site)))),
          cbind(set = "sites replicated across mixtures", eval_set(r1, p.adjust(r1$pvalue, "BH"), repl)),
          if (nrow(r0)) cbind(set = "sites quantified in one mixture", eval_set(r0, p.adjust(r0$pvalue, "BH"), !repl)))[, form := nm]
  }))
  while (sink.number() > 0) sink()                             # a dependency leaves an output sink open
  res[, seed := seed]; saveRDS(res, f); res
}
if (nzchar(Sys.getenv("TEST"))) { print(one(99)); quit() }
R <- rbindlist(parallel::mclapply(1:20, one, mc.cores = cores, mc.preschedule = FALSE))
fwrite(R, file.path(out, "plasmode_per_dataset.tsv"), sep = "\t")
S <- R[, .(datasets = .N, sites_tested = as.numeric(median(tested)), mean_fdp = mean(fdp), fdp_ci = 1.96 * sd(fdp) / sqrt(.N),
           sensitivity = mean(sensitivity), median_calls = as.numeric(median(calls))), by = .(set, form)]
fwrite(S, file.path(out, "plasmode_summary.tsv"), sep = "\t")
# within-sample correlation of the site and protein residuals (sites with >= 6 complete pairs among the 16 channels)
P16 <- R_pro[match(x0$ptm$meta$matched_protein, rownames(R_pro)), , drop = FALSE]; ok <- !is.na(P16[, 1]) | rowSums(!is.na(P16)) > 0
rr <- sapply(which(ok), function(i) { a <- R_ptm[i, ]; b <- P16[i, ]; k <- !is.na(a) & !is.na(b); if (sum(k) >= 6) cor(a[k], b[k]) else NA })
vr <- sapply(which(ok), function(i) { a <- R_ptm[i, ]; b <- P16[i, ]; k <- !is.na(a) & !is.na(b); if (sum(k) >= 6) var(a[k]) / var(b[k]) else NA })
fwrite(data.table(sites = sum(!is.na(rr)), median_correlation = median(rr, na.rm = TRUE), iqr_lo = quantile(rr, 0.25, na.rm = TRUE),
                  iqr_hi = quantile(rr, 0.75, na.rm = TRUE), median_variance_ratio = median(vr, na.rm = TRUE)),
       file.path(out, "plasmode_residual_correlation.tsv"), sep = "\t")
print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
