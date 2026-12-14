# Observed within-sample site-protein correlation, computed on complete site-protein pairs
# from the residuals left by the nuisance terms of the fitted model (primary definition; this is also what
# dpu_diagnostics() reports), compared with the descriptive value reported before (each assay centred within
# condition on all its observed values).
#  - spike-in: condition means removed;
#  - Atg16l1: (b) condition and mixture effects removed additively, as in the fitted model (primary);
#             (a) condition only and (c) condition x mixture cells for comparison.
suppressPackageStartupMessages(library(data.table))
res <- function(M, D) t(apply(M, 1, function(v) { o <- !is.na(v); r <- rep(NA_real_, length(v))
  if (sum(o) < 3) return(r); q <- qr(D[o, , drop = FALSE]); if (sum(o) <= q$rank) return(r)
  r[o] <- qr.resid(q, v[o]); r }))
rcor <- function(a, b) { r <- rowSums(a * b, na.rm = TRUE) / sqrt(rowSums(a^2, na.rm = TRUE) * rowSums(b^2, na.rm = TRUE)); r[!is.finite(r)] <- NA; r }
summ <- function(v) { v <- v[!is.na(v)]; b <- replicate(1000, median(sample(v, replace = TRUE)))
  data.table(sites = length(v), median = median(v), ci_low = quantile(b, .025), ci_high = quantile(b, .975),
             q25 = quantile(v, .25), q75 = quantile(v, .75), frac_positive = mean(v > 0)) }
old <- function(S, P, g, k) { cen <- function(M) { for (l in unique(g)) { j <- g == l; M[, j] <- M[, j] - rowMeans(M[, j, drop = FALSE], na.rm = TRUE) }; M }
  a <- cen(S); b <- cen(P); sapply(seq_len(nrow(a)), function(i) { ok <- !is.na(a[i, ]) & !is.na(b[i, ]); if (sum(ok) >= k) cor(a[i, ok], b[i, ok]) else NA }) }
set.seed(1); out <- list(); per_site <- list()
one <- function(name, S, P, designs, k, sets = NULL) {
  g <- designs$group; ok <- !is.na(S) & !is.na(P); keep <- rowSums(ok) >= k
  o <- old(S, P, g, k); out[[length(out) + 1]] <<- cbind(dataset = name, residualisation = "condition, all observed values (previous)", sites_set = "all", summ(o))
  S[!ok] <- NA; P[!ok] <- NA
  for (nm in setdiff(names(designs), c("group", "primary_name"))) { r <- rcor(res(S, designs[[nm]]), res(P, designs[[nm]])); r[!keep] <- NA
    if (nm == designs$primary_name) per_site[[name]] <<- data.table(dataset = name, feature_id = rownames(S), rho = r)
    ss <- c(list(all = rep(TRUE, nrow(S))), sets)
    for (s in names(ss)) out[[length(out) + 1]] <<- cbind(dataset = name, residualisation = paste0(nm, ", complete pairs", if (nm == designs$primary_name) " (primary)" else ""), sites_set = s, summ(r[ss[[s]]])) }
}
# Atg16l1
x <- readRDS("results/real/atg16l1_partial.rds")$x; S <- x$ptm$intensity; P <- x$ptm$protein_intensity
cn <- colnames(S); cond <- sub("_[0-9]+$", "", cn); mix <- ifelse(as.integer(sub(".*_", "", cn)) <= 2, 1, 2)
ok <- !is.na(S) & !is.na(P); both <- rowSums(ok[, mix == 1, drop = FALSE]) > 0 & rowSums(ok[, mix == 2, drop = FALSE]) > 0
D <- list(group = cond, primary_name = "condition + mixture", condition = model.matrix(~ 0 + factor(cond)),
          `condition + mixture` = model.matrix(~ 0 + factor(cond) + factor(mix)),
          `condition x mixture` = model.matrix(~ 0 + interaction(factor(cond), factor(mix), drop = TRUE)))
D0 <- D[c("group", "primary_name")]; one("Atg16l1", S, P, c(D0, D[3:5]), 10, list(both_mixtures = both, one_mixture = !both))
# spike-in
x <- readRDS("results/spikein_results_limma_published.rds")$x; g <- as.character(x$annotation$ptm$condition)
one("spike-in", x$ptm$intensity, x$ptm$protein_intensity, list(group = g, primary_name = "condition", condition = model.matrix(~ 0 + factor(g))), 6)
out <- rbindlist(out, fill = TRUE); out <- out[!(residualisation %like% "previous" & sites_set != "all")]
num <- c("median", "ci_low", "ci_high", "q25", "q75", "frac_positive"); out[, (num) := lapply(.SD, round, 3), .SDcols = num]
dir.create("results/testability_checks", showWarnings = FALSE)
fwrite(out, "results/testability_checks/correlation_residualisation.tsv", sep = "\t")
fwrite(rbindlist(per_site), "results/testability_checks/correlation_per_site_primary.tsv", sep = "\t")
print(out)
