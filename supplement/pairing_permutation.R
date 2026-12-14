# Is the pairing of the enriched and total fractions of the Atg16l1 data (same TMT channel = same sample)
# supported by the data? Per-site correlation of site and protein values after removing condition and mixture
# means, under the pairing used and under 200 pairings in which the protein channels are permuted among the
# replicates of the same condition (no channel kept in place).
suppressPackageStartupMessages(library(data.table))
x <- readRDS("results/real/atg16l1_partial.rds")$x
S <- x$ptm$intensity; P <- x$ptm$protein_intensity; stopifnot(identical(dim(S), dim(P)))
cn <- colnames(S); cond <- sub("_[0-9]+$", "", cn); rep <- as.integer(sub(".*_", "", cn)); mix <- ifelse(rep <= 2, 1, 2)
resid <- function(M) { D <- stats::model.matrix(~ 0 + factor(cond) + factor(mix)); t(apply(M, 1, function(v) { ok <- !is.na(v); r <- rep(NA_real_, length(v))
  if (sum(ok) > ncol(D)) r[ok] <- stats::lm.fit(D[ok, , drop = FALSE], v[ok])$residuals; r })) }
rs <- resid(S); rp <- resid(P)
med_cor <- function(perm) { p <- rp[, perm]; ok <- !is.na(rs) & !is.na(p); k <- rowSums(ok) >= 10
  a <- rs[k, ]; b <- p[k, ]; a[!ok[k, ]] <- NA; b[!ok[k, ]] <- NA
  a <- a - rowMeans(a, na.rm = TRUE); b <- b - rowMeans(b, na.rm = TRUE)
  r <- rowSums(a * b, na.rm = TRUE) / sqrt(rowSums(a^2, na.rm = TRUE) * rowSums(b^2, na.rm = TRUE)); c(median(r, na.rm = TRUE), sum(k)) }
obs <- med_cor(seq_along(cn))
derange <- function(i) { if (length(i) < 2) return(i); repeat { j <- sample(i); if (all(j != i)) return(j) } }
set.seed(1)
perm <- t(replicate(200, { p <- seq_along(cn); for (g in unique(cond)) { i <- which(cond == g); p[i] <- derange(i) }; med_cor(p) }))
out <- data.table(pairing = c("used (same channel)", "permuted within condition (200)"), sites = c(obs[2], round(mean(perm[, 2]))),
                  median_correlation = round(c(obs[1], mean(perm[, 1])), 3), min = round(c(NA, min(perm[, 1])), 3), max = round(c(NA, max(perm[, 1])), 3))
dir.create("results/pairing_permutation", showWarnings = FALSE); fwrite(out, "results/pairing_permutation/atg16l1_pairing_permutation.tsv", sep = "\t"); print(out)
# share of the usage calls carried by the proteins with most calls (per-site model, cKO vs WT late)
r <- fread("results/real/atg16l1_all_results.tsv")
print(unique(r$method)); print(unique(r$contrast)); print(unique(r$analysis))
f <- fread("results/checks/atg16l1_limma_fixed.tsv")[analysis == "ptm_DPU" & contrast == "KO_vs_WT_Late"]
f[, protein := sub("_[^_]+$", "", feature_id)]
call <- f[!is.na(adj_pvalue) & adj_pvalue < 0.05]
n <- call[, .N, by = protein][order(-N)]
conc <- data.table(calls = nrow(call), proteins_with_a_call = nrow(n), median_calls_per_protein = median(n$N), max_calls_on_one_protein = max(n$N),
                   share_of_calls_top10_proteins = round(sum(head(n$N, 10)) / nrow(call), 3), share_of_calls_top1pc_proteins = round(sum(head(n$N, ceiling(0.01 * nrow(n)))) / nrow(call), 3),
                   proteins_with_one_call = sum(n$N == 1))
fwrite(conc, "results/pairing_permutation/atg16l1_calls_per_protein.tsv", sep = "\t"); print(conc)
