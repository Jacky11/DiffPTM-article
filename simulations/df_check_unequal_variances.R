# Degrees of freedom of the unpaired forms when a site and its protein have unequal variances.
# Null sites (no usage change), two conditions of n samples, complete pairs, site and protein independent within a sample
# (effective correlation 0), Gaussian values, no moderation. The site-to-protein variance ratio k is fixed (1, 3, 6, 10, 26:
# the range of the medians of the 14 datasets is 3 to 26) or drawn for each site from a log-normal distribution
# (log sd 1.5, median 6). Type I error of three tests of the usage change at p < 0.05, 0.01 and 0.001:
#   paired   : t-test on the within-sample differences (2n - 2 degrees of freedom)
#   pooled   : one variance pooled over site and protein residuals, 4n - 4 degrees of freedom (unpaired single model)
#   welch    : separate site and protein variances, Welch-Satterthwaite degrees of freedom (model-then-correct)
# Outputs: results/low_correlation/df_check.tsv; df_check_curve.tsv (finer grid of k at p < 0.001, for Fig. 2C); df_check_threshold.tsv
# (pairing threshold when the unpaired test is given its Satterthwaite degrees of freedom). Run from the draft folder: Rscript scripts/df_check_unequal_variances.R
suppressPackageStartupMessages(library(data.table)); set.seed(28); N <- 2e6
one <- function(n, k) { nu <- 2 * n - 2; kk <- if (is.na(k)) exp(rnorm(N, log(6), 1.5)) else rep(k, N)
  # sufficient statistics: mean differences and residual sums of squares of site, protein and differences
  dS <- rnorm(N, 0, sqrt(2 * kk / n)); dP <- rnorm(N, 0, sqrt(2 / n)); ssS <- kk * rchisq(N, nu); ssP <- rchisq(N, nu)
  # residual cross-product of site and protein (independent): given the two sums of squares, the sample correlation is that of independent normal samples
  rr <- { z <- rt(N, nu - 1); z / sqrt(nu - 1 + z^2) }; ssD <- ssS + ssP - 2 * rr * sqrt(ssS * ssP)
  est <- dS - dP; a <- c(0.05, 0.01, 0.001)
  t_p <- est / sqrt(2 / n * ssD / nu); p_p <- 2 * pt(-abs(t_p), nu)
  t_u <- est / sqrt(2 / n * (ssS + ssP) / (2 * nu) * 2); p_u <- 2 * pt(-abs(t_u), 2 * nu)
  vS <- ssS / nu; vP <- ssP / nu; dfw <- (vS + vP)^2 / (vS^2 / nu + vP^2 / nu); t_w <- est / sqrt(2 / n * (vS + vP)); p_w <- 2 * pt(-abs(t_w), dfw)
  rbindlist(lapply(a, function(al) data.table(n = n, k = if (is.na(k)) "log-normal over sites (median 6)" else as.character(k), alpha = al, paired = mean(p_p < al), pooled = mean(p_u < al), welch = mean(p_w < al),
                                              df_claimed_pooled = 2 * nu, df_satterthwaite = if (is.na(k)) NA_real_ else nu * (1 + k)^2 / (1 + k^2)))) }
R <- rbindlist(lapply(c(3, 5), function(n) rbindlist(lapply(c(1, 3, 6, 10, 26, NA), function(k) one(n, k)))))
R[, `:=`(paired_ratio = paired / alpha, pooled_ratio = pooled / alpha, welch_ratio = welch / alpha)]
dir.create("results/low_correlation", showWarnings = FALSE); fwrite(R, "results/low_correlation/df_check.tsv", sep = "\t"); options(width = 200)
print(R[, .(n, k, alpha, paired_ratio = round(paired_ratio, 2), pooled_ratio = round(pooled_ratio, 2), welch_ratio = round(welch_ratio, 2), df_claimed_pooled, df_satterthwaite = round(df_satterthwaite, 1))])
# finer grid for Fig. 2C
N <- 4e6; C <- rbindlist(lapply(c(3, 5), function(n) rbindlist(lapply(c(1, 1.5, 2, 3, 4, 6, 8, 10, 14, 20, 26, 32), function(k) one(n, k)[alpha == 0.001]))))
C[, `:=`(paired_ratio = paired / alpha, pooled_ratio = pooled / alpha, welch_ratio = welch / alpha)]; fwrite(C, "results/low_correlation/df_check_curve.tsv", sep = "\t")
# pairing threshold against an unpaired test with its Satterthwaite degrees of freedom nu (1 + k)^2 / (1 + k^2) instead of 2 nu
thr <- function(nu, d0, k, alpha = 0.001) { tq <- function(m) qt(1 - alpha / 2, m); 1 - (tq(d0 + nu * (1 + k)^2 / (1 + k^2)) / tq(d0 + nu))^2 }
T <- CJ(nu = c(4, 8, 20), d0 = c(0, 2, 4), k = c(1, 3, 6, 10, 26)); T[, threshold := thr(nu, d0, k)]; fwrite(T, "results/low_correlation/df_check_threshold.tsv", sep = "\t")
print(dcast(T, nu + d0 ~ k, value.var = "threshold"), digits = 2)
