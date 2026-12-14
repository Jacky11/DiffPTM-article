# Moderated analogue of Figure 2C. Null sites (no usage change), two conditions of n samples, complete pairs, site and
# protein independent within a sample (effective correlation 0), Gaussian values. Unlike Figure 2C, the variances differ between
# sites: the protein variance of each site is drawn from a scaled inverse chi-squared distribution with d0 = 4 degrees of freedom
# (the prior degrees of freedom of the real datasets were 2.0 to 5.7), and the site variance is k times the protein variance, with
# k fixed or log-normal over sites (median 6, log sd 1.5). The variances are then moderated by limma::squeezeVar, as in limma::eBayes:
#   paired : per-site model, moderated variance of the within-sample differences, d0 + 2n - 2 degrees of freedom
#   pooled : unpaired single model, moderated pooled variance of site and protein residuals, d0 + 4n - 4 degrees of freedom
# Output: results/spread_small_changes/df_check_moderated.tsv (rejection rate / nominal level at p < 0.05, 0.01 and 0.001; estimated d0).
suppressPackageStartupMessages({ library(data.table); library(limma) }); set.seed(30); N <- 4e5; d0 <- 4
one <- function(n, k) { nu <- 2 * n - 2; kk <- if (is.na(k)) exp(rnorm(N, log(6), 1.5)) else rep(k, N)
  vP <- d0 / rchisq(N, d0); vS <- kk * vP
  dS <- rnorm(N, 0, sqrt(2 * vS / n)); dP <- rnorm(N, 0, sqrt(2 * vP / n)); ssS <- vS * rchisq(N, nu); ssP <- vP * rchisq(N, nu)
  rr <- { z <- rt(N, nu - 1); z / sqrt(nu - 1 + z^2) }; ssD <- ssS + ssP - 2 * rr * sqrt(ssS * ssP); est <- dS - dP
  sp <- squeezeVar(ssD / nu, nu); t_p <- est / sqrt(2 / n * sp$var.post); p_p <- 2 * pt(-abs(t_p), nu + sp$df.prior)
  su <- squeezeVar((ssS + ssP) / (2 * nu), 2 * nu); t_u <- est / sqrt(4 / n * su$var.post); p_u <- 2 * pt(-abs(t_u), 2 * nu + su$df.prior)
  rbindlist(lapply(c(0.05, 0.01, 0.001), function(a) data.table(n = n, k = if (is.na(k)) "log-normal over sites (median 6)" else as.character(k), alpha = a,
    paired_ratio = mean(p_p < a) / a, pooled_ratio = mean(p_u < a) / a, d0_paired = sp$df.prior, d0_pooled = su$df.prior))) }
R <- rbindlist(lapply(c(3, 5), function(n) rbindlist(lapply(c(1, 3, 6, 10, 26, NA), function(k) one(n, k)))))
dir.create("results/spread_small_changes", recursive = TRUE, showWarnings = FALSE); fwrite(R, "results/spread_small_changes/df_check_moderated.tsv", sep = "\t")
options(width = 200); print(R[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
