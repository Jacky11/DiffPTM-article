# Review 19: numerical check of the calibration factor of Supplementary Note 1 (point 6).
# For one site with Var(site) = sS^2, Var(protein) = sP^2 and within-sample correlation rho, let V = sS^2 + sP^2,
# k = sS^2 / sP^2 and r = 2 rho sS sP / V (effective correlation). A form that pairs with a working correlation c
# (c = 0: unpaired; c = consensus correlation: consensus model; c = r: per-site model) has, under the null hypothesis,
#   t ~ lambda * t(nu_eff),  lambda^2 = (1 - r)(1 + c) / (1 - r c),
#   nu_eff = (2n - 2)(a + b)^2 / (a^2 + b^2 + 2 a b tau^2),  a = (1 + r) / (2(1 + c)),  b = (1 - r) / (2(1 - c)),
#   tau^2 = ((k - 1)/(k + 1))^2 / (1 - r^2),
# compared with the t distribution with 4n - 4 degrees of freedom that the model assumes.
# Part 1: Monte Carlo for fixed (n, k, rho, c), ordinary generalised least squares with working correlation c.
# Part 2: limma (duplicateCorrelation + lmFit) on 12,000 null sites with heterogeneous variance ratios: consensus
#         correlation against the mean of r, and rejection rate by class of r against the prediction.
# Usage: Rscript scripts/review19_theory_check.R
suppressPackageStartupMessages({ library(data.table); library(limma) }); set.seed(19)
out <- "results/review19"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
pred <- function(n, k, rho, c, alpha = 0.05, df_ref = 4 * n - 4) {
  r <- 2 * rho * sqrt(k) / (1 + k); lam2 <- (1 - r) * (1 + c) / (1 - r * c)
  a <- (1 + r) / (2 * (1 + c)); b <- (1 - r) / (2 * (1 - c)); tau2 <- ((k - 1) / (k + 1))^2 / (1 - r^2)
  nu <- (2 * n - 2) * (a + b)^2 / (a^2 + b^2 + 2 * a * b * tau2)
  list(r = r, lambda2 = lam2, nu_eff = nu, rate = 2 * pt(-qt(1 - alpha / 2, df_ref) / sqrt(lam2), nu))
}
# Part 1
mc <- function(n, k, rho, c, B = 2e5) {
  sS <- sqrt(k); sP <- 1; N <- 2 * n
  e1 <- matrix(rnorm(B * N), B); e2 <- matrix(rnorm(B * N), B)
  y <- sS * e1; p <- sP * (rho * e1 + sqrt(1 - rho^2) * e2); g <- rep(1:2, each = n)
  cen <- function(M) { M[, g == 1] <- M[, g == 1] - rowMeans(M[, g == 1]); M[, g == 2] <- M[, g == 2] - rowMeans(M[, g == 2]); M }
  d <- y - p; delta <- rowMeans(d[, g == 1]) - rowMeans(d[, g == 2])
  u <- cen(y + p); dd <- cen(d)
  rss <- rowSums(u^2) / (2 * (1 + c)) + rowSums(dd^2) / (2 * (1 - c))       # GLS residual sum of squares, 2 values per sample
  se <- sqrt(rss / (4 * n - 4) * (4 / n) * (1 - c)); t <- delta / se
  c(emp05 = mean(abs(t) > qt(0.975, 4 * n - 4)), emp01 = mean(abs(t) > qt(0.995, 4 * n - 4)), var_ratio = var(delta) / mean(se^2))
}
G <- as.data.table(expand.grid(n = c(3, 5), k = c(1, 3, 6), rho = c(0, 0.3, 0.6), c = c(0, 0.3, 0.6)))
P1 <- rbindlist(lapply(seq_len(nrow(G)), function(i) { g <- G[i]; m <- mc(g$n, g$k, g$rho, g$c); p5 <- pred(g$n, g$k, g$rho, g$c, 0.05); p1 <- pred(g$n, g$k, g$rho, g$c, 0.01)
  cbind(g, r = p5$r, lambda2 = p5$lambda2, lambda2_monte_carlo = m[["var_ratio"]], nu_eff = p5$nu_eff, predicted_05 = p5$rate, observed_05 = m[["emp05"]], predicted_01 = p1$rate, observed_01 = m[["emp01"]]) }))
fwrite(P1, file.path(out, "theory_check_fixed.tsv"), sep = "\t")
cat("Part 1:", nrow(P1), "settings; max |lambda2 - Monte Carlo| =", round(max(abs(P1$lambda2 - P1$lambda2_monte_carlo)), 4),
    "; max |predicted - observed| at 0.05:", round(max(abs(P1$predicted_05 - P1$observed_05)), 4), ", at 0.01:", round(max(abs(P1$predicted_01 - P1$observed_01)), 4), "\n")
# Part 2
P2 <- rbindlist(lapply(c(3, 5), function(n) rbindlist(lapply(c("homogeneous", "heterogeneous"), function(str) {
  m <- 12000; N <- 2 * n; rho <- 0.5
  k <- if (str == "homogeneous") rep(6, m) else exp(rnorm(m, log(6), 1)); sS <- sqrt(k); sP <- 1
  e1 <- matrix(rnorm(m * N), m); e2 <- matrix(rnorm(m * N), m); y <- sS * e1; p <- sP * (rho * e1 + sqrt(1 - rho^2) * e2)
  M <- cbind(y, p); comp <- rep(c("S", "P"), each = N); grp <- rep(rep(c("g1", "g2"), each = n), 2); f <- factor(paste(comp, grp, sep = "_"))
  X <- model.matrix(~ 0 + f); colnames(X) <- levels(f); block <- rep(seq_len(N), 2)
  dc <- duplicateCorrelation(M, X, block = block)$consensus.correlation
  fit <- contrasts.fit(lmFit(M, X, block = block, correlation = dc), makeContrasts((S_g1 - S_g2) - (P_g1 - P_g2), levels = X))
  t <- fit$coefficients[, 1] / (fit$stdev.unscaled[, 1] * fit$sigma); pv <- 2 * pt(-abs(t), fit$df.residual)
  pm <- eBayes(fit, robust = TRUE)$p.value[, 1]
  r <- 2 * rho * sqrt(k) / (1 + k); pr <- pred(n, k, rho, dc, 0.05)$rate
  cls <- if (str == "homogeneous") rep("all sites", m) else as.character(cut(r, quantile(r, c(0, 0.2, 0.4, 0.6, 0.8, 1)), include.lowest = TRUE, labels = paste("fifth", 1:5, "of r")))
  data.table(n = n, structure = str, class = cls, r = r, pv = pv, pm = pm, pr = pr, dc = dc)[, .(sites = .N, mean_r = mean(r), consensus_correlation = dc[1],
    predicted_05 = mean(pr), observed_05_ordinary_t = mean(pv < 0.05), observed_05_moderated_t = mean(pm < 0.05)), by = .(n, structure, class)][order(class)]
}))))
fwrite(P2, file.path(out, "theory_check_limma.tsv"), sep = "\t"); print(P2[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
# Part 3: correlation r above which pairing gains power (two-sided level alpha, n samples per condition, prior df d0):
#         the per-site statistic is larger by 1/sqrt(1 - r) but is compared with a t of d0 + 2n - 2 instead of d0 + 4n - 4 df
thr <- as.data.table(expand.grid(n = c(2, 3, 4, 5, 8), d0 = c(0, 2, 4, 10, Inf), alpha = c(0.01, 0.001)))
thr[, r_star := pmax(0, 1 - (qt(1 - alpha / 2, d0 + 4 * n - 4) / qt(1 - alpha / 2, d0 + 2 * n - 2))^2)]
fwrite(thr, file.path(out, "pairing_threshold.tsv"), sep = "\t"); print(dcast(thr[alpha == 0.001], n ~ d0, value.var = "r_star")[, lapply(.SD, round, 2)])
