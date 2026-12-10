# Box 2 (worked example): recomputes the estimate, standard errors, t-statistics and p-values from the six log2 intensities
# of the site and of the protein. Usage: Rscript scripts/box2_worked_example.R
y <- c(18.3, 18.2, 17.5, 16.9, 16.2, 16.4); p <- c(19.9, 20.5, 19.6, 19.6, 19.1, 19.8); g <- rep(c("A", "B"), each = 3)
d <- y - p; delta <- diff(rev(tapply(y, g, mean))) - diff(rev(tapply(p, g, mean)))
v <- function(z) sum(tapply(z, g, function(u) sum((u - mean(u))^2))) / 4
se_u <- sqrt(2/3 * (v(y) + v(p))); t_u <- delta / se_u
se_p <- sqrt(2/3 * v(d)); t_p <- delta / se_p
s2m <- (4 * 0.04 + 4 * v(d)) / 8; t_m <- delta / sqrt(2/3 * s2m)
cat(sprintf("delta %.2f | unpaired s2 %.3f %.3f SE %.2f t %.2f p %.3f | paired s2 %.3f SE %.2f t %.2f p %.3f | moderated s2 %.3f SE %.2f t %.2f p %.4f\n",
  delta, v(y), v(p), se_u, t_u, 2*pt(-abs(t_u), 8), v(d), se_p, t_p, 2*pt(-abs(t_p), 4), s2m, sqrt(2/3*s2m), t_m, 2*pt(-abs(t_m), 8)))
r <- cor(unlist(tapply(y, g, function(u) u - mean(u))), unlist(tapply(p, g, function(u) u - mean(u)))); cat("rho", round(r, 2), "\n")
