# Share of the sites whose effective correlation is high, or negative, in each of the 14 datasets, after removal
# of the sampling error of the per-site estimates. The per-site estimates have a standard deviation sd over the sites of a
# dataset, and a standard deviation sd_sampling expected from sampling error alone if every site had the median value
# (scripts/fig_distributions.R, results/motrpac/effective_correlation_distributions.tsv). The standard deviation of the true
# values is taken as sqrt(sd^2 - sd_sampling^2), and the shares are those of a normal distribution centred on the median.
# Output: results/nominal_levels/high_correlation_share.tsv and manuscript/high_correlation_share_table.md.
# Run from the draft folder: Rscript scripts/high_correlation_share.R
suppressPackageStartupMessages(library(data.table))
S <- fread("results/motrpac/effective_correlation_distributions.tsv"); S[, sd_true := sqrt(pmax(0, sd^2 - sd_sampling^2))]
sh <- function(x, lower = FALSE) if (lower) pnorm((x - S$median) / S$sd_true) else 1 - pnorm((x - S$median) / S$sd_true)
S[, `:=`(share_above_03 = sh(0.3), share_above_05 = sh(0.5), share_below_0 = sh(0, TRUE))]
o <- S[, .(dataset, modification, sites, median, sd_observed = sd, sd_sampling, sd_true, share_above_03, share_above_05, share_below_0)]
fwrite(o, "results/nominal_levels/high_correlation_share.tsv", sep = "\t")
pc <- function(x) ifelse(x < 0.005, "< 1 %", paste0(round(100 * x), " %"))
t <- o[, .(Dataset = dataset, Modification = modification, Median = sprintf("%.2f", median), `SD of the estimates` = sprintf("%.2f", sd_observed), `SD expected from sampling error` = sprintf("%.2f", sd_sampling),
           `SD of the true values` = sprintf("%.2f", sd_true), `Sites above 0.3` = pc(share_above_03), `Sites above 0.5` = pc(share_above_05), `Sites below 0` = pc(share_below_0))]
writeLines(c(paste0("| ", paste(names(t), collapse = " | "), " |"), paste0("|", paste(c("--------------", "--------", "-----", "------", "-------", "------", "-----", "-----", "-----"), collapse = "|"), "|"),
             apply(t, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))), "manuscript/high_correlation_share_table.md")
print(o[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)]); cat("above 0.3:", range(round(100 * o$share_above_03, 1)), "; sorted:", sort(round(100 * o$share_above_03, 1)), "\nbelow 0:", range(round(100 * o$share_below_0)), "\nabove 0.5 sorted:", sort(round(100 * o$share_above_05, 1)), "\n")
