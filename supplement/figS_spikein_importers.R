# Supplementary figure: spike-in results per contrast; supplementary table: importer column mapping.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
source("scripts/theme.R")
pkg <- commandArgs(trailingOnly = TRUE)[1]
b <- fread("results/spikein_by_contrast.tsv")[analysis == "ptm_DPU" & fdr == 0.05]
b[, false_calls := round(n_called * fifelse(is.na(observed_fdr), 0, observed_fdr))]
b <- relabel(as.data.frame(b)); setDT(b)
long <- melt(b[, .(method, contrast, sensitivity, auc, false_calls)], id.vars = c("method", "contrast"))
long[, variable := factor(variable, levels = c("sensitivity", "auc", "false_calls"),
                          labels = c("sensitivity (heavy sites)", "ROC AUC", "light (background) sites called"))]
long[, contrast := gsub("_vs_", " vs ", contrast)]
p <- ggplot(long[!is.na(value)], aes(contrast, value, fill = method)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~ variable, ncol = 1, scales = "free_y") + scale_fill_manual(values = method_cols) +
  labs(x = NULL, y = NULL, title = "Spike-in experiment, usage analysis at FDR 5%, per contrast",
       subtitle = "mix1 vs mix4: heavy sites at the same amount (negative control; every call is false)") +
  theme_paper(8) + theme(legend.position = "bottom")
ggsave("figures/FigS_spikein_per_contrast.pdf", p, width = 190, height = 170, units = "mm")
ggsave("figures/FigS_spikein_per_contrast.png", p, width = 190, height = 170, units = "mm", dpi = 200)

suppressMessages(devtools::load_all(pkg, quiet = TRUE))
sp <- column_specs()
fmt <- function(v) if (is.null(v) || !length(v)) "—" else paste(v, collapse = " | ")
rows <- rbindlist(lapply(names(sp), function(s) rbindlist(lapply(c("protein", "ptm"), function(a) {
  z <- sp[[s]][[a]]
  data.table(software = s, assay = a, identifier = fmt(c(z$id, z$protein_ids)[1:min(2, length(c(z$id, z$protein_ids)))]),
             gene = fmt(z$gene), sequence = fmt(c(z$stripped_sequence, z$modified_sequence)), site_position = fmt(c(z$residue, z$position)),
             localisation = fmt(z$localization_prob), quantities = fmt(z$quant), flags = fmt(z$flags))
}))))
wb <- createWorkbook(); addWorksheet(wb, "importers"); writeData(wb, "importers", rows, headerStyle = createStyle(textDecoration = "bold"))
saveWorkbook(wb, "source_data/Table_S3_importers.xlsx", overwrite = TRUE)
fwrite(rows, "results/importers_table.tsv", sep = "\t")
print(rows[, .(software, assay, identifier)])
