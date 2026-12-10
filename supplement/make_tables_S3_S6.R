# Earlier tables S3 (importers) and S5 (Atg16l1); the earlier Table S4 (spike-in) is written by make_table_S4_spikein.R.
# The table of software versions (Table S8 of the article) is written by tables/build_table_s8.py.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
out <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(out)) out <- "tables"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
hs <- createStyle(textDecoration = "bold")
wbt <- function(sheets, file, readme) {
  wb <- createWorkbook(); addWorksheet(wb, "README")
  writeData(wb, "README", data.frame(item = names(readme), description = unname(readme)), headerStyle = hs); setColWidths(wb, "README", 1:2, c(16, 150))
  for (nm in names(sheets)) { addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]], headerStyle = hs); freezePane(wb, nm, firstRow = TRUE) }
  saveWorkbook(wb, file.path(out, file), overwrite = TRUE)
}
cols <- c(feature_id = "site or protein identifier", analysis = "protein_DPA, ptm_DPA (site abundance) or ptm_DPU (site usage, corrected for protein)",
          contrast = "group1 vs group2 (log2FC = group1 - group2)", method = "limma_fixed = per-site paired single model (fixed sample term, DiffPTM default); limma = consensus single model (random sample term); limma_unpaired = without sample term; msqrob2ptm; msstatsptm (harmonised input)",
          adj_pvalue = "Benjamini-Hochberg adjusted p-value", rows = "features not tested (too few observations) are omitted; numbers rounded to 4 significant digits")
lim <- data.table(
  software = c("MaxQuant", "Spectronaut", "Proteome Discoverer", "FragPipe (label-free)", "FragPipe (TMT)", "DIA-NN", "Generic"),
  files = c("proteinGroups.txt; <PTM>Sites.txt", "pivot reports (protein groups; PTM sites, PTM.CollapseKey rows)", "Proteins and PeptideGroups exports (Abundance columns)",
            "combined_protein.tsv; combined_modified_peptide.tsv", "abundance_protein_MD.tsv; abundance_single-site_MD.tsv (TMT-Integrator)", "report.pg_matrix.tsv; report.pr_matrix.tsv", "any table with identifier and quantity columns"),
  tested_on = c("real export of a combined search (phosphoproteome, 12 paired runs; MaxQuant version not recorded in the exported tables)",
                "real pivot reports (95 paired runs, decimal commas; Spectronaut version not recorded in the exported tables)",
                "example export built from the documented column layout (inst/extdata/formats); not yet a real export",
                "example export built from the documented column layout (inst/extdata/formats); not yet a real export",
                "real TMT-Integrator outputs of the Atg16l1 dataset (FragPipe 22)",
                "example export built from the documented column layout (inst/extdata/formats); not yet a real export",
                "package example dataset"),
  known_limitations = c("multiplicity columns ___1/2/3 expanded, kept (___1) or summed at the user's choice; combined searches list proteome runs in the site table (select the enriched runs with a sample-name pattern); intensities above 2^31 require integer64 = double (fixed in 2.0)",
                        "quantity scale depends on the export (PTM.Quantity may be normalised); decimal commas detected automatically; the site report lists a peptide once per accession (rows merged by merge_redundant_ptm())",
                        "site positions parsed from 'Modifications in Master Proteins'; sample names taken from the 'Abundance: F<n>: Sample' headers; layouts of other PD versions may need the generic importer",
                        "sites located from 'Assigned Modifications' and the FASTA (locate_sites()); MaxLFQ or Intensity columns; multiply modified peptides give one feature per peptidoform",
                        "sites of a multiply phosphorylated peptide quantified by that peptide alone share its values; ratio-to-reference scale",
                        "precursor-level table: sites located from the UniMod-annotated sequence and the FASTA; run names cleaned from file paths; no localisation probability unless the site report is used",
                        "no site positions unless provided; no flag filtering"))
wbt(list(importers = fread("results/importers_table.tsv"), versions_and_limitations = lim), "Table_S3_importers.xlsx",
    c(Content = "Columns read by DiffPTM in the outputs of each software (regular expressions for quantity columns; the capture group gives the sample name).",
      versions_and_limitations = "For each importer: files read, the exports it was tested on (real exports or example files built from the documented layout) and known limitations. Input layouts change between software versions; an importer recognises a file by its column names and falls back to the generic importer otherwise."))
for (ds in c("atg16l1")) {
  f <- file.path("results/real", paste0(ds, "_results.rds")); if (!file.exists(f)) next
  z <- readRDS(f)
  keep <- intersect(c("feature_id", "analysis", "contrast", "method", "log2FC", "se", "statistic", "pvalue", "adj_pvalue"), names(z$res))
  # 4 significant digits keep the files small enough to download (values are unchanged at that precision)
  rnd <- function(d) { d <- as.data.table(d); for (j in names(d)) if (is.double(d[[j]])) set(d, j = j, value = signif(d[[j]], 4)); d }
  res <- z$res[, ..keep][!is.na(pvalue)]
  sheets <- lapply(list(results = res, discordance = z$disc, within_sample_rho = z$rho, calls = z$calls, runtime = z$runtime), rnd)
  file <- "Table_S5_atg16l1_results.xlsx"
  wbt(sheets, file, c(Content = paste("Results of every strategy on the", ds, "dataset (usage at FDR 5 %, no imputation)."), cols,
                      discordance = "detection-profile discordance per site and condition (raw detection, before any processing)",
                      within_sample_rho = "Pearson correlation of within-condition-centred site and protein log2 intensities, per site"))
}
