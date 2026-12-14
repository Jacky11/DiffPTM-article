# Supplementary tables for the analyses of scripts/joint_missing_checks.R and scripts/realdata_checks_per_site.R:
#   Table S8  sheets joint_missingness_* and protein_level_*
#   Table S15 sheets atg16l1_centring_sensitivity, atg16l1_centring_by_replication, atg16l1_protein_level,
#             usage_flags_per_site_model (Atg16l1), atg16l1_site_replication
#   Table S16 assumptions examined and not examined (from the table of Supplementary Note 4)
suppressPackageStartupMessages({ library(openxlsx); library(data.table) })
hs <- createStyle(textDecoration = "bold")
put <- function(wb, nm, d) { if (nm %in% names(wb)) removeWorksheet(wb, nm); addWorksheet(wb, nm); writeData(wb, nm, d, headerStyle = hs) }
R14 <- function(f) fread(file.path("results/joint_missing_checks", f))
f <- "source_data/Table_S8_factorial_sensitivity.xlsx"; wb <- loadWorkbook(f)
put(wb, "joint_missingness_summary", R14("joint_missingness_summary.tsv")); put(wb, "joint_missingness_per_dataset", R14("joint_missingness_per_dataset.tsv"))
put(wb, "protein_level_summary", R14("protein_level_summary.tsv")); put(wb, "protein_level_per_dataset", R14("protein_level_per_dataset.tsv"))
put(wb, "atg16l1_sites_per_protein", R14("atg16l1_sites_per_protein.tsv"))
r <- read.xlsx(wb, "README", colNames = FALSE)[[1]]; r <- r[!grepl("^joint_missingness_|^protein_level_|^atg16l1_sites_per_protein", r)]
r <- c(r, "joint_missingness_summary / joint_missingness_per_dataset: a protein and all its sites lost together in a sample, at random (15 % of the protein x sample cells) or with a probability decreasing with the abundance of the protein in the sample, on top of the missing values of the main grid; per-site, consensus and unpaired single models and msqrob2PTM; ptm_missing = fraction of missing site values after summarisation; site_without_protein = fraction of observed site values whose protein is missing (Supplementary Note 4; scripts/joint_missing_checks.R, part joint).",
       "protein_level_summary / protein_level_per_dataset: sites allocated to proteins uniformly or as in the Atg16l1 data (atg16l1_sites_per_protein), with the classes of the sites drawn independently or shared by all the sites of a protein; site-level mean FDP and sensitivity; protein-level FDP and sensitivity of the proteins carrying at least one call (naive_*) and of the screening test of usage_summary() (simes_*: Simes p-value per protein, Benjamini-Hochberg over proteins); a protein is a true positive when one of its tested sites has a true usage change (Supplementary Note 4; scripts/joint_missing_checks.R, part protein).",
       "atg16l1_sites_per_protein: number of quantified proteins of the Atg16l1 data by number of matched sites (the distribution used for the Atg16l1 allocation).")
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", data.frame(r), colNames = FALSE)
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE)
f <- "source_data/Table_S15_additional_checks.xlsx"; wb <- loadWorkbook(f)
new <- list(atg16l1_centring_sensitivity = list(R14("atg16l1_centring_sensitivity.tsv"), "results/joint_missing_checks/atg16l1_centring_sensitivity.tsv",
              "centring_sensitivity() on the Atg16l1 data, per-site model: usage calls per contrast with global centring (used), with per-condition centring, and with both; usage_shift = median change of the usage estimates (scripts/realdata_checks_per_site.R)"),
            atg16l1_centring_by_replication = list(R14("atg16l1_centring_by_replication.tsv"), "results/joint_missing_checks/atg16l1_centring_by_replication.tsv",
              "The same, separately for the sites replicated across the two mixtures and for single-mixture sites"),
            atg16l1_norm_diagnostics = list(R14("atg16l1_normalisation_diagnostics.tsv"), "results/joint_missing_checks/atg16l1_normalisation_diagnostics.tsv",
              "normalisation_diagnostics() on the Atg16l1 data for the four contrasts analysed: shift of the sample medians (t-test, Holm adjustment over the pairs of each assay), median and mode of the fold changes"),
            atg16l1_protein_level = list(R14("atg16l1_protein_level.tsv"), "results/joint_missing_checks/atg16l1_protein_level.tsv",
              "Per contrast: proteins with a tested site, proteins carrying at least one call of the per-site model, proteins called by the protein-level screening test of usage_summary() (Simes, Benjamini-Hochberg over proteins) and proteins in both; over all tested sites and over the sites replicated across mixtures (site-level adjustment recomputed)"),
            usage_flags_per_site_model = list(cbind(dataset = "Atg16l1", R14("atg16l1_usage_counts.tsv")), "results/joint_missing_checks/atg16l1_usage_counts.tsv",
              "usage_summary()$counts of the per-site model on the Atg16l1 data, with the calls resting on fewer than three complete pairs in a group (significant_few_pairs) and the protein-level counts"),
            atg16l1_site_replication = list(R14("atg16l1_site_replication.tsv"), "results/joint_missing_checks/atg16l1_site_replication.tsv",
              "Atg16l1 phosphosites by the TMT mixtures in which they are quantified (Fig. S17B)"))
r <- as.data.table(read.xlsx(wb, "README")); r <- r[!sheet %in% names(new)]
for (nm in names(new)) { put(wb, nm, new[[nm]][[1]]); r <- rbind(r, data.table(sheet = nm, source = new[[nm]][[2]], description = new[[nm]][[3]])) }
removeWorksheet(wb, "README"); addWorksheet(wb, "README"); writeData(wb, "README", r, headerStyle = hs); setColWidths(wb, "README", 1:3, c(32, 50, 120))
worksheetOrder(wb) <- c(length(names(wb)), seq_len(length(names(wb)) - 1)); saveWorkbook(wb, f, overwrite = TRUE)
# S16 from the supplement table
L <- readLines("manuscript/supplement.md"); i <- grep("^\\| Assumption or data feature", L); j <- i; while (grepl("^\\|", L[j + 1])) j <- j + 1
rows <- strsplit(sub("^\\| ?", "", sub(" ?\\|$", "", L[c(i, (i + 2):j)])), " ?\\| ?")
d <- as.data.table(do.call(rbind, rows[-1])); setnames(d, rows[[1]])
wb <- createWorkbook(); addWorksheet(wb, "assumptions"); writeData(wb, "assumptions", d, headerStyle = hs); setColWidths(wb, "assumptions", 1:4, c(70, 14, 34, 70))
saveWorkbook(wb, "source_data/Table_S16_assumptions.xlsx", overwrite = TRUE); cat("S16 rows:", nrow(d), "\n")
