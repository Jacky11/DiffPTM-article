# Rat study (MoTrPAC endurance training, R package MotrpacRatTraining6moData 2.0.0, https://github.com/MoTrPAC/MotrpacRatTraining6moData):
# from the normalised sample-level tables of the package to one DiffPTM experiment per modification and tissue (11 datasets).
#   values   : log2 ratios to the reference channel of each TMT mixture, median-centred and scaled per sample by the
#              consortium; used as they are (no further normalisation, no mixture term)
#   sites    : features with exactly one modified residue (feature_ID <RefSeq accession>_<residue><position><letter>)
#              whose protein is quantified
#   proteins : the total-proteome table of the same tissue, restricted to the proteins that carry at least one of these
#              sites; a site is matched to the protein of the same accession
#   animals  : those present in both tables (same vial label); condition = sex and training group (F_SED ... M_8W)
# Usage, from the folder that contains scripts/:
#   Rscript scripts/motrpac_prepare.R <DiffPTM package> <folder "data" of the MotrpacRatTraining6moData sources>
# Outputs: data_motrpac/<dataset>/{ptm.tsv, protein.tsv, annotation.tsv}, results/motrpac/experiments/<dataset>.rds (sites
# matched to their proteins) and results/motrpac/motrpac_datasets.tsv (the sheet "datasets" of Table S11).
suppressPackageStartupMessages(library(data.table)); args <- commandArgs(TRUE); pkg <- args[1]; D <- args[2]
suppressMessages(devtools::load_all(pkg, quiet = TRUE)); q <- function(e) suppressWarnings(suppressMessages(e))
ld <- function(n) { e <- new.env(); load(file.path(D, paste0(n, ".rda")), envir = e); get(n, envir = e) }
pheno <- ld("PHENO"); grp <- c(control = "SED", `1w` = "1W", `2w` = "2W", `4w` = "4W", `8w` = "8W")
sets <- rbind(data.frame(assay = "PHOSPHO", tissue = c("CORTEX", "HEART", "KIDNEY", "LIVER", "LUNG", "SKMGN", "WATSC")), data.frame(assay = "ACETYL", tissue = c("HEART", "LIVER")), data.frame(assay = "UBIQ", tissue = c("HEART", "LIVER")))
dir.create("results/motrpac/experiments", recursive = TRUE, showWarnings = FALSE)
info <- rbindlist(lapply(seq_len(nrow(sets)), function(i) { a <- sets$assay[i]; ti <- sets$tissue[i]; name <- paste(a, ti, sep = "_")
  S <- ld(paste0(name, "_NORM_DATA")); P <- ld(paste0("PROT_", ti, "_NORM_DATA")); meta <- ld(paste0(a, "_META")); meta <- meta[meta$tissue == ti, ]
  vs <- setdiff(names(S), c("feature", "feature_ID", "tissue", "assay")); vp <- setdiff(names(P), c("feature", "feature_ID", "tissue", "assay"))
  v <- vs[vs %in% vp]; ph <- pheno[match(v, pheno$viallabel), ]                       # the same vial was used for both fractions; order of the site table
  ann <- data.frame(sample = paste0("V", v), condition = paste0(toupper(substr(ph$sex, 1, 1)), "_", grp[as.character(ph$group)]), stringsAsFactors = FALSE)
  single <- grepl("_[A-Z][0-9]+[a-z]$", S$feature_ID); has <- sub("_[^_]*$", "", S$feature_ID) %in% P$feature_ID
  n_single <- sum(single); keep <- single & has                                          # sites with one modified residue and a quantified protein
  Q <- as.matrix(S[keep, v]); dimnames(Q) <- list(S$feature_ID[keep], ann$sample)
  acc <- sub("_[^_]*$", "", rownames(Q)); site <- sub("^.*_", "", rownames(Q))
  M <- as.matrix(P[P$feature_ID %in% acc, v]); dimnames(M) <- list(P$feature_ID[P$feature_ID %in% acc], ann$sample)      # proteins that carry at least one of these sites
  prot <- new_assay(M, data.frame(feature_id = rownames(M), protein_ids = rownames(M), gene = NA_character_, stringsAsFactors = FALSE))
  ptm <- new_assay(Q, data.frame(feature_id = rownames(Q), protein_ids = acc, stripped_sequence = NA_character_, modified_sequence = NA_character_, residue = substr(site, 1, 1),
                                 position = gsub("[^0-9]", "", site), localization_prob = NA_real_, ptm_type = c(PHOSPHO = "Phospho", ACETYL = "Acetyl", UBIQ = "GlyGly")[[a]], stringsAsFactors = FALSE))
  an <- make_annotation(ann$sample, ann$condition); x <- q(match_ptm_to_protein(new_ptm_experiment(prot, ptm, annotation = list(protein = an, ptm = an)), "id"))
  saveRDS(x, file.path("results/motrpac/experiments", paste0(name, ".rds")))
  dir.create(file.path("data_motrpac", name), recursive = TRUE, showWarnings = FALSE)
  fwrite(data.table(feature_id = rownames(Q), protein_ids = acc, Q), file.path("data_motrpac", name, "ptm.tsv"), sep = "\t", na = "NA")
  fwrite(data.table(protein_id = rownames(M), M), file.path("data_motrpac", name, "protein.tsv"), sep = "\t", na = "NA"); fwrite(ann, file.path("data_motrpac", name, "annotation.tsv"), sep = "\t")
  res <- table(substr(site, 1, 1))
  data.table(assay = a, tissue = ti, samples = nrow(ann), females = sum(substr(ann$condition, 1, 1) == "F"), males = sum(substr(ann$condition, 1, 1) == "M"), plexes = uniqueN(meta$tmt_plex[as.character(meta$viallabel) %in% v]),
             features = nrow(S), single_site = n_single, single_site_with_protein = nrow(Q), proteins_all = nrow(P), proteins_with_site = nrow(M),
             missing_sites = mean(is.na(Q)), missing_proteins = mean(is.na(M)), residues = paste(names(res), res, collapse = " ")) }))
fwrite(info, "results/motrpac/motrpac_datasets.tsv", sep = "\t"); print(info); cat("site-protein pairs:", sum(info$single_site_with_protein), "\n")
