# Yeast data (Berg et al.; DIA-NN reports of the phosphopeptide-enriched and of the total fractions, PRIDE PXD068388 and
# PXD068392, as redistributed at Zenodo, doi:10.5281/zenodo.20414816): from the two DIA-NN reports to the three tables
# read by DiffPTM (generic format).
#   proteins : MaxLFQ intensity of each protein group (PG.MaxLFQ), precursor and protein-group q-values <= 0.01
#   sites    : precursors with exactly one phosphate, precursor, protein-group and peptidoform q-values <= 0.01, and a
#              localisation confidence (PTM.Site.Confidence) >= 0.75 in at least one run; normalised precursor intensities
#              summed per site and run. The position is read in Protein.Sites (first protein of the group); peptides
#              found at several positions of their protein are left out.
#   Contaminant entries (cRAP) are removed. The two fractions of a replicate are paired by strain and replicate number.
# Usage: Rscript scripts/yeast_prepare.R <folder with the two parquet reports> [output folder, default data_yeast]
suppressPackageStartupMessages({ library(arrow); library(data.table) })
args <- commandArgs(TRUE); src <- args[1]; out <- if (length(args) > 1) args[2] else "data_yeast"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
sample_of <- function(run) sub("^.*_(Ctrl|ProAla|ArgSer|ProSer)_([0-9]+)_.*$", "\\1_\\2", run)
# ---- proteins ---------------------------------------------------------------------------------------------------------------
pr <- as.data.table(read_parquet(file.path(src, "WholeProteome_DIANNreport.parquet"), col_select = c("Run", "Protein.Group", "Genes", "PG.MaxLFQ", "Q.Value", "PG.Q.Value")))
pr <- pr[Q.Value <= 0.01 & PG.Q.Value <= 0.01 & !grepl("cRAP", Protein.Group) & !is.na(PG.MaxLFQ) & PG.MaxLFQ > 0]
pr[, sample := sample_of(Run)]
P <- dcast(unique(pr[, .(Protein.Group, sample, PG.MaxLFQ)]), Protein.Group ~ sample, value.var = "PG.MaxLFQ", fun.aggregate = max)
for (j in setdiff(names(P), "Protein.Group")) set(P, which(!is.finite(P[[j]])), j, NA_real_)
gene <- pr[, .(gene = Genes[1]), by = Protein.Group]
samples <- sort(setdiff(names(P), "Protein.Group"))
prot <- data.table(protein_id = P$Protein.Group, gene = gene$gene[match(P$Protein.Group, gene$Protein.Group)], P[, ..samples])
setnames(prot, samples, paste0("intensity_", samples)); fwrite(prot, file.path(out, "protein.tsv"), sep = "\t", na = "NA")
# ---- sites ------------------------------------------------------------------------------------------------------------------
ph <- as.data.table(read_parquet(file.path(src, "Phosphoproteome_DIANNreport.parquet"), col_select = c("Run", "Precursor.Id", "Modified.Sequence", "Stripped.Sequence", "Protein.Group", "Genes",
                                 "Precursor.Normalised", "Q.Value", "PG.Q.Value", "Peptidoform.Q.Value", "PTM.Site.Confidence", "Protein.Sites")))
ph[, n_phospho := lengths(regmatches(Modified.Sequence, gregexpr("UniMod:21", Modified.Sequence, fixed = TRUE)))]
ph <- ph[n_phospho == 1 & Q.Value <= 0.01 & PG.Q.Value <= 0.01 & Peptidoform.Q.Value <= 0.01 & !grepl("cRAP", Protein.Group) & !is.na(Precursor.Normalised) & Precursor.Normalised > 0]
ph <- ph[Precursor.Id %in% ph[PTM.Site.Confidence >= 0.75, unique(Precursor.Id)]]                             # localised in at least one run
mods <- regmatches(ph$Modified.Sequence, gregexpr("UniMod:[0-9]+", ph$Modified.Sequence))                  # the modifications of the precursor, in sequence order
k <- vapply(mods, function(m) which(m == "UniMod:21")[1], 1L)                                             # rank of the phosphate among them
first <- strsplit(sub("^\\[[^:]*:([^]]*)\\].*$", "\\1", ph$Protein.Sites), ",", fixed = TRUE)             # modified residues of the first protein
ph[, site := mapply(function(s, i) if (i <= length(s)) s[i] else NA_character_, first, k)]
ph <- ph[!is.na(site) & substr(site, 1, 1) %in% c("S", "T", "Y") & !grepl("],[", Protein.Sites, fixed = TRUE)]      # a peptide found at several positions of its protein has no single site
ph[, `:=`(feature_id = paste0(Protein.Group, "_", site), sample = sample_of(Run))]
S <- dcast(ph[, .(x = sum(Precursor.Normalised)), by = .(feature_id, sample)], feature_id ~ sample, value.var = "x")
meta <- ph[, .(protein_ids = Protein.Group[1], gene = Genes[1], stripped_sequence = Stripped.Sequence[1], modified_sequence = Modified.Sequence[1], residue = substr(site[1], 1, 1),
               position = as.integer(substring(site[1], 2)), localization_prob = max(PTM.Site.Confidence, na.rm = TRUE), ptm_type = "Phospho"), by = feature_id]
stopifnot(identical(sort(setdiff(names(S), "feature_id")), samples))
ptm <- cbind(meta[match(S$feature_id, feature_id)], S[, ..samples]); setnames(ptm, samples, paste0("intensity_", samples)); fwrite(ptm, file.path(out, "ptm.tsv"), sep = "\t", na = "NA")
fwrite(data.table(sample = samples, condition = sub("_[0-9]+$", "", samples)), file.path(out, "annotation.tsv"), sep = "\t")
cat(sprintf("proteins: %d groups, %.1f %% missing values\nsites: %d on %d protein groups, %.1f %% missing values\n", nrow(prot), 100 * mean(is.na(as.matrix(prot[, -(1:2)]))),
            nrow(ptm), uniqueN(ptm$protein_ids), 100 * mean(is.na(as.matrix(S[, ..samples])))))
