# Biological dataset 2: Atg16l1 cKO vs WT mouse macrophages, uninfected or infected with Shigella (early,
# late), TMT 11-plex x 2 mixtures (Maculins et al. eLife 2021), FragPipe 22 outputs (Wolski et al.,
# Zenodo 15850771): TMT-Integrator single-site abundances (phospho) and PSM tables (total proteome).
# Channel names encode genotype_state_replicate; replicates 1-2 are in mixture 1, 3-4 in mixture 2.
# Usage: Rscript scripts/real_atg16l1.R <DiffPTM package folder> <PTM_example folder>
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE); pkg <- args[1]; d <- args[2]
suppressMessages(devtools::load_all(pkg, quiet = TRUE))
out <- "results/real"; dir.create(out, showWarnings = FALSE, recursive = TRUE)

# ---- sites: TMT-Integrator abundances (ratio to the virtual reference x reference intensity) ----
s <- fread(file.path(d, "data_ptm/FP_22/abundance_single-site_None.tsv"), data.table = FALSE)
ch <- names(s)[(which(names(s) == "ReferenceIntensity") + 1):ncol(s)]
Q <- as.matrix(s[, ch]); Q[!is.finite(Q) | Q <= 0] <- NA; Q <- log2(Q)
smeta <- data.frame(feature_id = s$Index, protein_ids = s$ProteinID, gene = s$Gene, stripped_sequence = toupper(s$Peptide),
                    modified_sequence = s$Peptide, residue = sub("^.*_([A-Z])\\d+$", "\\1", s$Index),
                    position = sub("^.*_[A-Z](\\d+)$", "\\1", s$Index), localization_prob = s$MaxPepProb, ptm_type = "Phospho")

# ---- proteins: PSM channel intensities, per mixture, log2 ratio to the PSM's mean (virtual reference),
# median over the unique PSMs of a protein, plus the protein's median log2 reference intensity ----
prot_mix <- function(f) {
  p <- fread(f, data.table = FALSE)
  chp <- intersect(ch, names(p))
  p <- p[p$Purity >= 0.5 & p$Probability >= 0.9 & p[["Is Unique"]] %in% c(TRUE, "true", "TRUE"), ]
  M <- as.matrix(p[, chp]); M[!is.finite(M) | M <= 0] <- NA; M <- log2(M)
  ref <- rowMeans(M, na.rm = TRUE); ok <- rowSums(!is.na(M)) >= length(chp) / 2
  M <- M[ok, , drop = FALSE]; ref <- ref[ok]; prot <- p[["Protein ID"]][ok]
  R <- M - ref
  idx <- split(seq_len(nrow(R)), prot)
  ratio <- t(vapply(idx, function(i) apply(R[i, , drop = FALSE], 2, stats::median, na.rm = TRUE), numeric(length(chp))))
  refi <- vapply(idx, function(i) stats::median(ref[i]), 0)
  list(ratio = ratio, ref = refi, n_psm = lengths(idx), gene = p$Gene[ok][match(names(idx), prot)])
}
m1 <- prot_mix(file.path(d, "data_total/FP_22/p1/psm.tsv")); m2 <- prot_mix(file.path(d, "data_total/FP_22/p2/psm.tsv"))
prots <- union(rownames(m1$ratio), rownames(m2$ratio))
P <- matrix(NA_real_, length(prots), length(ch), dimnames = list(prots, ch))
P[rownames(m1$ratio), colnames(m1$ratio)] <- m1$ratio; P[rownames(m2$ratio), colnames(m2$ratio)] <- m2$ratio
refall <- tapply(c(m1$ref, m2$ref), c(names(m1$ref), names(m2$ref)), mean)[prots]
P <- P + as.numeric(refall); P[is.nan(P)] <- NA
gene <- c(m1$gene, m2$gene)[match(prots, c(rownames(m1$ratio), rownames(m2$ratio)))]

# ---- experiment ----
cond <- sub("_\\d+$", "", ch); rep <- as.integer(sub("^.*_", "", ch)); mix <- ifelse(rep <= 2, "1", "2")
ann <- make_annotation(ch, cond, mixture = mix)
x <- new_ptm_experiment(new_assay(P, data.frame(feature_id = prots, protein_ids = prots, gene = gene)),
                        new_assay(Q, smeta), annotation = list(protein = ann, ptm = ann))
x <- filter_min_observed(x, min_n = 2)
x <- normalise(x, method = "global_median")       # TMT channels: same median for every channel (as MSstatsTMT global normalisation)
x <- match_ptm_to_protein(x, "id")
ctr <- data.frame(name = c("KO_vs_WT_Uninfect", "KO_vs_WT_Early", "KO_vs_WT_Late", "Late_vs_Uninfect_WT"),
                  group1 = c("KO_Uninfect", "KO_Early", "KO_Late", "WT_Late"),
                  group2 = c("WT_Uninfect", "WT_Early", "WT_Late", "WT_Uninfect"), stringsAsFactors = FALSE)
cat(sprintf("Atg16l1: %d sites (%d with a quantified protein), %d proteins; %.1f%% / %.1f%% missing\n", nrow(x$ptm$intensity),
            sum(x$ptm$meta$n_matched_protein > 0), nrow(x$protein$intensity), 100 * mean(is.na(x$ptm$intensity)), 100 * mean(is.na(x$protein$intensity))))

tm <- function(expr) { t0 <- Sys.time(); r <- suppressWarnings(suppressMessages(expr)); list(r = r, s = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }
part <- file.path(out, "atg16l1_partial.rds")
if (file.exists(part)) {                                   # resume: the first three strategies are already fitted
  pr <- readRDS(part); runs <- pr$runs; stopifnot(identical(dim(pr$x$ptm$intensity), dim(x$ptm$intensity))); rm(pr)
} else {
  runs <- list(limma = tm(method_limma(x, ctr, pi0_method = "bh", blocking = "random")),   # consensus single model
               limma_unpaired = tm(method_limma(x, ctr, pi0_method = "bh", pair_by_sample = FALSE)),
               msqrob2ptm = tm(method_msqrob2ptm(x, ctr)))
  saveRDS(list(x = x, runs = runs, ctr = ctr), part)
}
invisible(gc())
# MSstatsPTM fits every site and every protein separately, so it can be run on chunks of sites (each with
# the proteins they map to) when memory is limited; the Benjamini-Hochberg adjustment is then redone over
# all sites of each contrast, which gives the same result as a single run.
msstats_chunked <- function(x, ctr, chunk = 4000) {
  n <- nrow(x$ptm$intensity); parts <- split(seq_len(n), ceiling(seq_len(n) / chunk)); out <- list()
  for (k in seq_along(parts)) {
    xi <- x; xi$ptm <- subset_assay(x$ptm, parts[[k]])
    used <- unique(unlist(strsplit(xi$ptm$meta$matched_protein[nzchar(xi$ptm$meta$matched_protein)], ";", fixed = TRUE)))
    xi$protein <- subset_assay(x$protein, x$protein$meta$feature_id %in% used)
    out[[k]] <- as.data.table(suppressWarnings(suppressMessages(method_msstatsptm(xi, ctr, analyses = c("ptm_DPA", "ptm_DPU"), data_type = "TMT"))))
    rm(xi); invisible(gc()); message("MSstatsPTM chunk ", k, "/", length(parts), " done")
  }
  r <- rbindlist(out)
  r[!is.na(pvalue), adj_pvalue := p.adjust(pvalue, "BH"), by = .(analysis, contrast)]
  as.data.frame(r)
}
runs$msstatsptm <- tm(msstats_chunked(x, ctr))
for (k in names(runs)) runs[[k]]$r$method <- k
res <- rbindlist(lapply(runs, function(z) as.data.table(z$r)), fill = TRUE)
runtime <- data.table(method = names(runs), seconds = sapply(runs, `[[`, "s"))

cen <- function(M, g) { for (l in unique(g)) { j <- g == l; M[, j] <- M[, j] - rowMeans(M[, j, drop = FALSE], na.rm = TRUE) }; M }
g <- groups_of(x, "ptm"); Yc <- cen(x$ptm$intensity, g); Pc <- cen(x$ptm$protein_intensity, g)
rho <- data.table(feature_id = rownames(Yc), rho = sapply(seq_len(nrow(Yc)), function(i) {
  ok <- !is.na(Yc[i, ]) & !is.na(Pc[i, ]); if (sum(ok) >= 10) cor(Yc[i, ok], Pc[i, ok]) else NA }))
disc <- as.data.table(detection_discordance(x))
dpu <- res[analysis == "ptm_DPU" & !is.na(pvalue)]
calls <- dpu[, .(tested = .N, called_5pct = sum(adj_pvalue < 0.05, na.rm = TRUE)), by = .(method, contrast)]
cors <- dpu[, { w <- dcast(.SD, feature_id ~ method, value.var = "log2FC"); e <- setdiff(names(w), "feature_id")
  cm <- CJ(a = e, b = e)[a < b]; cm[, r := mapply(function(a, b) cor(w[[a]], w[[b]], use = "complete.obs"), a, b)]; cm }, by = contrast]
saveRDS(list(x = x, res = res, rho = rho, disc = disc, runtime = runtime, calls = calls, cors = cors, ctr = ctr), file.path(out, "atg16l1_results.rds"))
fwrite(res, file.path(out, "atg16l1_all_results.tsv"), sep = "\t")
print(dcast(calls, contrast ~ method, value.var = "called_5pct")); print(dcast(calls, contrast ~ method, value.var = "tested"))
print(cors); print(runtime); print(summary(rho$rho)); print(disc[, .N, by = flag])
