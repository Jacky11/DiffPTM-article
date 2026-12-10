"""Build the Excel Tables S1-S4 and S6-S8 of the JPR submission, in the numbering of the article, from the TSV dumps of the
earlier tables (dump/<old number>/<sheet>.tsv, made by dump_sheets.py) and from the environment A results.
Usage: python3 build_jpr_tables.py <dump folder> <atg16l1 table folder> <main-grid MSstatsPTM folder> <out folder>"""
import sys, os, csv, math, re
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font

DUMP, ATG, MG, OUT = sys.argv[1:5]
WANT = set(sys.argv[5].split(",")) if len(sys.argv) > 5 else None
want = lambda t: WANT is None or t in WANT
os.makedirs(OUT, exist_ok=True)
csv.field_size_limit(10**9)
BOLD = Font(bold=True)


def num(v, sig=None):
    if v == "" or v is None:
        return None
    if v in ("TRUE", "True"):
        return True
    if v in ("FALSE", "False"):
        return False
    try:
        if re.fullmatch(r"-?\d+", v):
            i = int(v)
            return i if abs(i) < 10**15 else v
        f = float(v)
    except ValueError:
        return v
    if math.isnan(f) or math.isinf(f):
        return None
    if sig and f != 0:
        f = float(f"{f:.{sig}g}")
    return f


def add_rows(wb, title, rows, sig=None, sig_cols=None):
    ws = wb.create_sheet(title)
    n = 0
    header = None
    for k, row in enumerate(rows):
        if k == 0:
            header = row
            cells = []
            for v in row:
                c = WriteOnlyCell(ws, value=v); c.font = BOLD; cells.append(c)
            ws.append(cells)
        else:
            out = []
            for j, v in enumerate(row):
                s = sig
                if sig_cols and header and j < len(header) and header[j] in sig_cols:
                    s = sig_cols[header[j]]
                out.append(num(v, s) if isinstance(v, str) else v)
            ws.append(out)
        n += 1
    return n - 1


def tsv(path):
    with open(path, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            yield row


def readme(wb, rows):
    ws = wb.create_sheet("README")
    ws.column_dimensions["A"].width = 34
    ws.column_dimensions["B"].width = 150
    for k, r in enumerate(rows):
        if k == 0:
            cells = []
            for v in r:
                c = WriteOnlyCell(ws, value=v); c.font = BOLD; cells.append(c)
            ws.append(cells)
        else:
            ws.append(list(r))


def clean(text):
    """Remove the references to the numbering of the earlier submission (notes, figures, scripts)."""
    for _ in range(2):
        text = re.sub(r"\s*\((?:[^()]|\([^()]*\))*(?:Supplementary Note|Fig\. |Figure |scripts/|Table 3)(?:[^()]|\([^()]*\))*\)", "", text)
    text = re.sub(r"\s+", " ", text).strip()
    return text


def save(wb, name):
    p = os.path.join(OUT, name)
    wb.save(p)
    print("written", p, os.path.getsize(p) // 1024, "KB", flush=True)


SEVEN = ("per_site = per-site model (single model, fixed sample effect, DiffPTM default); consensus = consensus model "
         "(single model, random sample effect with one correlation for all sites, complete pairs); unpaired_complete_pairs = "
         "unpaired single model on complete pairs; MSstatsPTM = MSstatsPTM 2.16.0 (model-then-correct); prophosqua_model_first = "
         "prophosqua model-first analysis (model-then-correct); msqrob2PTM = msqrob2PTM with msqrob2 1.22.0 (correct-then-model); "
         "prophosqua_correct_first = prophosqua correct-first analysis (correct-then-model)")

# ---------------------------------------------------------------- Table S1
if want("S1"):
    wb = Workbook(write_only=True)
    readme(wb, [
        ("item", "description"),
        ("Content", "Main simulation benchmark: one row per simulated dataset, analysis, imputation, tested quantity and nominal FDR."),
        ("Grid", "3 or 5 samples per condition x missing PTM values 10, 20 or 40 % (protein rate half of it) x share missing completely at random 1, 0.5 or 0.2 x within-sample correlation rho_bio 0, 0.5 or 0.9 x seeds 1-10 = 540 datasets. MSstatsPTM on the site and protein summaries: seeds 1-3 everywhere and 1-10 at 20 % missing values (288 datasets). MSstatsPTM complete workflow from the feature-level data: seeds 1-3 (162 datasets)."),
        ("method", "limma_fixed = per-site model (single model, fixed sample effect, DiffPTM default); limma = consensus model (single model, random sample effect, complete pairs); limma_allobs = consensus model on every observed value; limma_unpaired = unpaired single model on every observed value; limma_weighted = single model with weights (exploratory, not discussed); msqrob2ptm = msqrob2PTM on the same summaries; msstatsptm = MSstatsPTM on the same summaries; msstatsptm_native = MSstatsPTM complete workflow from the feature-level data; no_correction = site abundance test without correction for the protein."),
        ("imputation", "none (used in the article), mle or slsa (imp4p), aft (MSstats)."),
        ("analysis", "protein_DPA = protein abundance; ptm_DPA = site abundance; ptm_DPU = usage (site change corrected for the protein change)."),
        ("Software", "R 4.3.3 with limma 4.0.0, msqrob2 1.22.0 and MSstatsPTM 2.16.0 (Table S8)."),
        ("metrics", "Performance metrics per dataset. observed_fdr = false discovery proportion FP/(TP + FP) (empty when nothing is called; counted as 0 in every mean reported in the article, see sheet zero_call_summary); FNR, FPR, sensitivity, specificity, precision, accuracy, F1, MCC; auc, pauc (FPR <= 0.05), pr_auc; null_ks = Kolmogorov-Smirnov distance of the null p-values to the uniform distribution; ci_coverage = coverage of the 95 % confidence intervals; fc_bias, fc_rmse, fc_rmse_null = bias and root mean square error of the estimates."),
        ("by_class", "Share of sites called per truth class (null, protein_driven, usage_driven, compensated; for proteins: changed or unchanged)."),
        ("fdp_curve", "False discovery proportion as a function of the nominal FDR (0.1 to 20 %)."),
        ("runtime", "Computing time per analysis and dataset (seconds; parallel runs, depends on the load of the computer)."),
        ("fdp_distribution_summary", "Per analysis, samples per condition, missing rate and rho_bio (usage, nominal 5 %, no imputation): mean, SD, 95 % CI, median and 10th and 90th percentiles of the per-dataset FDP, share of datasets with FDP above 0.05 and 0.10, median, minimum and maximum number of calls, median TP and FP, mean sensitivity."),
        ("fdp_bootstrap_ci", "Mean FDP with bootstrap (2,000 resamples of datasets) and normal-approximation 95 % confidence intervals, 20 % missing values."),
        ("zero_call_summary", "Per entry (20 % missing values, no imputation): datasets, datasets without calls, mean FDP with and without them, median and 10th and 90th percentiles of the FDP, sites tested, median calls, mean sensitivity."),
        ("Scripts", "inst/benchmark/run_simulation_v2.R of the DiffPTM package."),
    ])
    for s in ["metrics", "by_class", "fdp_curve", "runtime", "fdp_distribution_summary", "fdp_bootstrap_ci", "zero_call_summary"]:
        print("S1", s, add_rows(wb, s, tsv(f"{DUMP}/S1/{s}.tsv")), flush=True)
    save(wb, "Table_S1_simulations.xlsx")

# ---------------------------------------------------------------- Table S2
if want("S2"):
    wb = Workbook(write_only=True)
    readme(wb, [
        ("item", "description"),
        ("Content", "Ubiquitin spike-in of MSstatsPTM (MassIVE.quant reanalysis container RMSV000000669 of MSV000088971; doi:10.25345/C55H7BV9K): usage results of each analysis on the harmonised site and protein summaries, no imputation (Supplementary Note 4)."),
        ("Truth", "Heavy spiked sites change by the design value of each contrast. Light human sites are scored as unchanged, and their call rate is reported as a background rate, not as an FDP (Supplementary Note 4)."),
        ("method", "limma_fixed = per-site model (DiffPTM default); limma = consensus model on complete pairs; limma_allobs = consensus model on every observed value; limma_unpaired = unpaired single model on every observed value; msqrob2ptm = msqrob2PTM; msstatsptm = MSstatsPTM run by DiffPTM; msstatsptm_published = model published with the dataset; no_correction = site abundance without correction for the protein. The unpaired model on complete pairs and the two analyses of prophosqua, which complete the seven analyses of Table 2, are in Table S12 (sheets spikein, spikein_by_contrast and spikein_unpaired_complete_pairs)."),
        ("Software", "R 4.3.3 with the Bioconductor 3.24 releases (limma 4.0.0, msqrob2 1.22.0, MSstatsPTM 2.16.0 with MSstats 4.22.0; Table S8)."),
        ("overall", "All contrasts pooled, nominal FDR 1 and 5 %; background_rate = share of the light sites called."),
        ("by_contrast", "One row per contrast."),
        ("usage_results", "One row per site, contrast and method: feature_id (protein accession and modified residue), contrast (first versus second mixture, log2FC = first minus second), log2FC, se, statistic, pvalue, adj_pvalue (Benjamini-Hochberg over the sites tested by the method in the contrast), heavy_spiked_site, design_log2FC (design value used for scoring, 0 for light sites). Sites not tested by a method are omitted. Numbers rounded to 4 significant digits."),
    ])
    for s in ["overall", "by_contrast"]:
        print("S2", s, add_rows(wb, s, tsv(f"{DUMP}/S2/{s}.tsv")))
    print("S2 usage_results", add_rows(wb, "usage_results", tsv(f"{DUMP}/S4/usage_results.tsv")), flush=True)
    save(wb, "Table_S2_spikein.xlsx")

# ---------------------------------------------------------------- Table S3
if want("S3"):
    wb = Workbook(write_only=True)
    readme(wb, [
        ("item", "description"),
        ("Content", "Columns read by DiffPTM in the outputs of each software (regular expressions for the quantity columns; the capture group gives the sample name)."),
        ("importers", "One row per software and table: columns read."),
        ("versions_and_limitations", "For each importer: files read, the exports it was tested on (real exports, or example files built from the documented layout) and known limitations. Input layouts change between software versions. An importer recognises a file by its column names and falls back to the generic importer otherwise."),
    ])
    for s in ["importers", "versions_and_limitations"]:
        print("S3", s, add_rows(wb, s, tsv(f"{DUMP}/S3/{s}.tsv")))
    save(wb, "Table_S3_importers.xlsx")

# ---------------------------------------------------------------- Table S4
if want("S4"):
    wb = Workbook(write_only=True)
    readme(wb, [
        ("item", "description"),
        ("Content", "Atg16l1 phosphoproteome (MassIVE MSV000085565; FragPipe outputs of Dittmann et al.): 21,770 phosphosites and 9,180 proteins in 22 TMT channels from two mixtures (Supplementary Note 4). Four contrasts: KO_vs_WT_Uninfect, KO_vs_WT_Early, KO_vs_WT_Late (Atg16l1 cKO versus wild type, uninfected or at early or late infection) and Late_vs_Uninfect_WT (wild type, late infection versus uninfected); log2FC = first minus second."),
        ("Software", "Every result of this table was computed in the software environment of the article: R 4.3.3, limma 4.0.0, msqrob2 1.22.0, MSstatsPTM 2.16.0 with MSstats 4.22.0 and MSstatsTMT 2.22.0, prolfqua 1.9.5 with the functions of prophosqua 0.3.0 (Table S8). The TMT mixture enters every analysis."),
        ("analysis", SEVEN + "."),
        ("usage_seven_analyses", "Usage results of the seven analyses, every site tested by each analysis, four contrasts. adj_pvalue = Benjamini-Hochberg over the sites tested by the analysis in the contrast. df = degrees of freedom of the test. For prophosqua_correct_first: estimate_type (fit on observed values, or refit with missing values at a limit of detection) and n_protein_imputed. MSstatsPTM was run on blocks of 4,000 sites with the proteins they map to, to limit memory. p-values have 6 significant digits, the other numbers 4."),
        ("calls_common_sites", "Calls at a nominal 5 % FDR on the 8,261 sites quantified in both mixtures and tested by every analysis, Benjamini-Hochberg adjustment recomputed over these sites in each contrast (Table 2 gives the early and late contrasts)."),
        ("late_common_sites", "The 8,261 common sites in the contrast KO_vs_WT_Late, one row per site and analysis: estimate, standard error, degrees of freedom, p-value and p-value adjusted over the common sites."),
        ("late_common_summary", "Per analysis, contrast KO_vs_WT_Late, common sites: calls at 5 %, largest p-value called, quartiles of the standard error and of the degrees of freedom."),
        ("abundance_single_model", "Protein abundance (protein_DPA) and site abundance (ptm_DPA) results of the single model (limma, DiffPTM defaults), four contrasts; adj_pvalue over the features tested in the contrast."),
        ("within_sample_rho", "Per site: Pearson correlation between the site and protein log2 intensities after centring within each condition."),
        ("discordance", "Detection-profile discordance between a site and its protein per condition (raw detection, before any processing)."),
        ("design", "Channel, TMT mixture, genotype, infection, replicate and condition; in_protein_assay = channel present in the protein assay."),
        ("channels_per_condition", "Number of channels per condition and mixture."),
        ("sites_per_protein", "Number of quantified proteins by number of matched sites."),
    ])
    sig_p = {"pvalue": 6, "adj_pvalue": 6}
    print("S4 usage", add_rows(wb, "usage_seven_analyses", tsv(f"{ATG}/usage_seven_analyses.tsv"), sig=4, sig_cols=sig_p), flush=True)
    print("S4 calls", add_rows(wb, "calls_common_sites", tsv(f"{ATG}/calls_common_sites.tsv")))
    print("S4 late", add_rows(wb, "late_common_sites", tsv(f"{ATG}/late_common_sites.tsv"), sig=4, sig_cols=sig_p))
    print("S4 late summary", add_rows(wb, "late_common_summary", tsv(f"{ATG}/late_common_summary.tsv"), sig=4))
    print("S4 abundance", add_rows(wb, "abundance_single_model", tsv(f"{ATG}/abundance_single_model.tsv"), sig=4, sig_cols=sig_p), flush=True)
    for s in ["within_sample_rho", "discordance"]:
        print("S4", s, add_rows(wb, s, tsv(f"{DUMP}/S5/{s}.tsv")))
    for s in ["design", "channels_per_condition", "sites_per_protein"]:
        print("S4", s, add_rows(wb, s, tsv(f"{DUMP}/S11/{s}.tsv")))
    save(wb, "Table_S4_atg16l1.xlsx")

# ---------------------------------------------------------------- Table S6
if want("S6"):
    old = [r[0] for r in tsv(f"{DUMP}/S8/README.tsv") if r and r[0]]
    drop6 = {"normalisation_rule_dev", "normalisation_rule_dev_summary"}
    desc6 = {
        "factorial_summary": "Pairing and moderation separated: the limma single model fitted without pairing, with a fixed sample effect and with a consensus correlation, with and without moderation; means per setting.",
        "factorial": "The same, one row per dataset, arm, tested quantity and nominal FDR.",
        "beta": "Unit protein coefficient: true protein coefficient beta from 0.6 to 1.5, first five datasets per point (beta20_* have 20).",
        "het_rho": "Within-sample correlation heterogeneous between sites.",
        "filter": "Feature filter: with and without the filter on observed values.",
        "sensitivity_all": "One row per dataset, part (beta, het_rho, filter), analysis, tested quantity and nominal FDR.",
        "realised_missingness": "Share of missing values per setting, before and after summarisation and filtering.",
        "sensitivity_complete_pairs": "Sensitivity analyses restricted to complete pairs, one row per dataset.",
        "mechanism_summary": "Why the consensus model on every observed value exceeds its nominal level: per-site model, consensus model on every observed value (consensus) and on complete pairs (consensus_complete) and unpaired model; mean FDP and sensitivity per setting.",
        "mechanism_strata": "The same, by stratum of sites (complete pairs or not): share of p-values below 0.01 and of calls at 5 %.",
        "two_replicates": "Two samples per condition: sensitivity, mean FDP and calls per analysis and rho_bio.",
        "scenarios": "Further scenarios, summary per scenario, design and analysis: batch effect, sites clustered on proteins, heterogeneous variances, loading differences between conditions (loading_none, loading_normalised, loading_global), outlying site values (2 and 5 %), correlation differing between conditions, unbalanced design (3 vs 5) and unbalanced missingness.",
        "scenarios_per_dataset": "The same, one row per dataset.",
        "realistic_variances": "Variance structures different from site to site: mean FDP (with bootstrap intervals) and sensitivity per structure, samples per condition, rho_bio and analysis.",
        "realistic_variances_df": "The same: median total degrees of freedom per structure and analysis.",
        "variance_ratio_diagnostics": "Real datasets: within-sample correlation, variance ratio between site and protein and prior degrees of freedom.",
        "rho_simulated_vs_observed": "Simulated within-sample correlation against the correlation measured on the simulated data.",
        "rho_observed_per_dataset": "The same, per dataset.",
        "global_shift_summary": "Shift of every site of one condition and the two centrings (Supplementary Note 5): summary.",
        "global_shift_per_dataset": "The same, per dataset.",
    }
    rows6 = [("sheet", "description"),
             ("Content", "Sensitivity analyses and additional simulations of Supplementary Notes 3 and 5, one sheet per analysis. Software: R 4.3.3 with the Bioconductor 3.24 releases (Table S8)."),
             ("Analyses", "per-site model = limma_fixed or per_site; consensus model = limma or consensus; unpaired model = limma_unpaired or unpaired; msqrob2ptm or msqrob2PTM = msqrob2PTM on the same summaries.")]
    listed = set()
    for line in old[1:]:
        m = re.match(r"([A-Za-z0-9_*]+(?:\s*/\s*[A-Za-z0-9_*]+)*)\s*:\s*(.*)", line)
        if not m:
            continue
        names, d = m.group(1), clean(m.group(2))
        if names.startswith("normalisation_rule"):
            d = ("evaluation of the rule of normalisation_diagnostics() (Supplementary Note 5): _val = rule, seeds 11-20 (choices per setting); "
                 "_val_summary = FDP and sensitivity per normalisation; _val_data = one row per dataset and normalisation, with the diagnostic values; "
                 "_extension = seeds 21-30, two further settings; _real = diagnostic on the real data.")
            names = "normalisation_rule_val / _val_summary / _val_data / _extension / _real"
        if names.startswith("factorial"):
            continue
        if names.startswith("beta / het_rho"):
            continue
        rows6.append((names, d))
        listed.update(re.findall(r"[A-Za-z0-9_]+", names))
    sheets6 = [r[0] for r in tsv(f"{DUMP}/S8.log")] if False else None
    order6 = [l.split()[0] for l in open(f"{DUMP}/S8.log") if l.strip()]
    for s in order6:
        if s in desc6:
            rows6.append((s, desc6[s]))
    rows6 += [("spread_summary / spread_per_dataset", "Correlation drawn for each site (rho_bio ~ N(m, 0.4), m = 0 or 0.2), two variance structures, 3 to 5 samples: per-site, consensus and unpaired models and msqrob2PTM, with the share of true changes tested (Supplementary Note 3)."),
              ("small_changes_summary / small_changes_per_dataset", "Smaller and fewer changes (|log2 FC| 0.25 to 1, half as many changed sites), same analyses and designs (Supplementary Note 3).")]
    wb = Workbook(write_only=True)
    readme(wb, rows6)
    for s in order6:
        if s == "README" or s in drop6:
            continue
        print("S6", s, add_rows(wb, s, tsv(f"{DUMP}/S8/{s}.tsv")), flush=True)
    EXTRA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra")
    for s6, d6 in [("spread_summary", "Correlation drawn for each site, rho_bio ~ N(m, 0.4) bounded at +-0.9, m = 0 or 0.2; structures hetero (sd_heterogeneity 1) and site_var_hetero (site SD factor 2.5, sd_heterogeneity 0.5); 3, 4 and 5 samples; 20 % missing PTM values; 10 datasets per setting. Per analysis: mean FDP and its SD, sensitivity, calls, share of the true usage changes tested and sensitivity among them, median and quartiles of the per-site effective correlation, share below 0, pairing threshold."),
                   ("spread_per_dataset", "The same, one row per dataset and analysis."),
                   ("small_changes_summary", "Smaller and fewer changes: |log2 FC| ~ U(0.25, 1), 5 % protein-driven, 5 % usage-driven and 2.5 % compensated sites, rho_bio = 0.2; same structures, sample sizes and columns as spread_summary."),
                   ("small_changes_per_dataset", "The same, one row per dataset and analysis.")]:
        f6 = os.path.join(EXTRA, s6 + ".tsv")
        if os.path.exists(f6):
            print("S6", s6, add_rows(wb, s6, tsv(f6)), flush=True)
    save(wb, "Table_S6_sensitivity_simulations.xlsx")

# ---------------------------------------------------------------- Table S7
if want("S7"):
    drop7 = {"null_splits_summary", "null_splits_per_comparison", "current_releases_summary", "current_releases_by_n", "versions_3.18_vs_3.24",
             "current_releases_paired", "current_releases_datasets", "msstatsptm_versions", "atg16l1_current_releases"}
    rows7 = [("sheet", "description"),
             ("Content", "Additional checks of Supplementary Notes 1, 3, 4 and 5: numerical checks of the theory, simulation from real residuals, mechanisms and real-data checks. Software: R 4.3.3 with the package versions of Table S8.")]
    order7 = [l.split()[0] for l in open(f"{DUMP}/S15.log") if l.strip()]
    for r in list(tsv(f"{DUMP}/S15/README.tsv"))[1:]:
        if len(r) >= 3 and r[0] and r[0] not in drop7:
            rows7.append((r[0], clean(r[2])))
    rows7.append(("df_check_moderated", "Moderated analogue of Figure 2C: null sites, complete pairs, r = 0, protein variances drawn from a scaled inverse chi-squared distribution with d0 = 4, site variance k times the protein's (k fixed or log-normal over sites), variances moderated by limma::squeezeVar; rejection rate over the nominal level at p < 0.05, 0.01 and 0.001 for the paired (per-site) and pooled (unpaired) tests, and the estimated prior degrees of freedom; 400,000 sites per row (Supplementary Note 1)."))
    rows7.append(("r_normalisation", "Median and quartiles of the per-site effective correlation, share below 0, median Pearson correlation and median variance ratio under several normalisations: yeast (global median, per-condition median, none), rat (MoTrPAC normalisation as analysed, and with a further global median centring), Atg16l1 (global median as analysed, per-condition median) (Supplementary Note 4)."))
    rows7.append(("atg16l1_flow", "Atg16l1: sites, sites matched to a quantified protein, sites with site and protein values in both TMT mixtures, and the common set tested by the seven analyses in every contrast."))
    wb = Workbook(write_only=True)
    readme(wb, rows7)
    for s in order7:
        if s == "README" or s in drop7:
            continue
        print("S7", s, add_rows(wb, s, tsv(f"{DUMP}/S15/{s}.tsv")), flush=True)
    EXTRA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra")
    for s7 in ["df_check_moderated", "r_normalisation", "atg16l1_flow"]:
        f7 = os.path.join(EXTRA, s7 + ".tsv")
        if os.path.exists(f7):
            print("S7", s7, add_rows(wb, s7, tsv(f7)), flush=True)
    save(wb, "Table_S7_additional_checks.xlsx")

