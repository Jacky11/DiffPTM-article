# DiffPTM-article

Scripts and reproduction guide of the article

> Salhi Z, *et al.*, Giai Gianetto Q. DiffPTM: Choosing a Differential PTM Usage Analysis from the
> Site–Protein Correlation. Submitted to the *Journal of Proteome Research* (2026).

The R package itself is at https://github.com/Jacky11/DiffPTM. Every result of the article was obtained with its
release **v0.1.0**. The simulation scripts of the main benchmark are part of the package, in its folder
`inst/benchmark`. This repository holds the other scripts: the additional simulations, the analyses of the
real datasets, the summaries that make the tables, and the figure scripts. The figures and tables of the article are
mapped to their scripts in the index below.

## Contents

| Folder | Content |
|---|---|
| `environment/` | `setup_system.sh` and `build_lib.sh`, which rebuild the R environment of the article; `current_releases_library.tsv`, the sources (repository, branch, commit) of the packages built from source; `sessionInfo.txt`; `library_lock.tsv`, the version, source repository and, for the packages built from source, the commit of each of the 309 R packages of the environment (12 in the analysis library, 297 in the R system library); `input_checksums.tsv`, the SHA-256 checksums of the input files of the four studies |
| `simulations/` | simulations that are not in `inst/benchmark` of the package |
| `real_data/` | spike-in, Atg16l1, yeast and rat analyses |
| `tables/` | from result files to the tables of the article and of the Supporting Information |
| `figures/` | figure scripts of the article (Figures 1 to 7, Figure S2, graphical abstract) |
| `supplement/` | scripts of the supplementary checks, run in successive rounds of analysis (below) |
| `two_variances/` | unpaired test with two moderated variances, 40 datasets per setting for Figures 4 and 6, uncertainty of the real-data checks (below) |
| `additional_checks/` | missing protein values in the simulations, the mechanism of the excess of the Welch test, the scales of the simulated and real data, and the Atg16l1 calls on the sites with complete pairs, a common set of simulated sites, more rat permutations, the sensitivity of the effective correlation to its threshold, and the unpaired model with corrected degrees of freedom on every simulation series and every check on real data (below) |
| `data/` | the processed Atg16l1 experiment read by the Atg16l1 scripts, and the inputs and results of the two checks of prophosqua on its own installation |
| `setup_workdir.sh` | gathers the scripts in the folder layout they expect |

## Environment

All results were obtained with R 4.3.3 on Ubuntu 24.04, with limma 4.0.0, MSstats 4.22.0, MSstatsTMT 2.22.0,
MSstatsPTM 2.16.0 and msqrob2 1.22.0 built from the release branches of Bioconductor 3.24, and with prolfqua 1.9.5
for the two analyses of prophosqua (Table S8 of the article). To rebuild this environment:

```bash
sudo bash environment/setup_system.sh      # R 4.3.3 and the packages provided by Ubuntu 24.04
bash environment/build_lib.sh              # packages of current_releases_library.tsv, at their recorded commits
export DIFFPTM_LIB=$PWD/environment/lib R_LIBS=$PWD/environment/lib   # placed first, so that these versions are used
```

`build_lib.sh` lowers the R requirement of matter and prolfqua from R 4.4 or 4.6 to R 4.3 and adds the base operator
`%||%` of R 4.4 to prolfqua (column `modification` of `current_releases_library.tsv`). No other source is changed.
prophosqua is not installed: the functions of its two statistical steps are copied, with their MIT licence, in
`real_data/prophosqua_functions.R`, `prolfqua_functions.R` and `prophosqua_correct_first_functions.R`. Two
scripts compare them with an unmodified installation of prolfqua and prophosqua (`supplement/prophosqua_official.R`
and `prophosqua_correct_first_official.R`, with their inputs in `data/prophosqua_check/`).

## Input data

| Study | Source | Read by |
|---|---|---|
| Spike-in | MassIVE.quant reanalysis RMSV000000669 of MSV000088971 (doi:10.25345/C55H7BV9K, CC0 1.0) | `inst/benchmark/run_spikein.R` (package), `real_data/spikein_rerun.R` |
| Atg16l1 | FragPipe 22 outputs at Zenodo (doi:10.5281/zenodo.15850771, CC BY 4.0), derived from Maculins *et al.*, eLife 2021 (MassIVE MSV000085565) | `real_data/real_atg16l1.R`; the processed experiment is in `data/inputs_atg16l1_experiment.rds` |
| Yeast | DIA-NN reports of PRIDE PXD068388 and PXD068392, as redistributed at Zenodo (doi:10.5281/zenodo.20414816, CC BY 4.0) | `real_data/yeast_prepare.R` |
| Rat | MotrpacRatTraining6moData 2.0.0 (https://github.com/MoTrPAC/MotrpacRatTraining6moData, commit 874814b, CC BY 4.0), folder `data` | `real_data/motrpac_prepare.R` |
| Gene Ontology | ontology file `go-edit.obo` of https://github.com/geneontology/go-ontology (folder `src/ontology`, master branch of 12 December 2026) and mouse annotations `mgi.gaf.gz` of the Gene Ontology annotation release of 21 May 2026 (CC BY 4.0); rat proteins are mapped to gene symbols with `FEATURE_TO_GENE_FILT` of MotrpacRatTraining6moData | `additional_checks/go_ancestors.py`, `go_adjusted.R` |

`environment/input_checksums.tsv` gives the size and SHA-256 checksum of every input file.
`data/inputs_atg16l1_experiment.rds` holds the processed Atg16l1 experiment (sites and proteins after the processing of
`real_atg16l1.R`), its four contrasts and the 8,261 sites per contrast tested by the seven analyses. It is derived from
the FragPipe outputs above and keeps their licence (CC BY 4.0).

## How to run

The package scripts (`inst/benchmark`) are run from the folder of the package, after `devtools::load_all()`, as
described in their `README.md`. The scripts of this repository expect to be run from a working folder that holds them
in a subfolder `scripts/` and in which they write `results/` and `figures/`:

```bash
git clone --branch v0.1.0 https://github.com/Jacky11/DiffPTM ../DiffPTM
bash setup_workdir.sh ../work && cd ../work
Rscript scripts/atg16l1_seven_analyses.R ../DiffPTM "$DIFFPTM_LIB" data/inputs_atg16l1_experiment.rds
```

Each script states its usage and its inputs in its first lines. Four environment variables replace the paths of the machine
on which the analyses were run: `DIFFPTM_PKG`, the folder of the DiffPTM package (default `../DiffPTM`),
`DIFFPTM_BENCH`, the folder of the results of `inst/benchmark` (default `benchmark/results`), `DIFFPTM_LIB`, the
library built by `build_lib.sh`, and `DIFFPTM_ATG16L1_INPUT`, the processed Atg16l1 experiment (default
`data/inputs_atg16l1_experiment.rds`).

MSstatsPTM needs more than 6 GB of memory for one phosphoproteome: on the Atg16l1 data it is run on blocks of 4,000
sites, as in the original analysis. The simulated results and the intermediate files are not in this repository: they will be
archived at Zenodo with the release of this repository.

## Index: figure or table of the article to script

| Item | Figure or table script | Analysis scripts |
|---|---|---|
| Figure 1 | `figures/fig1_concept.py` | `real_data/atg16l1_seven_analyses.R`; numbers of the caption: `additional_checks/atg16l1_flow_example.R` |
| Figure 2A-B | `figures/fig_theory.R` | Equations 9, 10 and 11; grey bands: Table S11, sheet `correlation_14_datasets`; table of the thresholds: `additional_checks/threshold_sensitivity.R` |
| Figure 2C | `figures/fig_theory.R` | `simulations/df_check_unequal_variances.R`; moderated version: `simulations/df_check_moderated.R` (Table S7) |
| Figure 3 and Figure S5 | `figures/fig_distributions.R` (computes the per-site effective correlation of the spike-in, Atg16l1 and yeast experiments with `site_protein_correlation()`, and the 95 % interval of each median by resampling proteins; the folder of the figures is given by the environment variable `FIGOUT`) | rat: `real_data/motrpac_correlation.R`; thresholds: `additional_checks/threshold_per_dataset.R`; Gene Ontology terms: `additional_checks/go_ancestors.py`, `go_adjusted.R` |
| Figure 4 | `figures/fig4_realistic.py` (reads `realistic_ratio_by_setting.tsv`) | `additional_checks/realistic_ratio_sims.R` (540 datasets with the variances of real data; per-site model and the two unpaired models), `realistic_ratio_summary.R`; the eight analyses on 40 of these datasets: `realistic_ratio_all_analyses.R` (Table S13, sheets `realistic_*`) |
| Figure 5 | `figures/fig5_error_control.py` (reads Tables S5 and S11) | `real_data/yeast_prepare.R`, `yeast_holdout.R`, `yeast_summary.R`, `motrpac_prepare.R`, `motrpac_models.R`; `tables/add_slow_analyses.py` |
| Figure 6 | `figures/fig6_levels.py` (reads Table S13) | package: `run_fdr_levels.R` (seeds 1 to 20) and `two_variances/run_fdr_levels_more_seeds.R` (seeds 21 to 40); `simulations/summarise_fdr_levels.R`, `tables/levels_summary.R`, `two_variances/levels_merge_hetero.R`, `tables/add_levels_extra.py`; `real_data/levels_yeast.R`, `levels_motrpac.R` |
| Figure 7 | `figures/fig7_interface.py` (panel B: an excerpt of the pairing advice, from the place of the median to the two options) | screenshots made by `figures/interface_example/shots.py` on the example dataset of the package (simulated with the variances of real datasets by `inst/scripts/make_example_dataset.R` of the package) by `figures/interface_example/shots.py` |
| Graphical abstract | `figures/fig_toc.py` | band: Table S11, sheet `correlation_14_datasets`; logo: `man/figures/logo.png` of the package |
| Table 1 | text of the article | |
| Table 2 | `tables/table2_article.py` (reads Table S13) | sheets `levels_sims_real_range`, `levels_extra_real_range`, `by_setting`, `corrected_views` and `corrected_by_setting` |
| Table 3 | text of the article | rows of the benchmark summary (Table S13, sheet `benchmark_summary`: `tables/table3_jpr.R`, then `tables/benchmark_summary_tsv.py`); corrected unpaired model: sheets `corrected_*` of Table S13 and `heavy_tests` of Table S2 |
| Table 4 | text of the article | thresholds: `pairing_advice()` of the package |
| Figure S1 | `supplement/consensus_mechanism_summaries.R` | package: `run_additional_sims.R`, `run_consensus_mechanism.R` |
| Figure S2 | `figures/fig_s8_grid.py` | `figures/interface_example/shots.py` |
| Figure S3 | `supplement/fig2_simulation_v2.R` (panels D and E of the figure it draws) | `supplement/beta_sims.R` |
| Figure S4 | `figures/fig_threshold.R` | `real_data/motrpac_summary.R` (rat, 6 vs 6) and `real_data/pairing_other_datasets.R` (Atg16l1, yeast, spike-in); panel B: `supplement/fig4_atg16l1.R` |
| Figure S6 (first benchmark) | `figures/fig_simulations.R` | package: `run_low_correlation.R`, `run_additional_sims.R`, `run_current_releases.R`, `run_prophosqua_correct_first.R`; then `tables/low_correlation_summary.R`; `two_variances/run_fdr_levels_more_seeds.R`, `levels_merge_hetero.R`, `two_variance_tables.py` (40 datasets per setting); corrected unpaired model and panels C and D: `additional_checks/corrected_all_sims_summary.R` (sheets `corrected_by_setting` and `corrected_views` of Table S13) |
| Tables S1, S2, S3, S4, S6, S7 | `tables/build_jpr_tables.py` | below |
| Table S1 | | package: `run_simulation.R`, `run_extra_seeds.R`, `run_msstatsptm_main_grid.R`; `supplement/make_tables_S1_S2.R` |
| Table S2 | | package: `run_spikein.R`; `supplement/make_table_S4_spikein.R` |
| Table S3 | | `supplement/make_tables_S3_S6.R` |
| Table S4 | | `real_data/atg16l1_seven_analyses.R`, `atg16l1_tables.R`; design: `supplement/tables_joint_missing_checks.R` |
| Table S5 | | `real_data/yeast_prepare.R`, `yeast_holdout.R`, `yeast_summary.R`; `tables/add_slow_analyses.py` |
| Table S6 | | package: `run_factorial.R`, `run_sensitivity.R`, `run_sensitivity_complete_pairs.R`, `run_combination.R`; `supplement/factorial.R`, `combined_calls.R`; `simulations/run_spread_small_sims.R` with `tables/summarise_spread_small.py` (sheets `spread_*`, `small_changes_*`) |
| Table S7 | | `supplement/make_table_S15.R`, `table_S15_extra_sheets.R` and the `tables_*.R` scripts; `simulations/df_check_moderated.R`; `real_data/r_normalisation.R` |
| Table S8 | `tables/build_table_s8.py` | |
| Tables S9, S10, S14 | printed in the Supporting Information | |
| Table S11 | | `real_data/motrpac_prepare.R`, `motrpac_models.R`, `motrpac_summary.R` (sheets `six_vs_six`, `test_set_diagnostics`, `threshold_per_test_set`), `motrpac_correlation.R`; `tables/bootstrap_median_correlation.R`; `tables/add_slow_analyses.py` |
| Table S12 | | package: `run_current_releases.R`, `run_prophosqua_correct_first.R`; `real_data/prophosqua_correct_first_atg16l1.R`; `supplement/tables_prophosqua_correct_first.R` |
| Table S13 | | package: `run_low_correlation.R`, `run_fdr_levels.R`; `simulations/design_sims.R`; `tables/low_correlation_tables.R`, `levels_tables.R`, `design_tables.R`; `two_variances/` (sheets `levels_sims_*`, `two_variances_*`, `rat_no_change_uncertainty`, `rat_no_change_two_variances`, `threshold_prospective`, `yeast_two_variances`, and the hetero rows of `by_setting`) |
| Table S15 | printed in the Supporting Information | `real_data/atg16l1_seven_analyses.R` |

`tables/build_jpr_tables.py` assembles the Excel tables of the article from TSV exports (`tables/dump_sheets.py`) of
the workbooks written by the scripts of `supplement/` and `real_data/`. It renumbers them, removes the sheets that the
article does not use and adds the sheets of the last analyses.

Rewritten scripts. `real_data/motrpac_summary.R` (rat, 6 vs 6: diagnostics of each test set and summary per dataset)
and `real_data/pairing_other_datasets.R` (per-site model against the unpaired model on the same complete pairs in the
Atg16l1, yeast and spike-in data, and the spike-in evaluation of the unpaired model on complete pairs), from which
Figure S4 is drawn, were rewritten from the methods of the article. Run on the outputs of `motrpac_models.R` and on
the processed data, they reproduce Table S11 (sheets `six_vs_six`, `test_set_diagnostics`, `threshold_per_test_set`)
and Table S12 (sheets `pairing_other_datasets`, `spikein_unpaired_complete_pairs`) to the last digit.

Not included. The scripts that made the other summaries of the rat test sets (Tables S11 and S13), the Gene Ontology
comparison of the yeast and Atg16l1 data (Table S5), the spike-in sheets on prophosqua of Table S12 and the prophosqua
results on the simulations other than those with 20 % missing values (`prophosqua_all_per_dataset.tsv`, read by
`tables/low_correlation_summary.R`) were not kept. Their results are in the supplementary tables. The rat and yeast
scripts were rewritten from the methods of the article and checked against the published tables: the checks are listed
in the first lines of each script. The Gene Ontology comparison of the rat phosphoproteomes (Figure S5B; Table S11, sheets
`GO_*`) is computed by `additional_checks/go_adjusted.R`.

## Unpaired test with two variances and related checks (`two_variances/`)

| Script | What it does |
|---|---|
| `two_variance_functions.R` | unpaired usage test with two separately moderated variances (limma fits of the site values and of the matched protein values on complete pairs), with Welch–Satterthwaite or minimum degrees of freedom |
| `run_two_variance_sims.R`, `summarise_two_variance_sims.R` | this test, the per-site model and the unpaired model on the simulations with variances that differ from site to site (40 datasets per correlation, 3 to 5 samples) |
| `run_fdr_levels_more_seeds.R` | `inst/benchmark/run_fdr_levels.R` of the package with seeds 21 to 40 (environment variable `SEEDS`), to double the datasets of Figures 4 and 6 |
| `levels_merge_hetero.R` | summaries over the 40 datasets per setting (same functions as `tables/levels_summary.R`), comparison of the two halves, two-variance summaries |
| `real_data_uncertainty.py` | exact and cluster-resampling intervals for the 96 rat comparisons without change, McNemar tests against the per-site model, and the threshold of `pairing_advice()` fixed in advance against the 15 real comparisons |
| `two_variance_tables.py` | writes these results into Table S13 and the input of Figure 4 |
| `rho05_slow_analyses.R` | MSstatsPTM and prophosqua correct-first at rho_bio = 0.5 on 20 datasets per sample size (runs of `inst/benchmark/run_fdr_levels.R` with these analyses and a highest rho of 0.5), for Table 2, Figure 4 and the `by_setting` sheet of Table S13 |

The rat and yeast runs of the two-variance test use `real_data/motrpac_models.R` and `real_data/yeast_holdout.R` with the
analyses `two_variances_welch,two_variances_min` (defined in `real_data/yeast_functions.R`).

## Additional checks (`additional_checks/`)

| Script | What it does |
|---|---|
| `protein_missingness_sims.R` | the simulations with variances that differ from site to site, repeated with 10 % (the benchmark), 40 % and 70 % of missing values among the peptides of the proteins, for the three single models (Supplementary Note 3; Table S13, sheets `protein_missing_*`) |
| `welch_mechanism.R` | null sites without moderation: the statistic with two variances referred to estimated and to true Welch–Satterthwaite degrees of freedom (Supplementary Note 1; Table S13, sheet `welch_mechanism`) |
| `simulation_calibration.R` | residual standard deviations, variance ratio, prior degrees of freedom and size of the changes in three simulation structures, compared with the real datasets (Supplementary Note 2; Table S13, sheets `simulation_scales` and `scales_real_datasets`) |
| `atg16l1_complete_sites.R` | calls of the seven analyses on the 8,254 Atg16l1 sites with complete pairs, with the adjustment recomputed over them (Table S7, sheets `atg16l1_complete_*`) |
| `add_sheets_missing_proteins_scales.py` | writes these results, and those of the two checks of prophosqua on its own installation, into Tables S13 and S7 |
| `common_set_sims.R` | the per-site and unpaired models on the simulated sites that both test, with the adjustment recomputed over this common set, and sensitivity among the true changes tested (Supplementary Note 3; Table S13, sheet `common_set_sims`) |
| `rat_null_pvalue_curve.R` | 288 rat comparisons without expected change (three of the ten partitions of every cell with six animals): p-values of the per-site and unpaired models on the sites that both test with complete pairs (Table S13, sheets `rat_permutations_*`) |
| `df_check_n4_levels.R` | Figure 2C at three, four and five samples per condition and at three cutoffs (Supplementary Note 1; Table S13, sheet `type_I_error_n4_levels`) |
| `r_threshold_sensitivity.R` | median effective correlation against the minimum of residual degrees of freedom required of a site (Supplementary Note 4; Table S11, sheet `r_threshold_sensitivity`) |
| `atg16l1_msqrob2_and_examples.R` | the Atg16l1 sites whose msqrob2PTM estimate differs from the least-squares one, and the compensated sites by an explicit rule, among which the site of Figure 1C (Supplementary Note 4; Table S7) |
| `yeast_heldout_accounting.R` | held-out confirmation in the yeast data with the calls without a held-out estimate counted as unconfirmed, or as confirmed half of the time (Supplementary Note 4; Table S7) |
| `add_sheets_common_set_permutations.py` | writes these results into Tables S13, S11 and S7 |
| `df_corrected_functions.R` | the correction of the degrees of freedom of the unpaired model (Eq. 11) computed outside the package, with the variance ratio of the dataset or of each site |
| `df_corrected_sims.R` | these tests, the per-site model and the unpaired model on 600 simulated datasets with variances that differ from site to site, with site variances near those of the proteins or about five times larger. The article uses them for the variant with one ratio per dataset and for the sensitivity by size of the change (Supplementary Note 3) |
| `df_corrected_summary.R` | sensitivity, mean and pooled FDP of these analyses, and sensitivity of the per-site and unpaired models by size of the true change (Table S13, sheets `df_dataset_level_*` and `power_by_effect_size`) |
| `add_sheets_corrected_df_power.py` | writes these results into Table S13 |
| `corrected_all_sims.R` | the unpaired model with corrected degrees of freedom of DiffPTM (`blocking = "none_corrected"`), next to the per-site and unpaired models, on every simulation series of the article: 3,380 datasets, same settings and seeds (Supplementary Notes 3 and 5) |
| `corrected_all_sims_summary.R` | sensitivity, mean and pooled FDP at five nominal levels, per setting and pooled as in the article (Table S13, sheets `corrected_views`, `corrected_by_setting`, `corrected_per_dataset`) |
| `realistic_ratio_sims.R` | 540 simulated datasets with the variances of real data (protein residual standard deviation of about 0.10, site-to-protein variance ratios of about 2.5, 5, 8 and 20, variances that differ from site to site, rho_bio = 0, 0.3 and 0.6, three to five samples per condition, 15 seeds): per-site model, unpaired model and unpaired model with corrected degrees of freedom, with the median effective correlation and the two thresholds of each dataset (Figure 4; Supplementary Note 3) |
| `realistic_ratio_summary.R` | sensitivity, mean FDP with bootstrap intervals, pooled FDP and share of datasets without significant site, per setting (Table S13, sheets `realistic_ratio_by_setting` and `realistic_ratio_per_dataset`) |
| `realistic_ratio_all_analyses.R` | the eight analyses of the article on 40 of these datasets (four samples per condition, rho_bio = 0 and 0.3, seeds 1 to 5; Table S13, sheet `realistic_eight_analyses`) |
| `protein_coefficient_rat.R` | protein coefficient of each rat dataset: slope of the ten group means of a site on those of its protein, divided by the reliability of the protein means (Supplementary Note 5; Table S11, sheet `protein_coefficient_per_dataset`) |
| `protein_coefficient_estimator_check.R` | the same estimator on simulated group means with a known coefficient of 1 or 0.8 |
| `add_sheets_realistic_variances.py` | writes these results, and the 95 % intervals of the median effective correlation of the 14 datasets, into Tables S11 and S13 |
| `realistic_pvalue_sims.R` | the 540 datasets of `realistic_ratio_sims.R` again, keeping the p-value of every site for the per-site model and the two unpaired models (series `base`), and 240 datasets each with a protein coefficient of 0.7 (`beta07`) and with a correlation drawn per site (`spread`) (Supplementary Notes 3 and 5) |
| `realistic_pvalue_summary.R` | comparison at the same observed error rate (nominal level giving a mean FDP of 5 % and 10 %, sensitivity there) and summaries of the two other series (Table S13, sheets `realistic_matched_*` and `realistic_beta_spread`) |
| `threshold_corrected_check.py` | the 15 comparisons of Figure S4 classified by the corrected threshold: per-site model against the corrected unpaired test (Supplementary Note 4; Table S13, sheet `threshold_corrected_check`) |
| `add_sheets_same_error_rate.py` | writes these results into Table S13 |
| `spikein_atg16l1_corrected.R` | the same three models on the spike-in and on the Atg16l1 data |
| `yeast_full_corrected.R` | the same on the yeast data with six replicates per strain. The splits and the comparisons without change are run by `real_data/yeast_holdout.R` and `real_data/motrpac_models.R` with the analyses `per_site,unpaired_complete_pairs,unpaired_corrected` |
| `rat_null_pvalue_curve_corrected.R` | the 288 rat comparisons without expected change, with the three models |
| `real_summary_corrected.R` | summaries of the rat and yeast checks for the three models |
| `add_sheets_corrected_option.py` | writes these results into Table S13 (sheets `corrected_*` and `df_dataset_level_*`) |
| `atg16l1_flow_example.R` | Atg16l1 data: number of sites at each step to the common set of the seven analyses, sites without p-value (none), largest difference between the estimates of the analyses on the sites with and without complete pairs (Experimental Section, Figure 1; Table S7, sheets `atg16l1_site_flow`, `atg16l1_untested`, `atg16l1_estimates_vs_per_site`, `atg16l1_seven_sites`) |
| `threshold_sensitivity.R` | the threshold of Eq. 10 for three p-value cutoffs, four prior degrees of freedom, six numbers of samples and, with the degrees of freedom of Eq. 11, five variance ratios (Figure 2B, Supplementary Note 1; Table S13, sheet `threshold_sensitivity`) |
| `consensus_se_check.R` | standard error of the consensus model returned by limma against Eq. 7, and variance ratio of Eq. 9, on 12,000 simulated sites for each of 12 settings (Supplementary Note 1; Table S13, sheet `consensus_se_check`) |
| `outlier_sims.R`, `outlier_summary.R` | simulations in which 0, 2 or 5 % of the site and protein summaries are shifted by 1.5 to 3 log2 units: per-site and unpaired models, msqrob2PTM with robust regression and with least squares, 240 datasets (Supplementary Note 3; Table S13, sheets `outliers_*`) |
| `go_ancestors.py` | ancestors and names of the Gene Ontology terms, from the ontology file |
| `go_adjusted.R` | rat phosphoproteomes: Gene Ontology comparison of the mean effective correlation of the proteins, before and after adjustment for the number of sites of a protein, their complete pairs and the protein variance (Figure S5B, Supplementary Note 4; Table S11, sheets `GO_terms_summary`, `GO_terms_per_tissue`, `GO_covariates`) |
| `add_sheets_further_checks.py` | writes these results into Tables S7, S11 and S13 |
| `r_robustness.R` | median effective correlation of 13 datasets with residuals winsorised at 2.5 robust standard deviations, with variances from median absolute deviations, and on the sites with every pair complete (Supplementary Note 4, Table S7 sheet `r_robustness`) |
| `atg16l1_usage_vs_abundance.R` | Atg16l1 common set: usage calls against site-abundance calls, sites per protein, and the list of the 8,261 sites with their identifier fields (Table S7 sheets `atg16l1_usage_vs_abundance` and `atg16l1_common_set`) |
| `df_empirical_check.R` | Eq. 11 against the degrees of freedom that reproduce the simulated tail of the pooled statistic, and the t-tests of Figure 2C against the single models of DiffPTM without moderation (Supplementary Note 1, Table S13 sheets `df_empirical_check` and `ttest_single_model`) |
| `wrapper_validation.R` | DiffPTM running msqrob2PTM and MSstatsPTM against direct calls of msqrob2 and of MSstatsPTM on the example dataset of the package (Table S7, sheet `wrapper_validation`) |
| `spikein_heavy_tests.py` | spike-in: heavy-site tests made by each analysis and sensitivity on the tests common to all (Table S2 sheet `heavy_tests`) |
| `add_sheets_robustness_checks.py` | writes these results into Tables S2, S7 and S13 |
| `threshold_per_dataset.R` | the two thresholds of each of the 14 datasets: Eq. 10, and the same threshold with the degrees of freedom of Eq. 11 at the median variance ratio (Figure 3, Supplementary Note 4, Table S11 sheet `threshold_per_dataset`) |
| `mixed_model_and_r_checks.R` | p-values of a mixed model fitted to each site against the paired and pooled tests on sites without usage change, with a check against lme4 (Supplementary Note 1), and median of the estimates of the effective correlation (Supplementary Note 4) |
| `add_sheets_thresholds_mixed_model.py` | writes these results and the benchmark summary into Tables S11 and S13 |
| `power_crossing.R` | power of the paired and of the unpaired test for one site with complete pairs, by size of the change, without moderation and with four prior degrees of freedom: correlation at which the two power curves cross, against the threshold of Eq. 10 (Supplementary Note 1; Table S13, sheet `power_crossing`) |
| `assumption_sims.R`, `assumption_summary.R` | 660 datasets with the variances of real data that break the assumptions of the theory: unbalanced design (three against five samples), site variance or within-sample correlation that differ between conditions, heavy-tailed, skewed or contaminated noise; per-site model and the two unpaired models (Supplementary Note 3; Table S13, sheet `assumption_sims`) |
| `conditional_fdp.py` | mean FDP over all datasets, over the datasets with at least one significant site, and pooled over datasets, from the per-dataset sheets of Table S13 (Supplementary Note 3; Table S13, sheet `conditional_fdp`) |
| `protein_coefficient_selection.R` | median protein coefficient of the rat datasets and of the simulated data of `protein_coefficient_estimator_check.R` with six rules for selecting the proteins (Supplementary Note 5; Table S11, sheet `protein_coefficient_selection`) |
| `partial_pooling_sims.R`, `partial_pooling_summary.R` | partial pooling (moderated site and protein variances, site-protein correlation shrunk towards its mean over sites) with three choices of degrees of freedom, against the per-site and unpaired models, on 180 datasets with the variances of real data (Supplementary Note 1; Table S13, sheet `partial_pooling`) |
| `add_sheets_assumptions_power.py` | writes these results into Tables S13 and S11 |

`data/prophosqua_check/results_installed/` holds the summaries returned by `supplement/prophosqua_official.R`
(model-first) and `supplement/prophosqua_correct_first_official.R` (correct-first) on an unmodified installation of
prophosqua 0.3.0 with prolfqua 1.9.5: identical calls in the 120 simulated datasets, and the same numbers of calls in
the Atg16l1 data.

## Numbering in the comments

The scripts of `supplement/` were written over successive rounds of analysis, before the article took its final form.
Their comments and output names keep the numbering of figures, tables and supplementary notes of that time (for
example Table S15, whose sheets are now in Table S7). The index above gives the numbering of the article.

## Licence

The scripts are distributed under the GNU General Public License v3, like the DiffPTM package (file `LICENSE`).
The functions copied from prolfqua and prophosqua keep their MIT licence, stated in the files that contain them.
The data in `data/` are derived from the Atg16l1 study (CC BY 4.0) and from simulations.

## Citation

Please cite the article, and the package release used (`CITATION.cff`).
