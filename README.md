# DiffPTM-article

Scripts and reproduction guide of the article

> Salhi Z, *et al.*, Giai Gianetto Q. DiffPTM: Error Control and Power When Correcting Post-Translational
> Modification Changes for Protein Abundance. Submitted to the *Journal of Proteome Research* (2026).

The R package itself is at https://github.com/Jacky11/DiffPTM. Every result of the article was obtained with its
release **v0.1.0**. The simulation scripts of the main benchmark are part of the package, in its folder
`inst/benchmark`. This repository holds the other scripts: the additional simulations, the analyses of the
real datasets, the summaries that make the tables, and the figure scripts. The figures and tables of the article are
mapped to their scripts in the index below.

## Contents

| Folder | Content |
|---|---|
| `environment/` | `setup_system.sh` and `build_lib.sh`, which rebuild the R environment of the article; `current_releases_library.tsv`, the sources (repository, branch, commit) of the packages built from source; `sessionInfo.txt`; `input_checksums.tsv`, the SHA-256 checksums of the input files of the four studies |
| `simulations/` | simulations that are not in `inst/benchmark` of the package |
| `real_data/` | spike-in, Atg16l1, yeast and rat analyses |
| `tables/` | from result files to the tables of the article and of the Supporting Information |
| `figures/` | figure scripts of the article (Figures 1 to 7, Figure S8, graphical abstract) |
| `supplement/` | scripts of the supplementary checks, run in successive rounds of analysis (below) |
| `data/` | the processed Atg16l1 experiment read by the Atg16l1 scripts, and the inputs of the two checks of prophosqua on its own installation |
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
`real_data/prophosqua_functions.R`, `review19_prolfqua_functions.R` and `review26_prophosqua_cf_functions.R`. Two
scripts compare them with an unmodified installation of prolfqua and prophosqua (`supplement/review19_prophosqua_official.R`
and `review26_prophosqua_cf_official.R`, with their inputs in `data/prophosqua_check/`).

## Input data

| Study | Source | Read by |
|---|---|---|
| Spike-in | MassIVE.quant reanalysis RMSV000000669 of MSV000088971 (doi:10.25345/C55H7BV9K, CC0 1.0) | `inst/benchmark/run_spikein.R` (package), `real_data/review_spikein_rerun.R` |
| Atg16l1 | FragPipe 22 outputs at Zenodo (doi:10.5281/zenodo.15850771, CC BY 4.0), derived from Maculins *et al.*, eLife 2021 (MassIVE MSV000085565) | `real_data/real_atg16l1.R`; the processed experiment is in `data/inputs_atg16l1_experiment.rds` |
| Yeast | DIA-NN reports of PRIDE PXD068388 and PXD068392, as redistributed at Zenodo (doi:10.5281/zenodo.20414816, CC BY 4.0) | `real_data/yeast_prepare.R` |
| Rat | MotrpacRatTraining6moData 2.0.0 (https://github.com/MoTrPAC/MotrpacRatTraining6moData, commit 874814b, CC BY 4.0), folder `data` | `real_data/motrpac_prepare.R` |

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
| Figure 1 | `figures/fig1_concept.py` | `real_data/atg16l1_seven_analyses.R` |
| Figure 2A-B | `figures/fig_theory.R` | Equations 9 and 10; grey bands: Table S11, sheet `correlation_14_datasets` |
| Figure 2C | `figures/fig_theory.R` | `simulations/review28_df_check.R`; moderated version: `simulations/df_check_moderated.R` (Table S7) |
| Figure 3 | `figures/fig_distributions.R` | per-site effective correlation of the datasets (Tables S4, S5 and S11) |
| Figure 4 | `figures/fig_simulations.R` | package: `run_low_correlation.R`, `run_review4_sims.R`, `run_current_releases.R`, `run_prophosqua_correct_first.R`; then `tables/review28_summary.R` |
| Figure 5 | `figures/fig5_error_control.py` (reads Tables S5 and S11) | `real_data/yeast_prepare.R`, `yeast_holdout.R`, `yeast_summary.R`, `motrpac_prepare.R`, `motrpac_models.R`; `tables/add_slow_analyses.py` |
| Figure 6 | `figures/fig6_levels.py` (reads Table S13) | package: `run_fdr_levels.R`; `simulations/summarise_fdr_levels.R`, `tables/review29_levels_summary.R`, `tables/add_levels_extra.py`; `real_data/review29_levels_yeast.R`, `review29_levels_motrpac.R` |
| Figure 7 | `figures/fig7_interface.py` | screenshots of the example dataset of the package by `figures/interface_example/shots.py` |
| Graphical abstract | `figures/fig_toc.py` | band: Table S11, sheet `correlation_14_datasets`; logo: `man/figures/logo.png` of the package |
| Table 1 | text of the article | |
| Table 2 | `tables/table3_jpr.R` | simulation rows: `tables/review28_summary.R`; Atg16l1: `real_data/atg16l1_tables.R`; yeast and rat: Tables S5 and S11 |
| Table 3 | text of the article | thresholds: `pairing_advice()` of the package |
| Figure S1 | `supplement/review19_figS18.R` | `supplement/review19_theory_check.R` |
| Figure S2 | `supplement/fig2_simulation_v2.R` | package: `run_simulation_v2.R`, `run_msstatsptm_main_grid.R` |
| Figure S3 | `supplement/review_factorial.R` | package: `run_factorial.R` |
| Figure S4 | `supplement/review4_sim_summaries.R` | package: `run_review4_sims.R`, `run_consensus_mechanism.R` |
| Figure S5 | `supplement/fig3_spikein.R` | package: `run_spikein.R`; `real_data/review_spikein_rerun.R` |
| Figure S6 | `supplement/review14_figS17.R` | `supplement/review14_realdata.R` |
| Figure S7 | `supplement/fig4_atg16l1.R` | `real_data/real_atg16l1.R`, `real_atg16l1_refit_single.R` |
| Figure S8 | `figures/fig_s8_grid.py` | `figures/interface_example/shots.py` |
| Figure S9 | `supplement/fig2_simulation_v2.R` (panels D and E of the figure it draws) | `supplement/review13_beta.R` |
| Figure S10 | `supplement/figS9_workflow.py` | `normalisation_diagnostics()` of the package |
| Figure S11 | `figures/fig_threshold.R` | Tables S11 and S12 |
| Tables S1, S2, S3, S4, S6, S7 | `tables/build_jpr_tables.py` | below |
| Table S1 | | package: `run_simulation_v2.R`, `run_extra_seeds.R`, `run_msstatsptm_main_grid.R`; `supplement/make_tables_S1_S2.R` |
| Table S2 | | package: `run_spikein.R`; `supplement/make_table_S4_spikein.R` |
| Table S3 | | `supplement/make_tables_S3_S6.R` |
| Table S4 | | `real_data/atg16l1_seven_analyses.R`, `atg16l1_tables.R`; design: `supplement/review14_tables.R` |
| Table S5 | | `real_data/yeast_prepare.R`, `yeast_holdout.R`, `yeast_summary.R`; `tables/add_slow_analyses.py` |
| Table S6 | | package: `run_factorial.R`, `run_sensitivity.R`, `run_sensitivity_complete_pairs.R`, `run_combination.R`; `supplement/review_factorial.R`, `review_combination.R`; `simulations/run_review30_sims.R` with `tables/summarise_review30.py` (sheets `spread_*`, `small_changes_*`) |
| Table S7 | | `supplement/make_table_S15.R`, `table_S15_extra_sheets.R` and the `review*_tables.R` scripts; `simulations/df_check_moderated.R`; `real_data/r_normalisation.R` |
| Table S8 | `tables/build_table_s8.py` | |
| Tables S9, S10, S14, S15 | printed in the Supporting Information | |
| Table S11 | | `real_data/motrpac_prepare.R`, `motrpac_models.R`, `motrpac_correlation.R`; `tables/bootstrap_median_correlation.R`; `tables/add_slow_analyses.py` |
| Table S12 | | package: `run_current_releases.R`, `run_prophosqua_correct_first.R`; `real_data/review26_prophosqua_cf_atg16l1.R`; `supplement/review26_tables.R` |
| Table S13 | | package: `run_low_correlation.R`, `run_fdr_levels.R`; `simulations/review29_design_sims.R`; `tables/review28_tables.R`, `review29_tables.R`, `review29_design_tables.R` |
| Table S16 | printed in the Supporting Information | `real_data/atg16l1_seven_analyses.R` |

`tables/build_jpr_tables.py` assembles the Excel tables of the article from TSV exports (`tables/dump_sheets.py`) of
the workbooks written by the scripts of `supplement/` and `real_data/`. It renumbers them, removes the sheets that the
article does not use and adds the sheets of the last analyses.

Not included. The scripts that summarised the rat test sets (Tables S11 and S13), that computed the Gene Ontology
comparison (Table S5), the per-site effective correlation of the spike-in and Atg16l1 data for Figure 3, and the
spike-in sheets of Table S12 with Figure S11, were not kept. Their results are in the supplementary tables, from which
Figures 3, 5 and S11 are drawn. The per-site effective correlation and its spread can be recomputed with
`site_protein_correlation()` and `effective_correlation_spread()` of the package. The rat and yeast scripts were
rewritten from the methods of the article and checked against the published tables: the checks are listed in the first
lines of each script.

## Script names and numbering

The scripts of `supplement/` were written over successive rounds of analysis, numbered in their names
(`review3_` to `review26_`), before the article took its final form. Their comments and output names keep the
numbering of figures, tables and supplementary notes of that time. The index above gives the numbering of the article.

## Licence

The scripts are distributed under the GNU General Public License v3, like the DiffPTM package (file `LICENSE`).
The functions copied from prolfqua and prophosqua keep their MIT licence, stated in the files that contain them.
The data in `data/` are derived from the Atg16l1 study (CC BY 4.0) and from simulations.

## Citation

Please cite the article, and the package release used (`CITATION.cff`).
