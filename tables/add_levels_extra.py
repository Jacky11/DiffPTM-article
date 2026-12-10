# Adds the nominal-level results of MSstatsPTM and prophosqua correct-first (run_fdr_levels.R, summarise_fdr_levels.R)
# to a separate workbook (addendum to Table S13), and cross-checks them at the nominal 5 % with the earlier runs of the same datasets (sheet per_dataset).
# Usage: python3 add_levels_extra.py <Table_S13 in> <folder fdr_levels_summary> <addendum out> <tsv out for the figure>
import sys, shutil
import pandas as pd
src, summ, out, tsv = sys.argv[1:5]
R = pd.read_csv(f"{summ}/fdr_levels_real_range.tsv", sep="\t"); P = pd.read_csv(f"{summ}/fdr_levels_per_dataset.tsv", sep="\t"); M = pd.read_csv(f"{summ}/fdr_levels_matched.tsv", sep="\t")
R.to_csv(tsv, sep="\t", index=False)
old = pd.read_excel(src, sheet_name="per_dataset")
old = old[(old.scenario == "hetero") & (old.rate == 0.2) & (old.pi_mcar == 0.5) & old.method.isin(["MSstatsPTM", "prophosqua_correct_first"])]
new = P[(P.level.round(3) == 0.05)]
ck = old.merge(new, on=["seed", "rho", "n_rep", "method"], suffixes=("_old", ""))
ck["same"] = (ck.n_called_old == ck.n_called) & (ck.FP_old == ck.FP) & (ck.n_tested_old == ck.n_tested)
print("cross-check with the earlier runs at the nominal 5 % (same datasets):")
print(ck.groupby("method").agg(compared=("same", "size"), identical=("same", "sum")).to_string())
print(ck[~ck.same][["method", "seed", "rho", "n_rep", "n_tested_old", "n_tested", "n_called_old", "n_called", "FP_old", "FP"]].head(12).to_string(index=False))
readme = pd.DataFrame({"sheet": ["levels_extra_real_range", "levels_extra_matched", "levels_extra_per_dataset"],
    "content": ["MSstatsPTM and prophosqua correct-first at the nominal FDR levels, same simulations as levels_sims_real_range (variances that differ from site to site, rho_bio 0 to 0.3), run on 9 December 2026 in the environment of the article (R 4.3.3, MSstatsPTM 2.16.0 with MSstats 4.22.0, prolfqua 1.9.5); datasets: number of datasets per sample size (complete seeds)",
                "The same: nominal level at which the mean FDP is 5 % and sensitivity at that level",
                "The same, one row per dataset, analysis and nominal level"]})
with pd.ExcelWriter(out, engine="openpyxl") as w:
    readme.to_excel(w, sheet_name="README", index=False); R.to_excel(w, sheet_name="levels_extra_real_range", index=False)
    M.to_excel(w, sheet_name="levels_extra_matched", index=False); P[P.rho <= 0.3].to_excel(w, sheet_name="levels_extra_per_dataset", index=False)
print("written", out)
