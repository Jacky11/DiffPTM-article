"""Summaries of the simulations of run_spread_small_sims.R (parts spread and small), for Table S6 (sheets spread_* and small_changes_*).
Usage, from the folder that contains results/spread_small_changes: python3 summarise_spread_small.py"""
import pandas as pd
for part in ["spread", "small"]:
    d = pd.read_csv(f"results/spread_small_changes/{part}_per_dataset.tsv", sep="\t"); d["fdp"] = d.observed_fdr.fillna(0)   # no call: FDP 0
    g = d.groupby(["structure", "m", "n_rep", "method"]).agg(datasets=("fdp", "size"), mean_fdp=("fdp", "mean"), sd_fdp=("fdp", "std"), sensitivity=("sensitivity", "mean"),
        calls=("n_called", "mean"), true_changes=("true_changes", "mean"), true_tested=("true_tested", "mean"), sensitivity_among_tested=("sens_tested", "mean"),
        r_median=("r_median", "mean"), r_q25=("r_q25", "mean"), r_q75=("r_q75", "mean"), r_below0=("r_below0", "mean"), threshold=("threshold", "mean")).reset_index()
    g["share_true_tested"] = g.true_tested / g.true_changes
    g.to_csv(f"results/spread_small_changes/{part}_summary.tsv", sep="\t", index=False)
