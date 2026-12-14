"""Table S13 with 40 simulated datasets per setting, and the new sheets.

Replaces the sheets levels_sims_* (five analyses, seeds 1-40) and the rows of `by_setting` for the structure with variances
that differ from site to site (scenario "hetero"): the five analyses from the 40 datasets, MSstatsPTM and prophosqua
correct-first from the 20 datasets per setting of the levels runs (levels_extra_per_dataset) where they exist (rho_bio up to
0.3). Adds: levels_sims_halves, two_variances_by_setting, two_variances_real_range, two_variances_matched,
rat_no_change_uncertainty, rat_no_change_two_variances, threshold_prospective, yeast_two_variances. Updates both README sheets.
Also writes sim_by_setting.tsv for fig_simulations.R.
Usage: python3 two_variance_tables.py <Table_S13 in> <Table_S13 out> <two_variances results folder> <yeast two-variance per split tsv>
"""
import sys, numpy as np, pandas as pd, openpyxl
from openpyxl.styles import Font

src, dst, R, yeast = sys.argv[1:5]
res = f"{R}/results/two_variances"
xl = pd.ExcelFile(src)
sheets = {s: pd.read_excel(xl, s) for s in xl.sheet_names}

# 1. levels with 40 datasets per setting
sheets["levels_sims_per_dataset"] = pd.read_csv(f"{res}/levels40_per_dataset.tsv.gz", sep="\t")
for s in ["by_setting", "real_range", "matched"]:
    sheets[f"levels_sims_{s}"] = pd.read_csv(f"{res}/levels40_{s}.tsv", sep="\t")
sheets["levels_sims_halves"] = pd.read_csv(f"{res}/levels40_halves.tsv", sep="\t")

# 2. by_setting, structure "hetero"
b = sheets["by_setting"]
lv = sheets["levels_sims_by_setting"]; lv = lv[lv.level == 0.05].replace({"method": {"unpaired": "unpaired_complete_pairs"}})
half = lambda v: 1.96 * v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
ex = sheets["levels_extra_per_dataset"]; ex = ex[ex.level == 0.05]
exs = ex.groupby(["n_rep", "rho", "method"]).agg(datasets=("seed", "size"), sensitivity=("sensitivity", "mean"), sens_ci=("sensitivity", half),
                                                 mean_fdp=("fdp", "mean"), fdp_ci=("fdp", half), calls=("n_called", "mean")).reset_index()
new = pd.concat([lv[["n_rep", "rho", "method", "datasets", "sensitivity", "sens_ci", "mean_fdp", "fdp_ci", "calls"]], exs], ignore_index=True)
b = b.copy()
for _, r in new.iterrows():
    m = (b.scenario == "hetero") & (b.n_rep == r.n_rep) & np.isclose(b.rho, r.rho) & (b.method == r.method)
    assert m.sum() == 1, (r.n_rep, r.rho, r.method, m.sum())
    for c in ["datasets", "sensitivity", "sens_ci", "mean_fdp", "fdp_ci", "calls"]:
        b.loc[m, c] = r[c]
    if r.method in ("per_site", "consensus", "unpaired_complete_pairs", "msqrob2PTM", "prophosqua_model_first"):
        b.loc[m, "compensated"] = np.nan          # not recomputed for the 40 datasets
sheets["by_setting"] = b
b.to_csv(f"{res}/sim_by_setting.tsv", sep="\t", index=False)

# 3. two moderated variances, rat and yeast checks, threshold
for s in ["by_setting", "real_range", "matched"]:
    sheets[f"two_variances_{s}"] = pd.read_csv(f"{res}/two_variances_{s}.tsv", sep="\t")
sheets["rat_no_change_uncertainty"] = pd.read_csv(f"{R}/stats/rat_no_change_uncertainty.tsv", sep="\t")
sheets["rat_no_change_two_variances"] = pd.read_csv(f"{R}/stats/rat_no_change_two_variances.tsv", sep="\t")
sheets["threshold_prospective"] = pd.read_csv(f"{R}/stats/threshold_prospective.tsv", sep="\t")
y = pd.read_csv(yeast, sep="\t", keep_default_na=False)
for c in ["calls", "tested", "evaluable", "concordant"]:
    y[c] = pd.to_numeric(y[c], errors="coerce")
ys = []
for (kind, m), g in y.groupby(["kind", "method"]):
    if kind == "null":
        ys.append(dict(set="40 comparisons without expected change (3 vs 3 replicates of one strain)", method=m, median_calls=g.calls.median(),
                       mean_calls=g.calls.mean(), comparisons_with_calls=int((g.calls > 0).sum()), confirmed=np.nan))
    else:
        for st, gg in g.groupby("strain"):
            ys.append(dict(set=f"{st} vs control, 3 vs 3 (20 splits)", method=m, median_calls=gg.calls.median(), mean_calls=gg.calls.mean(),
                           comparisons_with_calls=int((gg.calls > 0).sum()), confirmed=gg.concordant.sum() / gg.evaluable.sum()))
sheets["yeast_two_variances"] = pd.DataFrame(ys)

# 4. README sheets
rd = sheets["README"]; rd.columns = ["sheet", "content"]
rd.loc[rd.sheet == "by_setting", "content"] = rd.loc[rd.sheet == "by_setting", "content"] + (
    " Structure hetero: 40 datasets per setting for the per-site, consensus and unpaired models, msqrob2PTM and prophosqua model-first "
    "(seeds 1 to 40), 20 for MSstatsPTM and prophosqua correct-first up to rho_bio = 0.3 (levels runs) and 3 and 10 above; the column "
    "compensated is not given for the 40 datasets.")
rd.loc[rd.sheet == "rat_no_change_per_comparison", "content"] = rd.loc[rd.sheet == "rat_no_change_per_comparison", "content"].str.replace(
    "msqrob2PTM and the two analyses of prophosqua were run on the acetylation and ubiquitylation datasets (29 comparisons).",
    "msqrob2PTM and the two analyses of prophosqua were run on the 96 comparisons.", regex=False)
add = [("rat_no_change_uncertainty", "The 96 rat comparisons without expected change: comparisons with at least one call at 5 % FDR, exact (Clopper-Pearson) 95 % interval, interval obtained by resampling the ten cells of sex and training group (the same animals enter several datasets; 10,000 draws), difference from the per-site model with its cluster interval, and exact McNemar test (paired by comparison)."),
       ("rat_no_change_two_variances", "The same comparisons analysed by the unpaired test with two separately moderated variances (Welch-Satterthwaite or minimum degrees of freedom; two_variance_functions.R)."),
       ("threshold_prospective", "The 15 comparisons of Fig. S11: effective correlation, threshold of pairing_advice() at p = 0.001 (fixed before any test) and at the cutoff applied by the Benjamini-Hochberg procedure, ratio of the calls of the per-site model to those of the unpaired model, and agreement of each threshold with this ratio."),
       ("two_variances_by_setting", "Simulations with variances that differ from site to site (40 datasets per correlation and sample size, 3 to 5 samples): per-site model, unpaired model with one pooled variance (unpaired), and unpaired test with two separately moderated variances with Welch-Satterthwaite (two_variances_welch) or minimum (two_variances_min) degrees of freedom, on the same complete pairs; sensitivity, mean FDP, pooled FDP, share of datasets without call, by nominal level."),
       ("two_variances_real_range", "The same, pooled over rho_bio = 0 to 0.3 (160 datasets per sample size)."),
       ("two_variances_matched", "The same: nominal level giving a mean FDP of 5 % and sensitivity at that level."),
       ("yeast_two_variances", "Yeast: calls of the per-site model, of the unpaired model and of the two-variance test in the 40 comparisons without expected change and in the hold-out splits (share of the calls confirmed by the held-out replicates).")]
rd = pd.concat([rd, pd.DataFrame(add, columns=["sheet", "content"])], ignore_index=True)
sheets["README"] = rd
lr = sheets["levels_README"]; lr.columns = ["sheet", "content"]
lr.loc[lr.sheet == "levels_sims_by_setting", "content"] = lr.loc[lr.sheet == "levels_sims_by_setting", "content"].str.replace(
    "20 datasets per correlation and sample size", "40 datasets per correlation and sample size (seeds 1 to 40)", regex=False) + "; pooled_fdp: false calls over all calls; no_call: share of datasets without call"
lr.loc[lr.sheet == "levels_sims_real_range", "content"] = lr.loc[lr.sheet == "levels_sims_real_range", "content"].str.replace("80 datasets per sample size", "160 datasets per sample size", regex=False)
lr = pd.concat([lr, pd.DataFrame([("levels_sims_halves", "Nominal 5 %, range of the real datasets: the first 80 datasets (seeds 1 to 20, those of the first version) and the next 80 (seeds 21 to 40) per sample size.")], columns=["sheet", "content"])], ignore_index=True)
sheets["levels_README"] = lr

order = list(xl.sheet_names)
for s in ["levels_sims_halves"]:
    order.insert(order.index("levels_sims_per_dataset") + 1, s)
order += [s for s in ["rat_no_change_uncertainty", "rat_no_change_two_variances", "threshold_prospective", "two_variances_by_setting",
                      "two_variances_real_range", "two_variances_matched", "yeast_two_variances"] if s not in order]
with pd.ExcelWriter(dst, engine="openpyxl") as w:
    for s in order:
        sheets[s].to_excel(w, sheet_name=s, index=False)
wb = openpyxl.load_workbook(dst)
for ws in wb.worksheets:
    for c in ws[1]:
        c.font = Font(bold=True)
    ws.freeze_panes = "A2"
wb.save(dst)
print("written", dst, len(order), "sheets")
