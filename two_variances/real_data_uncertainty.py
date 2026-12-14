"""Uncertainty of the real-data checks, and the pairing threshold fixed in advance.

1. Rat comparisons without expected change (96; 3 vs 3 animals of one sex and training group): for each analysis, the
   comparisons with at least one call at 5 % FDR, with an exact (Clopper-Pearson) 95 % interval and an interval that resamples
   the ten cells of sex and training group (the same animals enter the datasets of several tissues; 10,000 draws), and the
   difference from the per-site model with its cluster interval and an exact McNemar test (paired by comparison).
2. The 15 real comparisons of Figure S11: does the threshold of pairing_advice() (p = 0.001), fixed before any test, tell
   which of the per-site and unpaired models calls more sites? Compared with the threshold at the cutoff that the
   Benjamini-Hochberg procedure applied in each comparison.
Usage: python3 real_data_uncertainty.py <folder with Tables S11 to S13 (xlsx)> <rat two-variance results (tsv)> <out folder>
"""
import sys, numpy as np, pandas as pd
from scipy import stats

tabs, twovar, out = sys.argv[1], sys.argv[2], sys.argv[3]
p = pd.read_excel(f"{tabs}/Table_S13_low_correlation.xlsx", "rat_no_change_per_comparison")
t = pd.read_csv(twovar, sep="\t", keep_default_na=False)
t = t[(t.kind == "null") & (t.method.str.startswith("two_var"))][["dataset", "id", "method", "tested", "calls", "p_below_05"]]
t = t.astype({"calls": int, "tested": int, "p_below_05": float})
t.to_csv(f"{out}/rat_no_change_two_variances.tsv", sep="\t", index=False)
d = pd.concat([p, t], ignore_index=True)
d["cell"] = d.id.str.extract(r"_null_(\w+_\d)$")[0]
d["any"] = (d.calls > 0).astype(int)
W = d.pivot(index=["id", "cell"], columns="method", values="any").reset_index()
rng = np.random.default_rng(31); cells = W.cell.unique()
idx = {c: np.where(W.cell.values == c)[0] for c in cells}
boots = [np.concatenate([idx[c] for c in rng.choice(cells, len(cells))]) for _ in range(10000)]
rows = []
for m in ["per_site", "consensus", "unpaired_complete_pairs", "two_variances_welch", "two_variances_min", "unpaired", "msqrob2PTM",
          "prophosqua_model_first", "prophosqua_correct_first"]:
    k = int(W[m].sum()); n = len(W); ci = stats.binomtest(k, n).proportion_ci(method="exact")
    bs = np.array([W[m].values[b].mean() for b in boots])
    a, b = W["per_site"].values, W[m].values
    n10, n01 = int(((a == 1) & (b == 0)).sum()), int(((a == 0) & (b == 1)).sum())
    pm = stats.binomtest(n01, n01 + n10).pvalue if n01 + n10 > 0 else 1.0
    bd = np.array([(b[x] - a[x]).mean() for x in boots])
    rows.append(dict(analysis=m, comparisons=n, with_calls=k, share=k / n, exact_ci_low=ci.low, exact_ci_high=ci.high,
                     cluster_ci_low=np.quantile(bs, .025), cluster_ci_high=np.quantile(bs, .975), difference_from_per_site=(b - a).mean(),
                     diff_cluster_ci_low=np.quantile(bd, .025), diff_cluster_ci_high=np.quantile(bd, .975), only_per_site=n10,
                     only_this_analysis=n01, mcnemar_exact_p=pm))
pd.DataFrame(rows).to_csv(f"{out}/rat_no_change_uncertainty.tsv", sep="\t", index=False)

s = pd.read_excel(f"{tabs}/Table_S11_rat.xlsx", "six_vs_six")
o = pd.read_excel(f"{tabs}/Table_S12_prophosqua.xlsx", "pairing_other_datasets")
rows = [dict(comparison=f"rat {r.dataset}, 6 vs 6 (mean of 5 test sets)", r=r.r, threshold_p001=r.threshold, threshold_bh=r.threshold_bh,
             ratio_per_site_to_unpaired=r.ratio_per_site_to_unpaired_complete_pairs) for _, r in s.iterrows()]
for i in [1, 6, 7, 8]:                                   # Atg16l1 late, yeast 6 and 3 replicates (ProSer), spike-in
    r = o.iloc[i]
    rows.append(dict(comparison=f"{r.dataset}: {r.comparison}", r=r.r, threshold_p001=r.threshold_001, threshold_bh=r.threshold_bh, ratio_per_site_to_unpaired=r.ratio))
D = pd.DataFrame(rows)
D["advice_p001"] = np.where(D.r < 0, "needed", np.where((D.r - D.threshold_p001).abs() < 0.05, "neutral", np.where(D.r > D.threshold_p001, "gains power", "costs power")))
D["above_p001"] = D.r > D.threshold_p001; D["above_bh"] = D.r > D.threshold_bh; D["per_site_calls_more"] = D.ratio_per_site_to_unpaired > 1
D["agrees_p001"] = D.above_p001 == D.per_site_calls_more; D["agrees_bh"] = D.above_bh == D.per_site_calls_more
D.to_csv(f"{out}/threshold_prospective.tsv", sep="\t", index=False)
print(D[["agrees_p001", "agrees_bh"]].sum())
