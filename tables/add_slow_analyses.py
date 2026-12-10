# Adds the analyses run on 9 December 2026 in the environment of the article to the supplementary tables:
#   rat, 96 comparisons without expected change: msqrob2PTM and the two analyses of prophosqua (motrpac_models.R, tag "slow")
#       -> Table S11 (null_summary), Table S13 (rat_no_change_per_comparison, levels_rat, levels_rat_per_test)
#   yeast: MSstatsPTM on the 20 ProSer hold-out splits and the 40 comparisons without change (yeast_holdout.R, tag "msstatsptm"),
#          and msqrob2PTM and the two analyses of prophosqua at several nominal levels on the ProSer splits (tag "slowlevels")
#       -> Table S5 (yeast_per_split, yeast_holdout_summary, yeast_null_summary), Table S13 (levels_yeast, levels_yeast_per_split)
# The published rows are kept as they are. A check compares the published rows with the same quantities recomputed here.
# Usage: python3 add_slow_analyses.py <folder with the published tables> <folder runA/results> <output folder>
import sys, glob, subprocess, numpy as np, pandas as pd
pub, res, out = sys.argv[1:4]
RD = dict(keep_default_na=False, na_values=[""])
def rds_to_tsv(folder, stem):          # per-test results and their "levels" attribute, through R
    code = f'''suppressPackageStartupMessages(library(data.table)); f <- list.files("{folder}", pattern = "[.]rds$", full.names = TRUE)
R <- rbindlist(lapply(f, readRDS), fill = TRUE); key <- intersect(c("dataset", "kind", "strain", "group", "draw", "split", "a", "b", "seed", "id", "n_group1", "n_samples", "r_test", "threshold_test", "d0_test", "pairs_per_group", "advice"), names(R))
L <- rbindlist(lapply(f, function(x) {{ r <- readRDS(x); if (is.null(attr(r, "levels"))) return(NULL); cbind(unique(r[, ..key]), attr(r, "levels")) }}), fill = TRUE)
fwrite(R, "{stem}_per_test.tsv", sep = "\\t"); fwrite(L, "{stem}_levels.tsv", sep = "\\t")'''
    subprocess.run(["/usr/bin/Rscript", "-e", code], check=True)
    return pd.read_csv(f"{stem}_per_test.tsv", sep="\t", **RD), pd.read_csv(f"{stem}_levels.tsv", sep="\t", **RD)
def save(src, dst, changed):           # rewrites a workbook with some sheets replaced, the others unchanged
    S = pd.read_excel(src, sheet_name=None, **RD)
    for k, v in changed.items(): S[k] = v
    with pd.ExcelWriter(dst, engine="openpyxl") as w:
        for k, v in S.items(): v.to_excel(w, sheet_name=k, index=False)
    T = pd.read_excel(dst, sheet_name=None, **RD); O = pd.read_excel(src, sheet_name=None, **RD)
    print(dst.split("/")[-1], "- sheets changed:", list(changed), "- others identical:", all(O[k].equals(T[k]) for k in O if k not in changed))

# ---------------------------------------------------------------- rat ----------------------------------------------------------------
SLOW = ["msqrob2PTM", "prophosqua_model_first", "prophosqua_correct_first"]
R, L = rds_to_tsv(f"{res}/motrpac/models_slow", f"{out}/rat_slow")
S11 = f"{pub}/Table_S11_rat.xlsx"; S13 = f"{pub}/Table_S13_low_correlation.xlsx"
ns = pd.read_excel(S11, sheet_name="null_summary", **RD)
add = R.groupby("method", sort=False).agg(test_sets=("id", "size"), calls_mean=("calls", "mean"), calls_median=("calls", "median"), calls_max=("calls", "max"),
                                          test_sets_with_calls=("calls", lambda s: int((s > 0).sum())), share_p_below_05=("p_below_05", "mean")).reset_index()
ns2 = pd.concat([ns[~ns.method.isin(SLOW)], add.set_index("method").loc[SLOW].reset_index()], ignore_index=True)
pc = pd.read_excel(S13, sheet_name="rat_no_change_per_comparison", **RD)
old = pc[pc.method.isin(SLOW)].merge(R[["id", "method", "tested", "calls"]], on=["id", "method"], suffixes=("", "_new"))
print("rat, comparisons already published for the three analyses:", len(old), "identical:", int(((old.tested == old.tested_new) & (old.calls == old.calls_new)).sum()))
pc2 = pd.concat([pc[~pc.method.isin(SLOW)], R[["dataset", "id", "method", "tested", "calls", "p_below_05"]]], ignore_index=True)
lr = pd.read_excel(S13, sheet_name="levels_rat", **RD); lpt = pd.read_excel(S13, sheet_name="levels_rat_per_test", **RD)
chk = lpt[lpt.kind == "null"].groupby(["method", "level"]).agg(comparisons=("id", "size"), with_calls=("calls", lambda s: int((s > 0).sum())), calls=("calls", "sum")).reset_index()
m = chk.merge(lr[lr.what == "comparisons without change (3 vs 3)"], on=["method", "level"], suffixes=("_re", ""))
print("levels_rat recomputed from the published per-test sheet: rows", len(m), "identical", int(((m.comparisons_re == m.comparisons) & (m.with_calls_re == m.with_calls) & (m.calls_re == m.calls)).sum()))
levs = sorted(lr.level.unique())
la = L[L.level.round(4).isin([round(v, 4) for v in levs])].groupby(["method", "level"], sort=False).agg(comparisons=("id", "size"), with_calls=("calls", lambda s: int((s > 0).sum())), calls=("calls", "sum")).reset_index()
la["what"] = "comparisons without change (3 vs 3)"; la["confirmed"] = np.nan
lr2 = pd.concat([lr, la[lr.columns]], ignore_index=True)
lpt2 = pd.concat([lpt, L.reindex(columns=lpt.columns)], ignore_index=True)
save(S11, f"{out}/Table_S11_rat.xlsx", {"null_summary": ns2})
print(ns2.round(3).to_string(index=False)); print(la.pivot(index="method", columns="level", values="with_calls").to_string())

# --------------------------------------------------------------- yeast ---------------------------------------------------------------
S5 = f"{pub}/Table_S5_yeast.xlsx"
Y, YL = rds_to_tsv(f"{res}/yeast/holdout_msstatsptm", f"{out}/yeast_msstatsptm")
have_slow = len(glob.glob(f"{res}/yeast/holdout_slowlevels/*.rds")) > 0
if have_slow:
    Z, ZL = rds_to_tsv(f"{res}/yeast/holdout_slowlevels", f"{out}/yeast_slowlevels"); YL = pd.concat([YL, ZL], ignore_index=True)
ps = pd.read_excel(S5, sheet_name="yeast_per_split", **RD); hs = pd.read_excel(S5, sheet_name="yeast_holdout_summary", **RD); nsu = pd.read_excel(S5, sheet_name="yeast_null_summary", **RD)
if have_slow:                           # the three analyses at the nominal 5 %: the new runs must give the published per-split rows
    c = ps[ps.method.isin(SLOW)].merge(Z[["id", "method", "tested", "calls", "evaluable", "concordant"]], on=["id", "method"], suffixes=("", "_new"))
    print("yeast, ProSer splits already published for the three analyses:", len(c), "identical:", int(((c.tested == c.tested_new) & (c.calls == c.calls_new) & (c.concordant == c.concordant_new)).sum()))
ps2 = pd.concat([ps[ps.method != "MSstatsPTM"], Y.reindex(columns=ps.columns)], ignore_index=True)
rng = np.random.default_rng(3)
def hold(d):
    ev, co = d.evaluable.to_numpy(float), d.concordant.to_numpy(float); n = len(d)
    b = [co[i].sum() / ev[i].sum() for i in (rng.integers(0, n, n) for _ in range(2000))]
    return pd.Series({"splits": n, "sites_tested": d.tested.mean(), "calls": d.calls.mean(), "calls_median": d.calls.median(), "calls_with_heldout_estimate": d.evaluable.mean(),
                      "sign_concordance": co.sum() / ev.sum(), "concordance_lo": np.quantile(b, 0.025), "concordance_hi": np.quantile(b, 0.975),
                      "concordance_all_tested_sites": d.all_tested_concordant.sum() / d.all_tested_evaluable.sum(),
                      "median_abs_change_test": d.median_abs_test.median(), "median_abs_change_heldout": d.median_abs_heldout.median()})
for meth in ["per_site", "unpaired_complete_pairs"]:      # check of the summary on two published analyses
    d = ps[(ps.kind == "holdout") & (ps.strain == "ProSer") & (ps.method == meth)]; h = hold(d); p = hs[(hs.strain == "ProSer") & (hs.method == meth)].iloc[0]
    print(f"check {meth}: calls {h.calls:.2f} / {p.calls:.2f}, concordance {h.sign_concordance:.4f} / {p.sign_concordance:.4f}")
yn = Y[Y.kind == "null"]; yh = Y[Y.kind == "holdout"]
nrow = pd.DataFrame([{"method": "MSstatsPTM", "splits": len(yn), "sites_tested": yn.tested.mean(), "calls_mean": yn.calls.mean(), "calls_median": yn.calls.median(), "calls_max": yn.calls.max(),
                      "splits_with_calls": int((yn.calls > 0).sum()), "share_p_below_05": yn.p_below_05.mean()}])
hrow = yh.groupby("strain").apply(hold).reset_index(); hrow["method"] = "MSstatsPTM"
hrow["confirmed_excess"] = (2 * hrow.sign_concordance - 1) * hrow.calls; hrow["null_calls_mean"] = yn.calls.mean(); hrow["null_calibrated_fdp"] = np.minimum(1, hrow.null_calls_mean / hrow.calls)
hs2 = pd.concat([hs[hs.method != "MSstatsPTM"], hrow.reindex(columns=hs.columns)], ignore_index=True); nsu2 = pd.concat([nsu[nsu.method != "MSstatsPTM"], nrow.reindex(columns=nsu.columns)], ignore_index=True)
save(S5, f"{out}/Table_S5_yeast.xlsx", {"yeast_per_split": ps2, "yeast_holdout_summary": hs2, "yeast_null_summary": nsu2})
print(hs2[hs2.strain == "ProSer"][["method", "splits", "calls", "sign_concordance", "concordance_lo", "concordance_hi"]].round(3).to_string(index=False)); print(nsu2.round(3).to_string(index=False))
ly = pd.read_excel(S13, sheet_name="levels_yeast", **RD); lyp = pd.read_excel(S13, sheet_name="levels_yeast_per_split", **RD)
def ylev(d, what, strain):
    g = d.groupby(["method", "level"], sort=False).agg(comparisons=("id", "size"), with_calls=("calls", lambda s: int((s > 0).sum())), calls_mean=("calls", "mean"), calls_median=("calls", "median"),
                                                       co=("concordant", "sum"), ev=("evaluable", "sum")).reset_index()
    g["confirmed"] = g.co / g.ev; g["what"] = what; g["strain"] = strain; return g[ly.columns]
re = ylev(lyp[(lyp.kind == "holdout") & (lyp.strain == "ProSer")], "mutant vs control (3 vs 3)", "ProSer").merge(ly, on=["method", "level", "what", "strain"], suffixes=("_re", ""))
print("levels_yeast recomputed from the published per-split sheet: rows", len(re), "identical", int((np.isclose(re.calls_mean_re, re.calls_mean) & np.isclose(re.confirmed_re, re.confirmed)).sum()))
YLs = YL[YL.level.round(4).isin([round(v, 4) for v in sorted(ly.level.unique())])]
parts = [ylev(YLs[(YLs.kind == "holdout") & (YLs.strain == "ProSer")], "mutant vs control (3 vs 3)", "ProSer")]
if (YLs.kind == "null").any(): parts.append(ylev(YLs[YLs.kind == "null"].assign(concordant=np.nan, evaluable=np.nan), "comparisons without change (3 vs 3)", "all"))
ly2 = pd.concat([ly] + parts, ignore_index=True); lyp2 = pd.concat([lyp, YLs.reindex(columns=lyp.columns)], ignore_index=True)
print(parts[0].round(3).to_string(index=False))
save(S13, f"{out}/Table_S13_low_correlation.xlsx", {"rat_no_change_per_comparison": pc2, "levels_rat": lr2, "levels_rat_per_test": lpt2, "levels_yeast": ly2, "levels_yeast_per_split": lyp2})
