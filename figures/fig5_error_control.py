# Figure 5: error control checked in real data (5% FDR).
# Drawn from the supplementary tables:
#   Table_S11_rat.xlsx   sheets seven_analyses_per_dataset, null_summary, unpaired_check_per_test
#   Table_S5_yeast.xlsx  sheets yeast_holdout_summary, yeast_per_split
# Panel A has a legend for the size of the points (number of calls in the dataset) and a two-part axis that enlarges the
# band above 0.8, the panels say which analyses they show, panel C names the analyses in a key and the axis of panel D
# states its scale.
# Usage: python3 fig5_error_control.py <folder with the two tables> <output folder>
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

tables, out = sys.argv[1], sys.argv[2]
for f in ["texgyreheros-regular.otf", "texgyreheros-bold.otf"]:
    try:
        fm.fontManager.addfont("/usr/share/texmf/fonts/opentype/public/tex-gyre/" + f)
    except Exception:
        pass
plt.rcParams.update({"font.family": ["TeX Gyre Heros", "Liberation Sans", "DejaVu Sans"], "font.size": 7.5,
                     "axes.linewidth": 0, "axes.labelsize": 8.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "xtick.major.size": 0, "ytick.major.size": 0, "pdf.fonttype": 3, "axes.axisbelow": True})
GRID, INK, SUB = "#e6e6e6", "#262626", "#404040"
forms = {"per_site": "per-site", "consensus": "consensus", "unpaired_complete_pairs": "unpaired",
         "MSstatsPTM": "MSstatsPTM", "prophosqua_model_first": "prophosqua\nmodel-first", "msqrob2PTM": "msqrob2PTM",
         "prophosqua_correct_first": "prophosqua\ncorrect-first", "unpaired": "unpaired,\nall values"}
cols = {"per_site": "#0b3d7a", "consensus": "#5b9be6", "unpaired_complete_pairs": "#2a78d6", "unpaired": "#8c8c8c",
        "MSstatsPTM": "#eb6834", "prophosqua_model_first": "#8e5bc4", "msqrob2PTM": "#1baf7a",
        "prophosqua_correct_first": "#5a2d91"}
mod_col = {"PHOSPHO": "#0b3d7a", "ACETYL": "#1baf7a", "UBIQ": "#eb6834"}
mod_name = {"ACETYL": "acetylation", "PHOSPHO": "phosphorylation", "UBIQ": "ubiquitylation"}
flat = lambda m: forms[m].replace("\n", " ")
rng = np.random.default_rng(3)


def read(f, s):
    return pd.read_excel(f"{tables}/{f}", sheet_name=s, keep_default_na=False, na_values=[""])


def style(ax, grid="y"):
    ax.grid(axis=grid, color=GRID, linewidth=0.6)
    ax.tick_params(colors=SUB)


def tag(ax, letter, subtitle, x):
    top = ax.get_position().y1
    fig.text(x, top + 0.043, letter, fontsize=13, fontweight="bold", va="bottom", ha="left", color="black")
    fig.text(x + 0.012, top + 0.008, subtitle, fontsize=7.3, color=SUB, va="bottom", ha="left", linespacing=1.15)


fig = plt.figure(figsize=(177 / 25.4, 190 / 25.4))
RECT = {"A": [0.115, 0.715, 0.700, 0.195], "B1": [0.205, 0.430, 0.300, 0.150], "B2": [0.635, 0.430, 0.350, 0.150],
        "C": [0.115, 0.062, 0.345, 0.205], "D": [0.655, 0.062, 0.330, 0.205]}

# ---- A: rat, six females against six males, calls confirmed by the animals of the other groups --------------------
sed = read("Table_S11_rat.xlsx", "seven_analyses_per_dataset")
sed["assay"] = sed["dataset"].str.split("_").str[0]
order = list(forms)
tot = sed.groupby("method").agg(conc=("concordant", "sum"), ev=("evaluable", "sum"), calls=("calls", "sum"))
tot["confirmed"] = tot["conc"] / tot["ev"]
A = sed[sed["evaluable"] >= 10]
area = lambda n: 2.0 + 62.0 * np.asarray(n, float) / 2500.0          # area of a point, proportional to its calls
ax = fig.add_axes(RECT["A"])
style(ax)
BRK, LOW, SHARE = 0.80, 0.36, 0.25
fwd = lambda y: np.where(np.asarray(y, float) < BRK, (np.asarray(y, float) - LOW) / (BRK - LOW) * SHARE, SHARE + (np.asarray(y, float) - BRK) / (1.07 - BRK) * (1 - SHARE))
inv = lambda z: np.where(np.asarray(z, float) < SHARE, LOW + np.asarray(z, float) / SHARE * (BRK - LOW), BRK + (np.asarray(z, float) - SHARE) / (1 - SHARE) * (1.07 - BRK))
ax.set_yscale("function", functions=(fwd, inv))
ax.axhspan(LOW, BRK, color="#f4f4f4", zorder=0)
ax.axhline(0.5, color="#999999", linestyle=(0, (1, 3)), linewidth=0.6)
for i, m in enumerate(order):
    d = A[A["method"] == m]
    x = i + rng.uniform(-0.17, 0.17, len(d))
    ax.scatter(x, d["confirmed"], s=area(d["calls"]), c=[mod_col[a] for a in d["assay"]], alpha=0.75, linewidths=0,
               zorder=3)
    ax.plot([i - 0.31, i + 0.31], [tot.loc[m, "confirmed"]] * 2, color=INK, linewidth=1.6, solid_capstyle="butt",
            zorder=4)
    ax.text(i, 1.05, f"{int(tot.loc[m, 'calls']):,}", ha="center", va="center", fontsize=6.6, color=INK)
ax.text(7.45, 0.515, "a false positive is confirmed half of the time", ha="right", va="bottom", fontsize=6.4, color=SUB)
ax.text(-0.52, 0.775, "scale compressed below 0.8", ha="left", va="top", fontsize=6.2, color=SUB)
# explicit axis break: two short slashes on the left edge and a dashed line where the scale changes
ax.axhline(BRK, color="#b5b5b5", linewidth=0.6, linestyle=(0, (4, 2)), zorder=1)
_yb = float((fwd(BRK) - fwd(0.36)) / (fwd(1.07) - fwd(0.36)))
for dy in (-0.009, 0.009):
    ax.plot([-0.002, 0.016], [_yb + dy - 0.007, _yb + dy + 0.007], transform=ax.transAxes, color=INK,
            linewidth=0.9, clip_on=False, zorder=6)
ax.set_xticks(range(len(order)))
ax.set_xticklabels([forms[m] for m in order], fontsize=6.3, linespacing=0.9)
ax.set_xlim(-0.6, 7.6)
ax.set_ylim(0.36, 1.07)
ax.set_yticks([0.4, 0.6, 0.8, 0.85, 0.9, 0.95, 1.0])
ax.set_yticklabels(["0.4", "0.6", "0.80", "0.85", "0.90", "0.95", "1.00"])
ax.minorticks_off()
ax.set_ylabel("confirmed in sign\nby the held-out animals")
h1 = [Line2D([], [], marker="o", linestyle="", markersize=4.6, markerfacecolor=mod_col[k], markeredgewidth=0,
             alpha=0.8, label=mod_name[k]) for k in ["ACETYL", "PHOSPHO", "UBIQ"]]
l1 = ax.legend(handles=h1, loc="upper left", bbox_to_anchor=(1.015, 1.0), frameon=False, fontsize=6.6,
               title="one point per dataset", title_fontsize=6.6, handletextpad=0.3, labelspacing=0.35,
               borderpad=0.5, facecolor="white", edgecolor="none", framealpha=1, alignment="left")
ax.add_artist(l1)
h2 = [Line2D([], [], marker="o", linestyle="", markersize=np.sqrt(area(n)), markerfacecolor="#777777",
             markeredgewidth=0, label=f"{n:,}") for n in [10, 500, 2000]]
ax.legend(handles=h2, loc="upper left", bbox_to_anchor=(1.015, 0.52), frameon=False, fontsize=6.6,
          title="size of a point:\nsignificant sites", title_fontsize=6.6, handletextpad=0.5,
          labelspacing=0.5, borderpad=0.5, facecolor="white", edgecolor="none", framealpha=1, alignment="left")
tag(ax, "A", "rat, females vs males, 6 vs 6 (sedentary group), the seven analyses and the unpaired model on all "
             "values.\nPoints: datasets with ten significant sites or more. Bar: the significant sites of the 11 datasets pooled, with their "
             "number at the top", x=0.012)

# ---- B: rat, comparisons in which no change is expected ------------------------------------------------------------
N = read("Table_S11_rat.xlsx", "null_summary")
ordB = ["per_site", "consensus", "unpaired_complete_pairs", "prophosqua_model_first", "msqrob2PTM", "prophosqua_correct_first", "unpaired"]
N = N.set_index("method").loc[ordB]
ax = fig.add_axes(RECT["B1"])
style(ax, "x")
y = np.arange(len(ordB))[::-1]
ax.barh(y, N["test_sets_with_calls"] / N["test_sets"], height=0.66, color=[cols[m] for m in ordB], zorder=3)
for yi, m in zip(y, ordB):
    ax.text(N.loc[m, "test_sets_with_calls"] / N.loc[m, "test_sets"] + 0.006, yi,
            f"{N.loc[m, 'test_sets_with_calls']} of {N.loc[m, 'test_sets']}", va="center", fontsize=6.9, color=INK)
ax.axvline(0.05, color="#555555", linestyle=(0, (1, 2.5)), linewidth=0.7, zorder=4)
ax.text(0.056, len(ordB) - 0.48, "expected at a 5% FDR", ha="left", va="bottom", fontsize=6.4, color=SUB)
ax.set_yticks(y)
ax.set_yticklabels([flat(m) for m in ordB], fontsize=6.9)
ax.set_xticks([0, 0.1, 0.2, 0.3])
ax.set_xticklabels(["0%", "10%", "20%", "30%"])
ax.set_xlim(0, 0.42)
ax.set_ylim(-0.55, len(ordB) + 0.05)
ax.set_xlabel("mock analyses with at least one significant site")
tag(ax, "B", "rat, no change expected: 3 vs 3 animals of one sex and group\n(96 comparisons), six analyses "
             "and the unpaired model on all values", x=0.012)

uc = read("Table_S11_rat.xlsx", "unpaired_check_per_test")
uc = uc[uc["class"] != "other"]
ordU = ["per_site", "unpaired_complete_pairs", "unpaired"]
classes = ["complete pairs", "fewer site values"]
ax = fig.add_axes(RECT["B2"])
style(ax)
ax.axhline(1, color="#555555", linestyle=(0, (1, 2.5)), linewidth=0.7)
for ci, c in enumerate(classes):
    for mi, m in enumerate(ordU):
        d = uc[(uc["class"] == c) & (uc["method"] == m)]
        per = d.groupby("dataset")[["below_001", "tests"]].sum()
        r = per["below_001"] / per["tests"] / 0.001
        r = r[r > 0]
        x0 = ci + (mi - 1) * 0.25
        ax.scatter(x0 + rng.uniform(-0.035, 0.035, len(r)), r, s=7, color=cols[m], alpha=0.55, linewidths=0, zorder=3)
        pooled = d["below_001"].sum() / d["tests"].sum() / 0.001
        ax.plot([x0 - 0.1, x0 + 0.1], [pooled] * 2, color=cols[m], linewidth=1.8, solid_capstyle="butt", zorder=4)
ax.set_yscale("log", base=2)
ax.set_yticks([0.5, 1, 2, 4, 8])
ax.set_yticklabels(["0.5", "1", "2", "4", "8"])
ax.minorticks_off()
ax.set_ylim(0.3, 12)
ax.set_xlim(-0.5, 1.5)
ax.set_xticks([0, 1])
ax.set_xticklabels(["site and protein\nhave the same values", "site has fewer values\nthan its protein"],
                   fontsize=6.9, linespacing=0.95)
ax.set_ylabel("p-values below 0.001 /\nnominal number")
ax.legend(handles=[Line2D([], [], color=cols[m], linewidth=1.8, marker="o", markersize=2.6, label=flat(m))
                   for m in ordU], loc="upper center", bbox_to_anchor=(0.5, -0.27), ncol=3, frameon=False,
          fontsize=6.6, handlelength=1.6, columnspacing=1.2, handletextpad=0.4)
fig.text(0.565, ax.get_position().y1 + 0.008, "same comparisons. Points: datasets.\nBars: the 11 datasets pooled",
         fontsize=7.3, color=SUB, va="bottom", ha="left", linespacing=1.15)

# ---- C: yeast, calls confirmed by the held-out replicates ----------------------------------------------------------
H = read("Table_S5_yeast.xlsx", "yeast_holdout_summary")
H = H[(H["strain"] == "ProSer") & (H["method"] != "unpaired")].set_index("method")
ax = fig.add_axes(RECT["C"])
style(ax, "both")
lab = {"per_site": ("hi", 0, 2.5, "center", "bottom"), "consensus": ("lo", 3, -2.5, "left", "top"),
       "unpaired_complete_pairs": ("hi", 2, 2.5, "left", "bottom"), "MSstatsPTM": ("hi", 0, 2.5, "center", "bottom"),
       "prophosqua_model_first": ("lo", 7, -2.5, "right", "top"), "msqrob2PTM": ("lo", 0, -2.5, "center", "top"),
       "prophosqua_correct_first": ("mid", -6, 0, "right", "center")}
for m in H.index:
    r = H.loc[m]
    ax.plot([r["calls"]] * 2, [r["concordance_lo"], r["concordance_hi"]], color=cols[m], linewidth=1.1, zorder=3)
    ax.scatter(r["calls"], r["sign_concordance"], s=26, color=cols[m], zorder=4, linewidths=0)
# key in the empty part of the panel, the analyses in the order of their number of calls (left to right in the plot)
keyC = sorted(H.index, key=lambda m: H.loc[m, "calls"])
ax.legend(handles=[Line2D([], [], marker="o", linestyle="-", linewidth=1.1, markersize=4.6, color=cols[m], markeredgewidth=0,
                          label=f"{flat(m)} ({H.loc[m, 'calls']:,.0f})") for m in keyC],
          loc="lower left", bbox_to_anchor=(0.0, 0.015), ncol=1, frameon=True, facecolor="white", edgecolor="none", framealpha=0.9,
          fontsize=6.2, handlelength=1.2, handletextpad=0.5, labelspacing=0.2, borderpad=0.25,
          title="analysis (significant sites), left to right", title_fontsize=6.2, alignment="left")
ax.set_xscale("log")
ax.set_xticks([50, 100, 300, 1000])
ax.set_xticklabels(["50", "100", "300", "1000"])
ax.minorticks_off()
ax.set_xlim(36, 1600)
ax.set_ylim(0.742, 0.985)
ax.set_yticks([0.80, 0.85, 0.90, 0.95])
ax.set_xlabel("significant sites on the test half (mean of 20 splits)")
ax.set_ylabel("confirmed in sign\nby the held-out half")
tag(ax, "C", "yeast, ProSer strain vs control, 3 vs 3 replicates.\nBars: 95% bootstrap intervals over the splits",
    x=0.012)

# ---- D: yeast, comparisons in which no change is expected ----------------------------------------------------------
P = read("Table_S5_yeast.xlsx", "yeast_per_split")
P = P[(P["kind"] == "null") & (P["method"] != "unpaired")]
ordD = ["per_site", "consensus", "unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first", "msqrob2PTM",
        "prophosqua_correct_first"]
ax = fig.add_axes(RECT["D"])
style(ax, "x")
y = np.arange(len(ordD))[::-1]
for yi, m in zip(y, ordD):
    c = P.loc[P["method"] == m, "calls"].to_numpy(float)
    ax.scatter(np.log1p(c), yi + rng.uniform(-0.18, 0.18, len(c)), s=6.5, color=cols[m], alpha=0.6, linewidths=0,
               zorder=3)
    med = np.median(c)
    ax.plot([np.log1p(med)] * 2, [yi - 0.3, yi + 0.3], color=INK, linewidth=1.8, solid_capstyle="butt", zorder=4)
    ax.text(np.log1p(5200), yi, f"{med:g}", ha="right", va="center", fontsize=7.1, color=INK)
ticks = [0, 1, 3, 10, 30, 100, 300, 1000]
ax.set_xticks(np.log1p(ticks))
ax.set_xticklabels([str(t) for t in ticks])
ax.set_xlim(np.log1p(-0.12), np.log1p(5600))
ax.set_ylim(-0.6, len(ordD) - 0.4)
ax.set_yticks(y)
ax.set_yticklabels([flat(m) for m in ordD], fontsize=7.1)
ax.set_xlabel("significant sites in mock analyses\n(axis: logarithm of 1 + count)")
tag(ax, "D", "yeast, 3 vs 3 replicates of one strain (40 comparisons).\nBar and number: median", x=0.495)

fig.savefig(f"{out}/Figure5_error_control.pdf")
fig.savefig(f"{out}/Figure5_error_control.png", dpi=300, facecolor="white")
print(tot[["confirmed", "calls"]].round(3).to_string())
