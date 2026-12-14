# Figure 6: error control and sensitivity when the nominal FDR varies.
# Drawn from Table_S13_low_correlation.xlsx:
#   sheets levels_sims_real_range, levels_rat, levels_yeast  : five analyses at the nominal levels 1, 2, 5, 10 and 20 %
#   file   fdr_levels_real_range_extra.tsv (same folder)     : MSstatsPTM and prophosqua correct-first at every level
#                                                              (run_fdr_levels.R, summarise_fdr_levels.R). Without this
#                                                              file, the two analyses are shown at the nominal 5 % only,
#                                                              from the sheet per_dataset.
# Usage: python3 fig6_levels.py <folder with Table_S13_low_correlation.xlsx> <output folder>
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
                     "axes.linewidth": 0, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "xtick.major.size": 0, "ytick.major.size": 0, "pdf.fonttype": 3, "axes.axisbelow": True})
GRID, INK, SUB = "#e6e6e6", "#262626", "#404040"
T = f"{tables}/Table_S13_low_correlation.xlsx"
LV = [0.01, 0.02, 0.05, 0.10, 0.20]
pc = lambda v: f"{round(100 * v)}%"
# name, colour, line, marker, filled (filled symbols and solid lines: each site is paired with its protein)
GREY = "#8c8c8c"   # the five other analyses: thin grey lines, told apart by their symbol
STY = {"per_site": ("per-site (DiffPTM default)", "#0b3d7a", "-", "o", True),
       "consensus": ("consensus", GREY, "-", "^", True),
       "msqrob2PTM": ("msqrob2PTM", GREY, "-", "s", True),
       "unpaired_complete_pairs": ("unpaired", "#2a78d6", (0, (2.2, 2.2)), "o", False),
       "prophosqua_model_first": ("prophosqua model-first", GREY, (0, (2.2, 2.2)), "^", False),
       "MSstatsPTM": ("MSstatsPTM (5% only)", GREY, "", "s", False),
       "prophosqua_correct_first": ("prophosqua correct-first (5% only)", GREY, "", "D", True)}
PRINCIPAL = ["per_site", "unpaired_complete_pairs"]
LW = lambda m: 1.9 if m in PRINCIPAL else 0.6
CURVES = ["per_site", "consensus", "msqrob2PTM", "unpaired_complete_pairs", "prophosqua_model_first"]
EXTRA = ["MSstatsPTM", "prophosqua_correct_first"]


def mk(m, big=False):
    name, col, ls, marker, filled = STY[m]
    return dict(color=col, marker=marker, markersize=(5.6 if big else 3.2) * (1.25 if m in PRINCIPAL else 0.9), markerfacecolor=col if filled else "white",
                markeredgecolor=col, markeredgewidth=0.9 if big else 0.7)


PALE = 0.6       # opacity of the settings in which an analysis called fewer than five sites per dataset (they are also circled in grey)


def curve(ax, m, x, y, level, big_at_5=False, pale=None):
    """One analysis. `pale` marks the settings with fewer than five sites called per dataset: they are circled in grey."""
    name, col, ls, marker, filled = STY[m]
    x, y, level = np.asarray(x, float), np.asarray(y, float), np.asarray(level, float)
    pale = np.zeros(len(x), bool) if pale is None else np.asarray(pale, bool)
    if pale.any():
        ax.plot(x, y, color=col, linestyle=ls, linewidth=LW(m), alpha=PALE, zorder=4 if m in PRINCIPAL else 3)
    ax.plot(x[~pale], y[~pale], color=col, linestyle=ls, linewidth=LW(m), zorder=4 if m in PRINCIPAL else 3)
    for xi, yi, li, pi in zip(x, y, level, pale):
        ax.plot([xi], [yi], linestyle="", zorder=4, alpha=PALE if pi else 1, **mk(m, big_at_5 and abs(li - 0.05) < 1e-9))
        if pi:
            ax.plot([xi], [yi], linestyle="", marker="o", markersize=8.2, markerfacecolor="none", markeredgecolor="#7a7a7a", markeredgewidth=0.6, zorder=5)


def style(ax):
    ax.grid(color=GRID, linewidth=0.6)
    ax.tick_params(colors=SUB)


S = pd.read_excel(T, sheet_name="levels_sims_real_range")
S = S[S["level"].round(3).isin(LV)]
S = S.assign(method=S["method"].replace({"unpaired": "unpaired_complete_pairs"}))   # simulations: the unpaired model is fitted on complete pairs
rat = pd.read_excel(T, sheet_name="levels_rat")
rat = rat[rat["what"] == "comparisons without change (3 vs 3)"]
ye = pd.read_excel(T, sheet_name="levels_yeast")
ye = ye[(ye["what"] == "mutant vs control (3 vs 3)") & (ye["strain"] == "ProSer")]
P = pd.read_excel(T, sheet_name="per_dataset")
P = P[(P["scenario"] == "hetero") & (P["rho"] <= 0.3) & (P["rate"] == 0.2) & (P["pi_mcar"] == 0.5) & P["method"].isin(EXTRA)]
X = P.groupby(["n_rep", "method"]).agg(datasets=("seed", "size"), sensitivity=("sensitivity", "mean"),
                                       mean_fdp=("observed_fdr", "mean"), calls=("n_called", "mean")).reset_index()
print(X.round(4).to_string(index=False))
import os
extra_file = f"{tables}/fdr_levels_real_range_extra.tsv"      # MSstatsPTM and prophosqua correct-first at every level, if they were run
HAVE = os.path.exists(extra_file)
if HAVE:
    E = pd.read_csv(extra_file, sep="\t")
    E = E[E["method"].isin(EXTRA) & E["level"].round(3).isin(LV)]
    S = pd.concat([S, E[S.columns.intersection(E.columns)]], ignore_index=True)
    CURVES = CURVES + EXTRA
    STY["MSstatsPTM"] = ("MSstatsPTM", GREY, (0, (2.2, 2.2)), "s", False)
    STY["prophosqua_correct_first"] = ("prophosqua correct-first", GREY, "-", "D", True)
    EXTRA = []
    print(E.groupby(["n_rep", "method"])["datasets"].first())

fig = plt.figure(figsize=(177 / 25.4, 136 / 25.4))
W, G, L0 = 0.243, 0.05, 0.085
rowA, rowB, H = 0.635, 0.105, 0.270
axA = [fig.add_axes([L0 + i * (W + G), rowA, W, H]) for i in range(3)]
axB = [fig.add_axes([L0 + i * (W + G), rowB, W, H]) for i in range(2)]
axC = fig.add_axes([L0 + 2 * (W + G) + 0.045, rowB, W + 0.005, H])
titles = ["simulations, 3 samples per condition", "simulations, 5 samples per condition",
          "rat, 3 vs 3 animals, no change expected"]

# ---- A: observed against nominal level ------------------------------------------------------------------------------
for i, ax in enumerate(axA):
    style(ax)
    ax.plot([0.005, 0.5], [0.005, 0.5], color="#737373", linewidth=0.6, zorder=2)
    if i < 2:
        n = [3, 5][i]
        for m in CURVES:
            d = S[(S["n_rep"] == n) & (S["method"] == m) & (S["mean_fdp"] > 0)].sort_values("level")   # a level without any call has no FDP to show
            curve(ax, m, d["level"], d["mean_fdp"], d["level"], pale=d["calls"] < 5)
        for m in EXTRA:
            d = X[(X["n_rep"] == n) & (X["method"] == m) & (X["calls"] >= 5)]
            if len(d):
                ax.plot([0.05], d["mean_fdp"], linestyle="", zorder=5, **mk(m, True))
        ylab = "mean false discovery proportion"
    else:
        for m in ["per_site", "consensus", "msqrob2PTM", "prophosqua_correct_first", "unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first"]:                      # the analyses present in the sheet
            d = rat[rat["method"] == m].sort_values("level")
            d = d[d["level"].round(3).isin(LV)]
            curve(ax, m, d["level"], d["with_calls"] / d["comparisons"], d["level"])
        ylab = "mock analyses with a significant site"
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(LV)
    ax.set_xticklabels([pc(v) for v in LV])
    ax.set_yticks([0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.40])
    ax.set_yticklabels(["0.5%"] + [pc(v) for v in [0.01, 0.02, 0.05, 0.10, 0.20, 0.40]] if i != 1 else [])
    if i == 2:                                   # another quantity than in the two other panels: its own axis, on the right
        ax.yaxis.tick_right(); ax.yaxis.set_label_position("right")
        ax.set_ylabel("mock analyses with a significant site", fontsize=7.4)
    ax.minorticks_off()
    ax.set_xlim(0.0085, 0.235)
    ax.set_ylim(0.0024, 0.70)
    ax.set_title(titles[i], fontsize=7.4, color=INK, pad=4)
    ax.set_xlabel("nominal FDR level")
axA[0].set_ylabel("observed mean false discovery proportion", fontsize=7.4)
axA[0].text(0.128, 0.0125, "observed =\nnominal", fontsize=6.3, color=SUB, ha="center", va="center", linespacing=0.9)
axA[0].plot([0.0102], [0.50], linestyle="", marker="o", markersize=8.2, markerfacecolor="none", markeredgecolor="#7a7a7a", markeredgewidth=0.6)
axA[0].text(0.0122, 0.50, "fewer than 5 significant sites per dataset", fontsize=6.1, color=SUB, ha="left", va="center")
axA[0].text(0.0092, 0.32, "per-site model and msqrob2PTM:\nno significant site at 1% and 2%", fontsize=6.1, color=SUB, ha="left", va="top", linespacing=1.15)
fig.text(0.008, rowA + H + 0.035, "A", fontsize=13, fontweight="bold", va="bottom")

# ---- B: sensitivity against the observed error rate -------------------------------------------------------------------
for i, ax in enumerate(axB):
    style(ax)
    n = [3, 5][i]
    ax.axvline(0.05, color="#404040", linestyle=(0, (1, 2.5)), linewidth=0.7, zorder=2)
    for m in CURVES:
        d = S[(S["n_rep"] == n) & (S["method"] == m) & (S["calls"] > 0)].sort_values("level")
        curve(ax, m, d["mean_fdp"], d["sensitivity"], d["level"], big_at_5=True, pale=d["calls"] < 5)
    for m in EXTRA:
        d = X[(X["n_rep"] == n) & (X["method"] == m)]
        ax.plot(d["mean_fdp"], d["sensitivity"], linestyle="", zorder=5, **mk(m, True))
    ax.set_xlim(0, 0.24)
    ax.set_ylim(0, 0.6)
    ax.set_xticks([0, 0.05, 0.10, 0.15, 0.20])
    ax.set_xticklabels([pc(v) for v in [0, 0.05, 0.10, 0.15, 0.20]])
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_yticklabels(["0.0", "0.2", "0.4", "0.6"] if i == 0 else [])
    ax.set_title(titles[i], fontsize=7.4, color=INK, pad=4)
    ax.set_xlabel("observed mean false\ndiscovery proportion", linespacing=1.0)
axB[0].set_ylabel("sensitivity")
fig.text(0.008, rowB + H + 0.035, "B", fontsize=13, fontweight="bold", va="bottom")

# ---- C: yeast -----------------------------------------------------------------------------------------------------------
style(axC)
for m in ["per_site", "consensus", "msqrob2PTM", "prophosqua_correct_first", "unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first"]:
    d = ye[ye["method"] == m].sort_values("level")
    d = d[d["level"].round(3).isin(LV)]
    curve(axC, m, d["calls_mean"], d["confirmed"], d["level"], big_at_5=True)
axC.set_xscale("log")
axC.set_xticks([10, 30, 100, 300, 1000, 3000])
axC.set_xticklabels(["10", "30", "100", "300", "1000", "3000"])
axC.minorticks_off()
axC.set_ylim(0.745, 0.97)
axC.set_yticks(np.arange(0.75, 0.951, 0.05))
axC.set_yticklabels([pc(v) for v in np.arange(0.75, 0.951, 0.05)])
axC.set_title("yeast, 3 vs 3 replicates", fontsize=7.4, color=INK, pad=4)
axC.set_xlabel("significant sites (mean of 20 splits)")
axC.set_ylabel("confirmed by held-out replicates", fontsize=7.4)
fig.text(L0 + 2 * (W + G) - 0.035, rowB + H + 0.035, "C", fontsize=13, fontweight="bold", va="bottom")

# ---- legend between the two rows, grouped by pairing ---------------------------------------------------------------------
def handle(m):
    if HAVE or m in CURVES:
        return Line2D([], [], linestyle=STY[m][2] if STY[m][2] != "" else "none", linewidth=LW(m), label=STY[m][0].replace(" (5% only)", ""), **mk(m))
    return Line2D([], [], linestyle="none", label=STY[m][0], **mk(m, True))
GROUPS = [("site paired with its protein:", ["per_site", "consensus", "msqrob2PTM", "prophosqua_correct_first"], 0.520),
          ("site and protein not paired:", ["unpaired_complete_pairs", "MSstatsPTM", "prophosqua_model_first"], 0.490)]
for title, ms, y in GROUPS:
    fig.text(0.035, y, title, fontsize=7.1, color=INK, ha="left", va="center")
    fig.legend(handles=[handle(m) for m in ms], loc="center left", bbox_to_anchor=(0.215, y), ncol=4, frameon=False, fontsize=7.1,
               handlelength=2.3, columnspacing=1.0, handletextpad=0.5, borderaxespad=0, borderpad=0)
fig.savefig(f"{out}/Figure6_levels.pdf")
fig.savefig(f"{out}/Figure6_levels.png", dpi=300, facecolor="white")
