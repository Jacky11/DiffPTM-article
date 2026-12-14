# Figure 4: simulations with the variances of real datasets (additional_checks/realistic_ratio_sims.R and
# realistic_ratio_summary.R). 36 settings: site-to-protein variance ratios of about 3, 6, 10 and 25, three correlations of
# the biological sample effects, and three, four and five samples per condition. Nominal FDR of 5 %.
#   A  sensitivity of the per-site model minus that of the unpaired model, against the distance of the median effective
#      correlation of the setting to the threshold r* (Eq. 10)
#   B  the same against the unpaired model with corrected degrees of freedom and the threshold r*c (Eq. 11)
#   C  mean false discovery proportion of each setting, by position of the median r relative to the two thresholds
#   D  sensitivity against the number of samples per condition, below both thresholds (rho_bio = 0)
# Usage: python3 fig4_realistic.py <realistic_ratio_by_setting.tsv> <output folder>
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

tsv, out = sys.argv[1], sys.argv[2]
for f in ["texgyreheros-regular.otf", "texgyreheros-bold.otf", "texgyreheros-italic.otf"]:
    try:
        fm.fontManager.addfont("/usr/share/texmf/fonts/opentype/public/tex-gyre/" + f)
    except Exception:
        pass
plt.rcParams.update({"font.family": ["TeX Gyre Heros", "Liberation Sans", "DejaVu Sans"], "font.size": 7.5, "axes.linewidth": 0,
                     "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "xtick.major.size": 0, "ytick.major.size": 0,
                     "pdf.fonttype": 3, "axes.axisbelow": True})
GRID, INK, SUB = "#e6e6e6", "#262626", "#404040"
COL = {"per_site": "#0b3d7a", "unpaired": "#2a78d6", "unpaired_corrected": "#b0307a"}
NAME = {"per_site": "per-site model", "unpaired": "unpaired model", "unpaired_corrected": "unpaired model,\ncorrected degrees of freedom"}
MARK = {"per_site": "o", "unpaired": "o", "unpaired_corrected": "^"}
NCOL = {3: "#f0a35e", 4: "#c8553d", 5: "#6b1d1d"}          # samples per condition: one hue, light to dark

d = pd.read_csv(tsv, sep="\t")
key = ["variance_ratio_target", "rho_bio", "samples_per_condition"]
w = d.pivot_table(index=key, columns="method", values=["sensitivity", "mean_fdp", "fdp_lower", "fdp_upper"]).reset_index()
s = d[d.method == "per_site"].set_index(key)[["median_r", "threshold", "threshold_corrected_df", "median_variance_ratio"]].reset_index()
w = w.merge(s, on=key) if False else pd.concat([w, s[["median_r", "threshold", "threshold_corrected_df", "median_variance_ratio"]]], axis=1)
w.columns = ["_".join([str(c) for c in col if c != ""]) if isinstance(col, tuple) else col for col in w.columns]
n_data = int(d.datasets.iloc[0])

fig = plt.figure(figsize=(7.0, 5.9))
gs = fig.add_gridspec(2, 2, left=0.105, right=0.985, top=0.905, bottom=0.085, hspace=0.46, wspace=0.30)


def base(ax, tag, title):
    ax.grid(True, color=GRID, lw=0.6)
    ax.text(-0.16, 1.13, tag, transform=ax.transAxes, fontsize=12, fontweight="bold", color="black", va="bottom")
    ax.text(0.0, 1.035, title, transform=ax.transAxes, fontsize=7.6, color=INK, va="bottom", linespacing=1.05)


def gain(ax, other, thr, tag, title, xlab):
    base(ax, tag, title)
    x = w["median_r"] - w[thr]; y = w["sensitivity_per_site"] - w["sensitivity_" + other]
    ax.axvline(0, color="#8c8c8c", lw=0.8); ax.axhline(0, color="#8c8c8c", lw=0.8)
    for n in (3, 4, 5):
        i = w.samples_per_condition == n
        ax.scatter(x[i], y[i], s=26, color=NCOL[n], edgecolor="white", linewidth=0.6, zorder=3)
    ax.set_xlabel(xlab); ax.set_ylabel("sensitivity of the per-site model\nminus that of the " + ("unpaired model" if other == "unpaired" else "corrected unpaired model"))
    lim = max(0.17, float(np.abs(y).max()) * 1.12); ax.set_ylim(-lim, lim)
    ax.set_xlim(-0.33, 0.33)
    ax.text(0.015, 0.965, "above 0: pairing gains power", transform=ax.transAxes, ha="left", va="top", fontsize=7, color=SUB)
    ax.text(0.985, 0.035, "below 0: pairing costs power", transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=SUB)


axA = fig.add_subplot(gs[0, 0])
gain(axA, "unpaired", "threshold", "A", "Per-site model against the unpaired model", "median r of the setting minus the threshold r*")
axA.legend(handles=[Line2D([], [], marker="o", ls="", color=NCOL[n], markeredgecolor="white", markersize=5.5, label=f"{n} samples per condition") for n in (3, 4, 5)],
           loc="lower right", bbox_to_anchor=(1.0, 0.07), frameon=False, fontsize=6.8, handletextpad=0.2, borderaxespad=0.2, labelspacing=0.25)
axB = fig.add_subplot(gs[0, 1])
gain(axB, "unpaired_corrected", "threshold_corrected_df", "B", "Per-site model against the unpaired model\nwith corrected degrees of freedom", "median r of the setting minus the threshold r*c")

# C: mean FDP of each setting by zone
axC = fig.add_subplot(gs[1, 0]); base(axC, "C", f"Mean false discovery proportion of each setting ({n_data} datasets)\nshort lines: mean over the settings")
zone = np.where(w.median_r >= w.threshold, 2, np.where(w.median_r >= w.threshold_corrected_df, 1, 0))
rng = np.random.default_rng(4)
for z in range(3):
    for j, m in enumerate(["per_site", "unpaired", "unpaired_corrected"]):
        v = w.loc[zone == z, "mean_fdp_" + m].values; x0 = z + (j - 1) * 0.26
        axC.scatter(x0 + rng.uniform(-0.07, 0.07, len(v)), v, s=15, marker=MARK[m], facecolor=COL[m] if m != "unpaired" else "white", edgecolor=COL[m], linewidth=0.9, alpha=0.9, zorder=3)
        axC.plot([x0 - 0.1, x0 + 0.1], [np.mean(v)] * 2, color=COL[m], lw=1.8, zorder=4)
axC.axhline(0.05, color="#404040", lw=0.8, ls=(0, (1, 2)))
axC.set_xticks([0, 1, 2]); axC.set_xticklabels(["median r\nbelow r*c", "between\nr*c and r*", "median r\nabove r*"], fontsize=7.3)
axC.set_ylabel("mean FDP (nominal 0.05)"); axC.set_ylim(0, max(0.125, float(w.filter(like="mean_fdp").values.max()) * 1.08)); axC.set_xlim(-0.5, 2.5); axC.grid(axis="x", visible=False)
axC.legend(handles=[Line2D([], [], marker=MARK[m], ls="", color=COL[m], markerfacecolor=COL[m] if m != "unpaired" else "white", markersize=4.8, label=NAME[m].replace("\n", " ")) for m in COL],
           loc="upper right", frameon=False, fontsize=6.8, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)

# D: sensitivity against the number of samples, below both thresholds
axD = fig.add_subplot(gs[1, 1]); base(axD, "D", "Sensitivity when the median r is below both thresholds\n(biological sample effects of site and protein uncorrelated)")
lo = w[w.rho_bio == 0]
for k in sorted(lo.variance_ratio_target.unique()):
    g = lo[lo.variance_ratio_target == k].sort_values("samples_per_condition")
    for m, ls in (("per_site", "-"), ("unpaired_corrected", (0, (4, 2)))):
        axD.plot(g.samples_per_condition, g["sensitivity_" + m], color=COL[m], lw=1.5, ls=ls, marker=MARK[m], markersize=4.2, markeredgecolor="white", markeredgewidth=0.5, zorder=3)
    yk = float(g["sensitivity_per_site"].iloc[-1] + g["sensitivity_unpaired_corrected"].iloc[-1]) / 2
    axD.text(5.1, yk, "variance ratio " + (f"{g.median_variance_ratio.mean():.1f}" if g.median_variance_ratio.mean() < 3 else f"{g.median_variance_ratio.mean():.0f}"), fontsize=6.8, color=INK, va="center")
axD.set_xticks([3, 4, 5]); axD.set_xlim(2.85, 6.25); axD.set_ylim(0, 1); axD.set_xlabel("samples per condition", x=0.32); axD.set_ylabel("sensitivity")
axD.legend(handles=[Line2D([], [], color=COL["per_site"], lw=1.5, marker="o", markersize=4, label="per-site model"),
                    Line2D([], [], color=COL["unpaired_corrected"], lw=1.5, ls=(0, (4, 2)), marker="^", markersize=4, label="unpaired model,\ncorrected degrees\nof freedom")],
           loc="lower right", frameon=False, fontsize=6.8, handlelength=2.6, borderaxespad=0.2, labelspacing=0.4)
fig.savefig(f"{out}/Figure4_realistic.pdf"); fig.savefig(f"{out}/Figure4_realistic.png", dpi=300, facecolor="white")
