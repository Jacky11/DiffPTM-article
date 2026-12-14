# Figure 1: what the usage test asks (A), the same estimate with different significant sites on the Atg16l1 data (B) and a compensated
# site (C). Panel A is a drawing. Panels B and C read the output of 2_real_data/atg16l1_seven_analyses.R:
#   atg16l1_seven_analyses.tsv.gz  the common sites of the contrast cKO vs WT at late infection, seven analyses,
#                                  Benjamini-Hochberg adjustment over these sites
#   atg16l1_suco_t849.tsv          site and protein values of Suco T849 in the eight channels of the two groups
# In panel A the reference (group 2) is on the left, as WT is in panel C: every change is group 1 minus group 2.
# Usage: python3 fig1_concept.py <folder results/atg16l1> <output folder>
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D

res, out = sys.argv[1], sys.argv[2]
for f in ("regular", "bold", "italic", "bolditalic"):
    font_manager.fontManager.addfont(f"/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-{f}.otf")
plt.rcParams.update({"font.family": "TeX Gyre Heros", "mathtext.fontset": "custom", "mathtext.rm": "TeX Gyre Heros",
                     "mathtext.it": "TeX Gyre Heros:italic", "mathtext.bf": "TeX Gyre Heros:bold", "font.size": 7,
                     "pdf.fonttype": 3, "axes.axisbelow": True})
ink, grey, light, GRID = "#222222", "#707070", "#d9d9d9", "#e6e6e6"
blue, orange, green = "#2a78d6", "#eb6834", "#1baf7a"
site_col, prot_col = "#222222", "#9a9a9a"
T, B, S = 8.5, 7.0, 6.5
FW, FH = 177 / 25.4, 146 / 25.4
fig = plt.figure(figsize=(FW, FH))
TOP = 0.515                                           # panel A occupies the figure above this height
ya = lambda v: TOP + v * (1 - TOP)                    # height inside panel A (0 to 1) to figure coordinates

# ---- A, left: three example sites -----------------------------------------------------------------------------------------
fig.text(0.004, ya(0.985), "A", fontsize=12, fontweight="bold", va="top")
fig.text(0.035, ya(0.985), "What is tested: site change minus protein change", fontsize=T, fontweight="bold", va="top")
examples = [
    ("Protein-driven", (20, 21), (17, 18), "$\\Delta^S = 1,\\ \\Delta^P = 1$", "$\\delta = 0$", "abundance changed,\nusage did not"),
    ("Usage-driven", (20, 20), (17, 18), "$\\Delta^S = 1,\\ \\Delta^P = 0$", "$\\delta = 1$", "usage increased"),
    ("Compensated", (20, 19), (17, 17), "$\\Delta^S = 0,\\ \\Delta^P = -1$", "$\\delta = 1$", "usage increased, invisible\nin site intensities"),
]
x0, w, gap = 0.04, 0.13, 0.025
for k, (title, prot, site, deltas, delta, note) in enumerate(examples):
    ax = fig.add_axes([x0 + k * (w + gap), ya(0.47), w, 0.36 * (1 - TOP)])
    ax.plot([0, 1], prot, "-o", color=prot_col, lw=1.6, ms=4)
    ax.plot([0, 1], site, "-o", color=site_col, lw=1.6, ms=4)
    ax.set_xlim(-0.35, 1.45); ax.set_ylim(16.2, 21.8)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["group 2\n(reference)", "group 1"], fontsize=S - 0.3, linespacing=0.95)
    ax.set_yticks([]); ax.tick_params(length=0, pad=2)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(light)
    ax.set_title(title, fontsize=B + 0.5, fontweight="bold", color=ink, pad=2)
    if k == 0:
        ax.set_ylabel("log2 intensity", fontsize=S, color=grey, labelpad=1)
        ax.text(1.1, prot[1], "protein", color=prot_col, fontsize=S, va="center")
        ax.text(1.1, site[1], "site", color=site_col, fontsize=S, va="center")
    cx = x0 + k * (w + gap) + w / 2
    fig.text(cx, ya(0.305), deltas, ha="center", fontsize=B, color=ink)
    fig.text(cx, ya(0.235), delta, ha="center", fontsize=B + 1, color=ink, fontweight="bold")
    fig.text(cx, ya(0.215), note, ha="center", va="top", fontsize=S, color=grey, linespacing=1.15)
fig.text(0.04, ya(0.02), "Usage change (Eq. 2): $\\delta = \\Delta^S - \\Delta^P$, site minus protein change (log2).\nEvery change is group 1 minus group 2 (in B and C, cKO minus WT).",
         fontsize=B, color=ink, va="bottom", linespacing=1.25)

# ---- A, right: the three approaches, one distinguishing step and one pairing convention each ------------------------------------
xr, bw = 0.535, 0.455
fig.text(xr, ya(0.985), "How it is tested: same estimate, different standard errors", fontsize=T, fontweight="bold", va="top")
boxes = [
    (blue, "Single model", "limma (DiffPTM)", "site and protein in one model, test of the interaction",
     "per-site pairing (default), consensus pairing, or unpaired"),
    (orange, "Model then correct", "MSstatsPTM, prophosqua model-first", "one model per fraction, then the difference of the fold changes",
     "unpaired: $\\mathrm{SE}^2 = \\mathrm{SE}_S^2 + \\mathrm{SE}_P^2$"),
    (green, "Correct then model", "msqrob2PTM, prophosqua correct-first", "site minus protein in each sample, then one model",
     "per-site pairing"),
]
bh, by0 = 0.19, 0.69
for k, (col, title, tools, how, se) in enumerate(boxes):
    yb = by0 - k * (bh + 0.03)
    fig.patches.append(FancyBboxPatch((xr, ya(yb)), bw, bh * (1 - TOP), boxstyle="round,pad=0.003,rounding_size=0.01",
                                      transform=fig.transFigure, fc="white", ec=col, lw=1.2))
    fig.text(xr + 0.012, ya(yb + bh - 0.028), title, color=col, fontsize=B + 1, fontweight="bold", va="top")
    fig.text(xr + bw - 0.012, ya(yb + bh - 0.032), tools, color=col, fontsize=S, va="top", ha="right")
    fig.text(xr + 0.012, ya(yb + bh - 0.088), how, color=ink, fontsize=B, va="top")
    fig.text(xr + 0.012, ya(yb + bh - 0.138), se, color=ink, fontsize=B, va="top")
fig.text(xr, ya(0.03), "On complete pairs with least-squares fits, all three estimate\n$\\hat\\delta = (\\bar y_1 - \\bar y_2) - (\\bar p_1 - \\bar p_2)$ (Eq. 3). A paired standard error uses\nthe covariance of site and protein within samples (Table 1).",
         fontsize=S, color=ink, va="bottom", linespacing=1.25)

# ---- B: same estimates, different calls -------------------------------------------------------------------------------------
L = pd.read_csv(f"{res}/atg16l1_seven_analyses.tsv.gz", sep="\t")
est = L.pivot(index="feature_id", columns="analysis", values="log2FC")
adj = L.pivot(index="feature_id", columns="analysis", values="adj_pvalue")
NAME = {"MSstatsPTM": "MSstatsPTM", "msqrob2PTM": "msqrob2PTM"}
COL = {"both": "#2a2a2a", "per-site model only": "#0b3d7a", "other analysis only": "#eb6834", "neither": "#d4d4d4"}
fig.text(0.004, 0.475, "B", fontsize=12, fontweight="bold", va="top")
for k, m in enumerate(["MSstatsPTM", "msqrob2PTM"]):
    ax = fig.add_axes([0.07 + k * 0.335, 0.075, 0.25, 0.25 * FW / FH])
    d = pd.DataFrame({"x": est["per_site"], "y": est[m], "a": adj["per_site"] < 0.05, "b": adj[m] < 0.05}).dropna(subset=["x", "y"])
    d["g"] = np.where(d.a & d.b, "both", np.where(d.a, "per-site model only", np.where(d.b, "other analysis only", "neither")))
    lim = [min(d.x.min(), d.y.min()) - 0.15, max(d.x.max(), d.y.max()) + 0.15]
    ax.plot(lim, lim, color="#b0b0b0", linewidth=0.5, zorder=1)
    for g, size, z in [("neither", 1.6, 2), ("both", 1.8, 3), ("per-site model only", 4.5, 4), ("other analysis only", 4.5, 5)]:
        dd = d[d.g == g]; ax.scatter(dd.x, dd.y, s=size, color=COL[g], linewidths=0, alpha=0.8 if g in ("neither", "both") else 0.95, zorder=z, rasterized=True)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal"); ax.grid(color=GRID, linewidth=0.6)
    ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_yticks([-2, -1, 0, 1, 2]); ax.tick_params(length=0, colors="#404040", labelsize=6.5)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_xlabel("per-site model: usage log2 FC, cKO − WT", fontsize=7); ax.set_ylabel(f"{NAME[m]}: usage log2 FC, cKO − WT", fontsize=7)
    ax.set_title(f"{NAME[m]} vs per-site model", fontsize=T, fontweight="bold", pad=5)
    n = d.g.value_counts()
    ax.text(0.03, 0.975, f"Pearson R = {np.corrcoef(d.x, d.y)[0, 1]:.3f}, {len(d):,} sites\nsignificant at 5% FDR in", transform=ax.transAxes, fontsize=6.4,
            color=ink, va="top", ha="left", linespacing=1.2)
    for i, (g, lab) in enumerate([("both", "both analyses"), ("per-site model only", "the per-site model only"), ("other analysis only", f"{NAME[m]} only")]):
        yy = 0.975 - 0.128 - i * 0.054
        ax.plot([0.05], [yy - 0.018], marker="o", markersize=3.4, color=COL[g], transform=ax.transAxes, clip_on=False, zorder=6)
        ax.text(0.085, yy, f"{lab}: {n.get(g, 0):,}", transform=ax.transAxes, fontsize=6.4, color=ink, va="top", ha="left")
    print(m, len(d), n.to_dict(), "calls", int(d.a.sum()), int(d.b.sum()))
# ---- C: a compensated site ----------------------------------------------------------------------------------------------------
# Values are centred on the WT mean of their own TMT mixture, as the mixture term of the models does; filled symbols are the
# channels of mixture 1 and open symbols those of mixture 2. The changes written under the title are those of the per-site model.
sc = pd.read_csv(f"{res}/atg16l1_suco_t849.tsv", sep="\t")
sc["usage"] = sc["site"] - sc["protein"]
one = L[(L.feature_id == "Q8C341_T849") & (L.analysis == "per_site")].iloc[0]
gm = sc.groupby("condition")[["site", "protein", "usage"]].mean(); dS, dP = (gm.loc["KO_Late"] - gm.loc["WT_Late"])[["site", "protein"]]
npair = sc.dropna(subset=["site", "protein"]).groupby("condition").size()
print("Suco T849: site %.2f protein %.2f usage %.2f adjusted p %.4f pairs %s" % (dS, dP, one.log2FC, one.adj_pvalue, dict(npair)))
fig.text(0.71, 0.475, "C", fontsize=12, fontweight="bold", va="top")
fig.text(0.745, 0.468, "Suco T849, a compensated site", fontsize=8, fontweight="bold", va="top", ha="left")
fig.text(0.745, 0.44, "$\\Delta^S$ = %.2f, $\\Delta^P$ = %.2f, $\\delta$ = %s%.2f\nadjusted p = %.4f, %d + %d complete pairs" % (dS, dP, "\u2212" if one.log2FC < 0 else "", abs(one.log2FC), one.adj_pvalue, npair["KO_Late"], npair["WT_Late"]),
         fontsize=6.6, color=ink, va="top", ha="left", linespacing=1.3)
for k, v in enumerate(["site", "protein", "usage"]):
    ax = fig.add_axes([0.785 + k * 0.072, 0.125, 0.062, 0.235])
    ref = sc[sc.condition == "WT_Late"].groupby("mixture")[v].mean()
    for i, g in enumerate(["WT_Late", "KO_Late"]):
        d = sc[sc.condition == g]; y = d[v].values - ref.loc[d.mixture].values; xx = i + np.linspace(-0.12, 0.12, len(y))
        for m, fc in ((1, ink), (2, "white")):
            sel = d.mixture.values == m
            ax.scatter(xx[sel], y[sel], s=13, facecolor=fc, edgecolor=ink, linewidths=0.7, zorder=3)
        ax.plot([i - 0.24, i + 0.24], [y.mean()] * 2, color="#0b3d7a", linewidth=1.4, zorder=4)
    ax.axhline(0, color="#c8c8c8", linewidth=0.8, zorder=1)
    ax.set_xlim(-0.6, 1.6); ax.set_ylim(-1.1, 1.0); ax.set_xticks([0, 1]); ax.set_xticklabels(["WT", "cKO"], fontsize=6.5)
    ax.set_yticks([-1, -0.5, 0, 0.5]); ax.grid(color=GRID, linewidth=0.6); ax.tick_params(length=0, colors="#404040", labelsize=6.5)
    if k: ax.set_yticklabels([])
    else: ax.set_ylabel("log2 value minus the WT mean\nof the same TMT mixture", fontsize=6.6, linespacing=1.0)
    for s_ in ax.spines.values(): s_.set_visible(False)
    ax.set_title(v, fontsize=7.5, fontweight="bold", pad=3)
lx = fig.add_axes([0.745, 0.012, 0.25, 0.07]); lx.axis("off"); lx.set_xlim(0, 1); lx.set_ylim(0, 1)
lx.scatter([0.03], [0.78], s=13, facecolor=ink, edgecolor=ink, linewidths=0.7); lx.text(0.07, 0.78, "mixture 1", fontsize=6.4, va="center", color="#404040")
lx.scatter([0.36], [0.78], s=13, facecolor="white", edgecolor=ink, linewidths=0.7); lx.text(0.40, 0.78, "mixture 2", fontsize=6.4, va="center", color="#404040")
lx.plot([0.67, 0.74], [0.78, 0.78], color="#0b3d7a", linewidth=1.4); lx.text(0.77, 0.78, "mean", fontsize=6.4, va="center", color="#404040")
lx.text(0.0, 0.2, "late infection, WT is the reference (group 2)", fontsize=6.4, va="center", color="#404040")
fig.savefig(f"{out}/Figure1_concept.pdf", dpi=450)
fig.savefig(f"{out}/Figure1_concept.png", dpi=300, facecolor="white")
