# Table of Contents graphic for the Journal of Proteome Research (3.25 x 1.75 in), redrawn in Python from fig_toc.R.
# Left: the three approaches give one estimate of the usage change. Right: the expected variance estimate relative to the
# true variance (1/lambda^2 of Eq. 9) against the effective site-protein correlation, with the range of the medians of the
# 14 datasets (grey band, from Table S11, sheet correlation_14_datasets). The label of the unpaired curve states the
# direction of the variance bias drawn here (Eq. 9): too large when r > 0, too small when r < 0.
# The logo of the package (man/figures/logo.png) is placed at the bottom left (layout "side", default) or in the upper-left corner of the plot ("inset").
# Usage: python3 fig_toc.py <Table_S11_rat.xlsx> <output folder> <logo.png of the DiffPTM package> [side|inset]
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch
t11, out, logo_png = sys.argv[1], sys.argv[2], sys.argv[3]
layout = sys.argv[4] if len(sys.argv) > 4 else "side"   # side: large logo beside the conclusion; inset: logo in the empty corner of the plot
for f in ("regular", "bold"):
    font_manager.fontManager.addfont(f"/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-{f}.otf")
plt.rcParams.update({"font.family": "TeX Gyre Heros", "pdf.fonttype": 42, "font.size": 6})
med = pd.read_excel(t11, sheet_name="correlation_14_datasets")["median_r"]; band = (med.min(), med.max())
per, unp = "#0b3d7a", "#eb6834"
fig = plt.figure(figsize=(3.25, 1.75))
axL = fig.add_axes([0.0, 0.0, 0.42, 1.0]); axL.set_xlim(0, 1); axL.set_ylim(0, 1); axL.axis("off")
for y, txt, col in [(0.905, "single model", "#2a78d6"), (0.755, "model, then correct", "#eb6834"), (0.605, "correct, then model", "#1baf7a")]:
    axL.add_patch(FancyBboxPatch((0.06, y - 0.06), 0.88, 0.12, boxstyle="round,pad=0,rounding_size=0.03", fc="white", ec=col, lw=0.8))
    axL.text(0.5, y, txt, ha="center", va="center", color=col, fontsize=6.2, fontweight="bold")
logo = plt.imread(logo_png); asp = logo.shape[1] / logo.shape[0] * 1.75 / 3.25   # logo of the R package (man/figures/logo.png)
if layout == "side":
    axL.annotate("", xy=(0.78, 0.43), xytext=(0.78, 0.535), arrowprops=dict(arrowstyle="-|>", color="#4d4d4d", lw=0.6, mutation_scale=6))
    axL.text(0.78, 0.27, "same PTM\nusage change,\ndifferent\nuncertainty", ha="center", va="center", fontsize=5.8, color="#1a1a1a", linespacing=1.0)
    h = 0.46; axI = fig.add_axes([0.008, 0.015, h * asp, h])
else:
    axL.annotate("", xy=(0.5, 0.40), xytext=(0.5, 0.535), arrowprops=dict(arrowstyle="-|>", color="#4d4d4d", lw=0.6, mutation_scale=6))
    axL.text(0.5, 0.25, "same PTM usage change,\ndifferent uncertainty", ha="center", va="center", fontsize=6.4, color="#1a1a1a", linespacing=1.05)
    axI = None
if axI is not None:
    axI.imshow(logo, interpolation="lanczos"); axI.axis("off")
ax = fig.add_axes([0.53, 0.20, 0.44, 0.76])
r = np.linspace(-0.2, 0.6, 200)
ax.axvspan(*band, color="#e0e0e0", lw=0, zorder=0)
ax.plot(r, np.ones_like(r), color=per, lw=1.4); ax.plot(r, 1 / (1 - r), color=unp, lw=1.4)
ax.set_yscale("log", base=2); ax.set_ylim(0.62, 2.5); ax.set_xlim(-0.2, 0.6)
ax.set_yticks([1, 2]); ax.set_yticklabels(["1", "2"]); ax.minorticks_off(); ax.set_xticks([0, 0.3, 0.6]); ax.set_xticklabels(["0.0", "0.3", "0.6"])
ax.tick_params(labelsize=5.5, length=2, colors="#333333")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.set_xlabel("effective site–protein correlation r", fontsize=6, labelpad=1); ax.set_ylabel("estimated / true variance", fontsize=6, labelpad=1)
ax.text(0.59, 0.84, "site paired with\nits protein: unbiased", ha="right", va="center", color=per, fontsize=5.6, fontweight="bold", linespacing=0.95)
nb = (0.37, 1.90) if layout == "side" else (0.59, 1.27)
ax.text(*nb, "no pairing: variance\ntoo large if r > 0,\ntoo small if r < 0", ha="right", va="center", color=unp, fontsize=5.4, fontweight="bold", linespacing=0.95)
ax.text(np.mean(band), 0.68, "medians of\n14 datasets", ha="center", va="center", fontsize=5, color="#4d4d4d", linespacing=0.9)
if layout != "side":                                      # logo in the empty upper-left corner of the plot, drawn above it
    h = 0.38; axI = fig.add_axes([0.548, 0.575, h * asp, h], zorder=5); axI.imshow(logo, interpolation="lanczos"); axI.axis("off")
fig.savefig(f"{out}/TOC_graphic.pdf"); fig.savefig(f"{out}/TOC_graphic.png", dpi=600, facecolor="white")
