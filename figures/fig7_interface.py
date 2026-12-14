# Figure 7: the DiffPTM interface on the example dataset shipped with the package. Four enlarged regions of the screenshots
# made by interface_example/shots.py (1440 x 960 viewport, device scale 2), so that the text can be read at the size of the
# printed figure: the choice of the methods and of the pairing in the Statistics step (A), the pairing advice returned with
# the results (B), the volcano plot of the usage analysis in the Results step (C) and the distribution of the effective
# correlation over the sites (D). Every step is shown in full in Figure S8.
# Usage: python3 fig7_interface.py <folder with the S*.png screenshots> <output folder>
import sys
from PIL import Image, ImageDraw, ImageFont

shots, out = sys.argv[1], sys.argv[2]
FB = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-bold.otf", 50)
FR = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-regular.otf", 34)
HEAD, GAP, PAD = 64, 30, 14

def region(name, boxes, width):
    """One or several regions of a screenshot, stacked and scaled to the width of the panel."""
    src = Image.open(f"{shots}/{name}.png").convert("RGB"); parts = [src.crop(b) for b in boxes]
    w = max(p.width for p in parts); sep = 26
    im = Image.new("RGB", (w, sum(p.height for p in parts) + sep * (len(parts) - 1)), "white"); y = 0
    for p in parts:
        im.paste(p, (0, y)); y += p.height + sep
    return im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)

def panel(letter, title, name, boxes, width):
    im = region(name, boxes, width - 4 - 2 * PAD)
    p = Image.new("RGB", (width, im.height + 4 + 2 * PAD + HEAD), "white")
    d = ImageDraw.Draw(p); d.text((0, 2), letter, font=FB, fill="black"); d.text((54, 12), title, font=FR, fill="#222222")
    d.rectangle([0, HEAD, width - 1, p.height - 1], outline="#b0b0b0", width=2); p.paste(im, (2 + PAD, HEAD + 2 + PAD))
    return p

W = 1060
A = panel("A", "Statistics: methods and pairing", "S4_statistics", [(478, 232, 1130, 470), (478, 1262, 1130, 1722)], W)
B = panel("B", "Pairing advice returned with the results", "S4_statistics", [(1376, 2140, 2040, 2742)], W)
C = panel("C", "Results: volcano plot of the usage analysis", "S5_results", [(860, 232, 1900, 1265)], W)
D = panel("D", "Effective correlation of the sites", "S4_statistics", [(2105, 640, 2880, 1410)], W)
top = max(A.height, B.height); H = top + GAP + max(C.height, D.height)
fig = Image.new("RGB", (2 * W + GAP, H), "white")
fig.paste(A, (0, 0)); fig.paste(B, (W + GAP, 0)); fig.paste(C, (0, top + GAP)); fig.paste(D, (W + GAP, top + GAP))
fig.save(f"{out}/Figure7_interface.png", dpi=(300, 300)); fig.save(f"{out}/Figure7_interface.pdf", resolution=300)
print(fig.size, round(fig.width / 300 * 25.4), "x", round(fig.height / 300 * 25.4), "mm")
