# Figure 7: the DiffPTM interface on the example dataset shipped with the package. Four enlarged regions of the screenshots
# made by interface_example/shots.py (1440 x 960 viewport, device scale 2), so that the text can be read at the size of the
# printed figure: the choice of the methods and of the pairing in the Statistics step (A), an excerpt of the pairing advice
# returned with the results, from the place of the median relative to the thresholds to the two options (B), the volcano plot of the usage analysis in the Results step (C) and the distribution of the effective
# correlation over the sites (D). For the excerpt, the first line keeps the words from "Here r is" on, moved to the left
# margin, and the last line stops at the end of its sentence; the text itself is unchanged.
# Usage: python3 fig7_interface.py <folder with the S*.png screenshots> <output folder>
import sys
from PIL import Image, ImageDraw, ImageFont

def advice_excerpt(path, x0, x1, left, y0, y1, first_from, last_to, bg=(223, 240, 216), line_h=46):
    """Lines y0 to y1 of the pairing advice; the first line from x = first_from, moved to the left margin; the last line up to x = last_to."""
    src = Image.open(path).convert("RGB"); ex = src.crop((x0, y0, x1, y1)).copy(); d = ImageDraw.Draw(ex)
    d.rectangle([0, 0, x1 - x0, line_h - 1], fill=bg); ex.paste(src.crop((first_from, y0, x1, y0 + line_h)), (left - x0, 0))
    d.rectangle([last_to - x0, y1 - y0 - line_h, x1 - x0, y1 - y0], fill=bg)
    return ex

shots, out = sys.argv[1], sys.argv[2]
FB = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-bold.otf", 50)
FR = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-regular.otf", 34)
HEAD, GAP, PAD = 64, 30, 14

def region(name, boxes, width):
    """One or several regions of a screenshot, stacked and scaled to the width of the panel."""
    src = Image.open(f"{shots}/{name}.png").convert("RGB") if isinstance(name, str) else name
    parts = [src.crop(b) for b in boxes]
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
# lines 15 to 30 of the "Pairing" item of the advice (screenshots of DiffPTM 0.1.0, 1440 x 960 viewport, device scale 2)
EX = advice_excerpt(f"{shots}/S4_statistics.png", 1376, 2040, 1416, 2700, 3348, 1684, 1810)
B = panel("B", "Pairing advice returned with the results (excerpt)", EX, [(0, 0, EX.width, EX.height)], W)
C = panel("C", "Results: volcano plot of the usage analysis", "S5_results", [(860, 232, 1900, 1265)], W)
D = panel("D", "Effective correlation of the sites", "S4_statistics", [(2105, 640, 2880, 1410)], W)
top = max(A.height, B.height); H = top + GAP + max(C.height, D.height)
fig = Image.new("RGB", (2 * W + GAP, H), "white")
fig.paste(A, (0, 0)); fig.paste(B, (W + GAP, 0)); fig.paste(C, (0, top + GAP)); fig.paste(D, (W + GAP, top + GAP))
fig.save(f"{out}/Figure7_interface.png", dpi=(300, 300)); fig.save(f"{out}/Figure7_interface.pdf", resolution=300)
print(fig.size, round(fig.width / 300 * 25.4), "x", round(fig.height / 300 * 25.4), "mm")
