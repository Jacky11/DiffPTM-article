# Figure 7: the DiffPTM interface on the example dataset shipped with the package. Three enlarged views taken from the
# screenshots made by interface_example/shots.py (1440 x 960 viewport, device scale 2): the Statistics step with the choice
# of analyses and of the pairing (A), the notes on pairing and on the spread of the effective correlation over sites (B), the
# Results step for the usage analysis (C) and the distribution of the effective correlation over the sites (D). Every step is shown in full in Figure S8.
# Usage: python3 fig7_interface.py <folder with the S*.png screenshots> <output folder>
import sys
from PIL import Image, ImageDraw, ImageFont

shots, out = sys.argv[1], sys.argv[2]
FB = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-bold.otf", 50)
FR = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-regular.otf", 34)
HEAD, GAP = 64, 30

def panel(letter, title, name, box, width):
    im = Image.open(f"{shots}/{name}.png").convert("RGB").crop(box)
    im = im.resize((width - 4, round(im.height * (width - 4) / im.width)), Image.LANCZOS)
    p = Image.new("RGB", (width, im.height + 4 + HEAD), "white")
    d = ImageDraw.Draw(p); d.text((0, 2), letter, font=FB, fill="black"); d.text((54, 12), title, font=FR, fill="#222222")
    d.rectangle([0, HEAD, width - 1, HEAD + im.height + 3], outline="#b0b0b0", width=2); p.paste(im, (2, HEAD + 2))
    return p

WL, WR = 1420, 700
A = panel("A", "Statistics: analyses, contrasts and pairing", "S4_statistics", (478, 226, 2090, 1578), WL)
C = panel("C", "Results: usage calls of the per-site model", "S5_results", (470, 150, 2880, 1270), WL)
B = panel("B", "Pairing advice and spread over sites", "S4_statistics", (1300, 2068, 2060, 2985), WR)
D = panel("D", "Effective correlation of the sites", "S4_statistics", (2105, 640, 2880, 1410), WR)
H = max(A.height + GAP + C.height, B.height + GAP + D.height)
fig = Image.new("RGB", (WL + GAP + WR, H), "white")
fig.paste(A, (0, 0)); fig.paste(C, (0, A.height + GAP)); fig.paste(B, (WL + GAP, 0)); fig.paste(D, (WL + GAP, B.height + GAP))
fig.save(f"{out}/Figure7_interface.png", dpi=(300, 300)); fig.save(f"{out}/Figure7_interface.pdf", resolution=300)
print(fig.size, round(fig.width / 300 * 25.4), "x", round(fig.height / 300 * 25.4), "mm")
