"""Figure S8: the six steps of the DiffPTM interface in a 2 x 3 grid.
Usage: python3 fig_s8_grid.py <screenshot folder from shots.py> <output png>
Each screenshot (2880 px wide) is scaled to half width. Long pages are cut
at the height of the longest screenshot of their row (3130 px for rows 2 and 3)."""
import sys
from PIL import Image, ImageDraw, ImageFont

shots, out = sys.argv[1], sys.argv[2]
try:
    FB = ImageFont.truetype("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-bold.otf", 40)
except OSError:
    FB = ImageFont.load_default()

rows = [[("S1_import", "1. Import"), ("S2_design", "2. Design")],
        [("S3_processing", "3. Processing and quality control"), ("S4_statistics", "4. Statistics (three model forms side by side)")],
        [("S5_results", "5. Results"), ("S6_download", "6. Download")]]
cut = [2018, 3130, 3130]           # native height kept in each row
CW, GAP, TITLE = 1440, 60, 70

cells = []
for r, row in enumerate(rows):
    ims = []
    for f, t in row:
        im = Image.open(f"{shots}/{f}.png").convert("RGB")
        im = im.crop((0, 0, 2880, min(im.height, cut[r])))
        im = im.resize((CW, round(im.height * CW / 2880)), Image.LANCZOS)
        ims.append((im, t))
    cells.append(ims)

H = sum(TITLE + max(im.height for im, _ in row) + GAP for row in cells)
fig = Image.new("RGB", (2 * CW + GAP, H), "white")
d = ImageDraw.Draw(fig)
y = 0
for row in cells:
    for k, (im, t) in enumerate(row):
        x = k * (CW + GAP)
        d.text((x + 5, y + 10), t, font=FB, fill="black")
        fig.paste(im, (x, y + TITLE))
        d.rectangle((x, y + TITLE, x + im.width - 1, y + TITLE + im.height - 1), outline=(200, 200, 200))
    y += TITLE + max(im.height for im, _ in row) + GAP
fig.save(out, dpi=(300, 300))
print(out, fig.size)
