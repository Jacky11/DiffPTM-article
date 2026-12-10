"""Dump every sheet of an xlsx file to TSV (streaming). Usage: dump_sheets.py <xlsx> <outdir>"""
import sys, csv, os, openpyxl
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
wb = openpyxl.load_workbook(src, read_only=True)
for ws in wb.worksheets:
    ws.reset_dimensions()
    n = 0
    with open(os.path.join(out, ws.title + ".tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        for row in ws.iter_rows(values_only=True):
            w.writerow(["" if v is None else v for v in row]); n += 1
    print(ws.title, n, flush=True)
