# Benchmark summary of the seven analyses (Table S13, sheet benchmark_summary): converts the LaTeX table written by
# tables/table3_jpr.R into a tab-separated file. Usage: python3 benchmark_summary_tsv.py <table .tex> <out .tsv>
import csv, re, sys
t = open(sys.argv[1]).read()
body = t[t.index("\\toprule"):t.index("\\bottomrule")]
def clean(s):
    s = re.sub(r"\\textsuperscript\{\\dag\}", "*", s); s = re.sub(r"\\textsuperscript\{\\ddag\}", "**", s)
    s = re.sub(r"\\(textbf|textit|emph)\{([^{}]*)\}", r"\2", s)
    s = s.replace("\\%", "%").replace("$", "").replace("\\rho_{\\text{bio}}", "rho_bio").replace("\\", "").replace("~", " ")
    s = re.sub(r"^textit\{(.*)\}$", r"\1", re.sub(r"\s+", " ", s).strip())
    return s
rows = []
for line in body.split("\\\\"):
    line = line.replace("\\toprule", "").replace("\\midrule", "").replace("\\addlinespace", "").strip()
    cells = [clean(c) for c in line.split("&")] if line else []
    if len(cells) == 8: rows.append(cells)
rows[0][0] = "entry"
csv.writer(open(sys.argv[2], "w"), delimiter="\t", lineterminator="\n").writerows(rows)
