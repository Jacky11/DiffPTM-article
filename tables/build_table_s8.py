"""Table S8 of the JPR submission: software versions. Usage: python3 build_table_s8.py <out.xlsx>"""
import sys
from openpyxl import Workbook
from openpyxl.styles import Font

B = Font(bold=True)
wb = Workbook()
ws = wb.active; ws.title = "README"
rows = [
    ("item", "description"),
    ("Content", "Software versions of the analyses of the article."),
    ("versions", "Versions loaded when the analyses of the article were run: R 4.3.3 with the packages of the Bioconductor 3.24 release branches, built from their sources in a separate library (Supplementary Note 6), and prolfqua 1.9.5 for the two analyses of prophosqua."),
    ("note", "Table S1 (sheets by_class, fdp_curve and the summary sheets) and Figure S2: the MSstatsPTM rows of the main benchmark come from a first run of the same datasets, which the run with the versions of this table reproduced (identical tested and called sites on the site and protein summaries, and means per setting within 0.006 for its complete workflow with imputation). The sheet metrics of Table S1 holds the results of the versions of this table."),
    ("DiffPTM", "DiffPTM 0.1.0, release v0.1.0 of https://github.com/Jacky11/DiffPTM. Its 429 tests pass with these versions."),
]
for r in rows:
    ws.append(r)
for c in ws[1]:
    c.font = B
ws.column_dimensions["A"].width = 22; ws.column_dimensions["B"].width = 150

ws = wb.create_sheet("versions")
ws.append(("package", "version", "role"))
for r in [
    ("R", "4.3.3 (2024-02-29)", ""),
    ("DiffPTM", "0.1.0", "single models, interface"),
    ("limma", "4.0.0", "single models, prolfqua and prophosqua fits"),
    ("MSstatsPTM", "2.16.0", "model-then-correct analysis"),
    ("MSstats", "4.22.0", "used by MSstatsPTM"),
    ("MSstatsTMT", "2.22.0", "used by MSstatsPTM for the TMT data"),
    ("MSstatsConvert", "1.24.0", "used by MSstats"),
    ("msqrob2", "1.22.0", "msqrob2PTM, correct-then-model analysis"),
    ("QFeatures", "1.12.0", "data container of msqrob2; departs from the Bioconductor 3.24 release"),
    ("matter", "2.16.0", "constraint on the R version lowered without change of code; MSstats calls it only for computations on several cores, not used here"),
    ("data.table", "1.18.99 (development version from GitHub)", "needed by MSstats 4.22.0"),
    ("prolfqua", "1.9.5", "adapted to this environment and used for the two prophosqua analyses only"),
    ("prophosqua", "0.3.0", "statistical steps reproduced by the functions of inst/benchmark/prophosqua_functions.R of DiffPTM (MIT licence)"),
    ("imp4p", "1.3", "imputation arms of Table S1 only"),
    ("sva", "3.50.0", "optional batch correction (ComBat)"),
    ("ggplot2", "3.4.4", "figures"),
    ("shiny", "1.8.0", "interface"),
    ("officer", "0.6.4", "PowerPoint export"),
    ("openxlsx", "4.2.5.2", "Excel export"),
    ("SummarizedExperiment", "1.32.0", "dependency"),
    ("S4Vectors", "0.40.2", "dependency"),
]:
    ws.append(r)
for c in ws[1]:
    c.font = B
ws.column_dimensions["A"].width = 22; ws.column_dimensions["B"].width = 42; ws.column_dimensions["C"].width = 90

wb.save(sys.argv[1])
print("written", sys.argv[1])
