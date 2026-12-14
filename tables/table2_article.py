# Table 2 of the article (simulations at the correlations of the real datasets: sensitivity / mean FDP at a nominal 5 %),
# read from the sheets of Table S13. Usage: python3 table2_article.py <Table_S13_low_correlation.xlsx>
# Columns: variance ratio of 1.2 with 3, 4 and 5 samples (rho_bio 0 to 0.3), 3 samples at rho_bio 0.9 (r = 0.66),
# and variance ratio of 5 with 4 and 5 samples. Table 3 of the article (real data) repeats rows of the sheet
# benchmark_summary, with the unpaired model with corrected degrees of freedom from the sheets corrected_*.
import sys, openpyxl
wb = openpyxl.load_workbook(sys.argv[1], read_only=True)
def rows(sheet):
    it = wb[sheet].iter_rows(values_only=True); h = next(it)
    return [dict(zip(h, r)) for r in it]
from decimal import Decimal, ROUND_HALF_UP
r2 = lambda v: str(Decimal(str(round(v, 3))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))   # sheets hold three decimals
cell = lambda d: "n.r." if d is None else "%s / %.3f" % (r2(d["sensitivity"]), d["mean_fdp"])
def one(lst): return lst[0] if lst else None
real = rows("levels_sims_real_range") + rows("levels_extra_real_range"); views = rows("corrected_views")
sett = rows("by_setting"); corr = rows("corrected_by_setting")
names = {"per_site": "Per-site model", "consensus": "Consensus model", "unpaired": "Unpaired model",
         "unpaired_corrected": "Unpaired model, corrected degrees of freedom", "MSstatsPTM": "MSstatsPTM",
         "prophosqua_model_first": "prophosqua model-first", "msqrob2PTM": "msqrob2PTM",
         "prophosqua_correct_first": "prophosqua correct-first"}
def low(m, n):                                   # variance ratio of 1.2, rho_bio 0 to 0.3
    v = one([d for d in views if d["view"].startswith("hetero") and d["n_rep"] == n and d["level"] == 0.05 and d["method"] == m])
    return v or one([d for d in real if d["n_rep"] == n and d["level"] == 0.05 and d["method"] == m])
def high(m):                                     # 3 samples, rho_bio 0.9
    if m == "unpaired_corrected":
        return one([d for d in corr if d["series"] == "hetero" and d["n_rep"] == 3 and d["rho"] == 0.9 and d["level"] == 0.05 and d["method"] == m])
    key = "unpaired_complete_pairs" if m == "unpaired" else m
    return one([d for d in sett if d["scenario"] == "hetero" and d["n_rep"] == 3 and d["rho"] == 0.9 and d["method"] == key])
def ratio5(m, n):
    return one([d for d in views if d["view"].startswith("site variance five") and d["n_rep"] == n and d["level"] == 0.05 and d["method"] == m])
for m, lab in names.items():
    print("\t".join([lab] + [cell(low(m, n)) for n in (3, 4, 5)] + [cell(high(m))] + [cell(ratio5(m, n)) for n in (4, 5)]))
