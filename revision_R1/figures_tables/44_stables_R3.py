"""44_stables_R3.py — supplementary tables

New Supplementary Tables 9 and 10 for manuscript Scenario 4 (internal S5, interaction between the two
heterogeneity measures), placed after the Scenario 3 tables in citation order; former Supplementary
Tables 9-14 become 11-16. Nothing is overwritten.

  STable 9  : type-1 error, Scenario 4 — upper block all comparators by N (layout of STable 3);
              lower block confounding-share curve (0.1, 0.2, 0.3, 0.5), LR-PSspline vs GEE-INDW/EXW 0.3
  STable 10 : adjusted power (h2 = 0.01), same layout (STable 7 template)

Sources : results/v4_summary/summary_v4_long.csv (S5, N = 1000; S2 rows used to check the
          label -> method mapping against STable 3/7 of R1)
          results/v4_summary/summary_v4N_S5_long.csv (S5, N = 500/200) — if present; otherwise
          those columns are left empty and flagged (server run started 2026-12-01)
          results/v6_summary/summary_S5_cs_curve_ind.csv (43_summarize_S5_cs_curve_ind.R)
Input   : manuscript/revision_R1/STables_R1.xlsx (read only)
Output  : manuscript/revision_R3/STables_R3.xlsx
Run from the project root:  python code/44_stables_R3.py
"""
import copy, csv, os, re
import openpyxl
from openpyxl.styles import Font

ROOT = os.getcwd()
R1 = os.path.join(ROOT, "manuscript", "revision_R1", "STables_R1.xlsx")
OUT_DIR = os.path.join(ROOT, "manuscript", "revision_R3")
OUT = os.path.join(OUT_DIR, "STables_R3.xlsx")
V4 = os.path.join(ROOT, "results", "v4_summary", "summary_v4_long.csv")
V4N = os.path.join(ROOT, "results", "v4_summary", "summary_v4N_S5_long.csv")
CS = os.path.join(ROOT, "results", "v6_summary", "summary_S5_cs_curve_ind.csv")
os.makedirs(OUT_DIR, exist_ok=True)

LABEL2CODE = {"LR": "LR_unadj", "LR-PS": "LR_PS", "LR-COM": "LR_Combat", "LR-PSspline": "LR_PSspline",
              "IPW": "IPW", "OW": "OW", "IPW-REG": "IPW_DR", "OW-REG": "OW_DR"}


def code_of(label):
    if label in LABEL2CODE:
        return LABEL2CODE[label]
    m = re.match(r"GEE-(IND|EX)(WO|W) \(Cal=(None|[\d.]+)\)", label)
    if not m:
        raise ValueError(label)
    cs, rep, cal = m.groups()
    return f"{'wrep' if rep == 'W' else 'worep'}_{'nocal' if cal == 'None' else 'cal' + cal}_{cs.lower()}"


def read_long(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for x in csv.DictReader(f):
            d[(x["scenario"], int(float(x["N"])), float(x["rate"]), x["subset"], x["method"])] = x
    return d


v4 = read_long(V4)
v4n = read_long(V4N) if os.path.exists(V4N) else {}
N_PENDING = [n for n in (500, 200) if not any(k[1] == n for k in v4n)]

wb = openpyxl.load_workbook(R1)

# ── check the mapping: S2 at N = 1000 must reproduce R1 STable 3 (T1) and STable 7 (AdjPw) ──
for sheet, col in (("STable 3", "T1"), ("STable 7", "AdjPw")):
    ws = wb[sheet]
    for r in range(6, ws.max_row + 1):
        lab = ws.cell(r, 1).value
        for j, rate in enumerate((0.1, 0.2, 0.3)):
            want = ws.cell(r, 2 + j).value
            got = round(float(v4[("S2", 1000, rate, "all", code_of(lab))][col]), 3)
            assert abs(got - want) < 1e-9, (sheet, lab, rate, got, want)
print("mapping check passed (S2, N = 1000 reproduces R1 Supplementary Tables 3 and 7)")

# ── renumber former 9–14 → 11–16 (titles start with 'Supplementary Table k.') ──
for k in range(14, 8, -1):
    ws = wb[f"STable {k}"]
    ws.title = f"STable {k + 2}"
    ws["A1"].value = re.sub(rf"^Supplementary Table {k}\.", f"Supplementary Table {k + 2}.", ws["A1"].value)

ABBR = ("LR, unadjusted logistic regression; LR-PS, logistic regression adjusted for the propensity score (PS); "
        "LR-COM, logistic regression on ComBat-corrected data; LR-PSspline, LR-PS with a natural cubic spline "
        "(4 df) of the logit PS; IPW/OW, inverse-probability/overlap weighting; IPW-REG/OW-REG, weighting combined "
        "with regression on the PS spline; GEE-INDW/EXW, with-replacement (two-round) matching analysed by weighted "
        "GEE with independence/exchangeable working correlation; GEE-INDWO/EXWO, the same for without-replacement "
        "matching; Cal, caliper in SD units of the PS.")
SCEN = ("Scenario 4 (confounder = product of the standardized Shannon and Simpson indices, which the PS does "
        "not summarize)")
spec = {
    9: dict(template="STable 3", col="T1",
            title=f"Supplementary Table 9. Empirical type-1 error under {SCEN} at the 5% level.",
            legend=("Upper block: layout as in Table 2, all taxa, confounder explaining 10% of the non-marker "
                    "liability variance as in all other scenarios. Lower block: type-1 error at N = 1,000 as this "
                    "share increases to 0.2, 0.3 and 0.5 (0.5 exceeds plausible levels and is included as a stress "
                    "test), for all taxa and the 20 taxa with the largest PS difference between matching groups. "
                    "2,000 replicates. " + ABBR)),
    10: dict(template="STable 7", col="AdjPw",
             title=f"Supplementary Table 10. Adjusted empirical power under {SCEN} with h2 = 0.01.",
             legend=("Upper block: layout as in Table 3, all taxa. Lower block: adjusted power at N = 1,000 as the "
                     "share of the non-marker liability variance explained by the confounder increases from 0.1 "
                     "to 0.5, for all taxa and the 20 most confounded taxa. 1,000 replicates. " + ABBR)),
}

cs_rows = []
with open(CS, encoding="utf-8") as f:
    cs_rows = list(csv.DictReader(f))
CS_METH = [("LR-PSspline", "LR-PSspline"), ("MatchOmics-0.3-ind", "GEE-INDW (Cal=0.3)"),
           ("MatchOmics-0.3", "GEE-EXW (Cal=0.3)")]


def cs_val(share, rate, subset, meth, col):
    for x in cs_rows:
        if (float(x["cs"]) == share and float(x["rate"]) == rate and x["subset"] == subset
                and x["method"] == meth):
            return round(float(x[col]), 3)
    raise KeyError((share, rate, subset, meth))


red = Font(color="FFC00000", italic=True)
for k, s in spec.items():
    ws = wb.copy_worksheet(wb[s["template"]])
    ws.title = f"STable {k}"
    ws["A1"].value = s["title"]
    ws["A2"].value = s["legend"]
    # upper block: rows 6.. as in template
    for r in range(6, ws.max_row + 1):
        code = code_of(ws.cell(r, 1).value)
        for bi, n in enumerate((1000, 500, 200)):
            for j, rate in enumerate((0.1, 0.2, 0.3)):
                c = ws.cell(r, 2 + 3 * bi + j)
                src = v4 if n == 1000 else v4n
                key = ("S5", n, rate, "all", code)
                c.value = round(float(src[key][s["col"]]), 3) if key in src else None
    last = ws.max_row
    hdr_font = copy.copy(ws.cell(4, 1).font)
    body_font = copy.copy(ws.cell(6, 1).font)
    r0 = last + 2
    ws.cell(r0, 1, "Share of variance explained by the confounder (N = 1,000)").font = hdr_font
    ws.cell(r0 + 1, 1, "Share / method").font = hdr_font
    for j, h in enumerate(["All taxa", "", "", "Top 20", "", ""]):
        ws.cell(r0 + 1, 2 + j, h).font = hdr_font
    ws.cell(r0 + 2, 1, "Prevalence").font = hdr_font
    for j, rate in enumerate(["0.1", "0.2", "0.3"] * 2):
        ws.cell(r0 + 2, 2 + j, rate).font = hdr_font
    r = r0 + 3
    for share in (0.1, 0.2, 0.3, 0.5):
        for meth, lab in CS_METH:
            ws.cell(r, 1, f"{share:g}: {lab}").font = body_font
            for bi, subset in enumerate(("all", "top20")):
                for j, rate in enumerate((0.1, 0.2, 0.3)):
                    ws.cell(r, 2 + 3 * bi + j, cs_val(share, rate, subset, meth, s["col"])).font = body_font
            r += 1
    if N_PENDING:
        ws.cell(r + 1, 1, f"[TODO — delete before submission] N = {', '.join(map(str, N_PENDING))} columns "
                          "pending (server run started 2026-12-01).").font = red

# sheet order 1..16
order = [f"STable {k}" for k in range(1, 17)]
wb._sheets = [wb[n] for n in order]
wb.active = 0
wb.save(OUT)
print("saved", OUT, "| pending N:", N_PENDING)
