"""53_stable9_byN.py — add N = 500 and 200 to the lower block of Supplementary Table 9

Run after code/52_summarize_S5_cs_T1_byN.R. Input: revision_R3/STables_R3.xlsx (read only).
Output (new): revision_R3/STables_R3_final.xlsx. Stops if any cell is missing (--draft writes STables_R3_draft.xlsx with blanks).
Run from the project root:  python code/53_stable9_byN.py [--draft]
"""
import copy, csv, sys
import openpyxl

DRAFT = "--draft" in sys.argv
D = "manuscript/revision_R3/"
val = {}
for x in csv.DictReader(open("results/v6_summary/summary_S5_cs_T1_byN.csv", encoding="utf-8")):
    val[int(float(x["N"])), float(x["cs"]), float(x["rate"]), x["subset"], x["method"]] = round(float(x["T1"]), 3)
METH = {"LR-PSspline": "LR-PSspline", "GEE-INDW (Cal=0.3)": "MatchOmics-0.3-ind", "GEE-EXW (Cal=0.3)": "MatchOmics-0.3"}

wb = openpyxl.load_workbook(D + "STables_R3.xlsx")
ws = wb["STable 9"]
top = next(r for r in range(1, ws.max_row + 1) if str(ws.cell(r, 1).value).startswith("Share of variance explained"))
end = ws.max_row
height = end - top + 1
assert height == 15, height
missing = 0
for b, n in enumerate((1000, 500, 200)):
    r0 = top + b * (height + 1)
    for r in range(height):
        for c in range(1, 8):
            src, dst = ws.cell(top + r, c), ws.cell(r0 + r, c)
            if b:
                dst.value = src.value
                dst._style = copy.copy(src._style)
        if r < 3:
            continue
        share, lab = ws.cell(r0 + r, 1).value.split(": ", 1)
        for c in range(2, 8):
            key = (n, float(share), (0.1, 0.2, 0.3)[(c - 2) % 3], "all" if c < 5 else "top20", METH[lab])
            v = val.get(key)
            if n == 1000:
                assert v == ws.cell(r0 + r, c).value, key      # existing block must be reproduced
            missing += v is None
            ws.cell(r0 + r, c).value = v
    ws.cell(r0, 1).value = f"Share of variance explained by the confounder (N = {n:,})"
old = "Lower block: type-1 error at N = 1,000 as this share increases"
assert ws["A2"].value.count(old) == 1
ws["A2"].value = ws["A2"].value.replace(old, "Lower blocks: type-1 error by sample size as this share increases")
if missing and not DRAFT:
    sys.exit(f"{missing} cells missing - run 52 after copying the 18 files (nothing written)")
out = D + ("STables_R3_draft.xlsx" if DRAFT else "STables_R3_final.xlsx")
wb.save(out)
print("saved", out, "| missing cells:", missing)
