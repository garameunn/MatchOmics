"""59_stables56_scen4.py — add Scenario 4 to Supplementary Tables 5 and 6 (20 most confounded taxa) (2026-12-04)

Adds one block with all methods below the Scenario 2 block; existing cells are not changed.
Input : manuscript/revision_R3/STables_R3_final.xlsx (read only)
        results/v4_summary/summary_v4N_S5_long.csv (Scenario 4 = S5)
Output: manuscript/revision_R3/STables_R3_final_v2.xlsx
Run from the project root:  python code/59_stables56_scen4.py
"""
import copy
import csv

import openpyxl

FOLDER = "manuscript/revision_R3/"
SUMMARY = "results/v4_summary/summary_v4N_S5_long.csv"

METHOD = {"LR": "LR_unadj", "LR-PS": "LR_PS", "LR-COM": "LR_Combat", "LR-PSspline": "LR_PSspline",
          "IPW": "IPW", "OW": "OW", "IPW-REG": "IPW_DR", "OW-REG": "OW_DR"}
for design, code in (("W", "wrep"), ("WO", "worep")):
    for corr in ("IND", "EX"):
        for cal in ("None", "0.3", "0.2", "0.1", "0.05"):
            caliper = "nocal" if cal == "None" else "cal" + cal
            METHOD[f"GEE-{corr}{design} (Cal={cal})"] = f"{code}_{caliper}_{corr.lower()}"

result = {}
with open(SUMMARY, encoding="utf-8") as f:
    for row in csv.DictReader(f):
        if row["subset"] == "top20":
            result[int(row["N"]), float(row["rate"]), row["method"]] = row

columns = [(n, rate) for n in (1000, 500, 200) for rate in (0.1, 0.2, 0.3)]
workbook = openpyxl.load_workbook(FOLDER + "STables_R3_final.xlsx")

for sheet, measure in (("STable 5", "T1"), ("STable 6", "AdjPw")):
    ws = workbook[sheet]
    last = ws.max_row
    first = next(r for r in range(1, last + 1) if str(ws.cell(r, 1).value).startswith("Scenario 2"))
    for offset in range(last - first + 1):
        source, target = first + offset, last + 1 + offset
        label = ws.cell(source, 1).value
        for c in range(1, 11):
            ws.cell(target, c)._style = copy.copy(ws.cell(source, c)._style)
        if offset == 0:
            ws.cell(target, 1).value = "Scenario 4 (confounding not summarized by the PS)"
            continue
        ws.cell(target, 1).value = label
        for c, (n, rate) in enumerate(columns, start=2):
            ws.cell(target, c).value = round(float(result[n, rate, METHOD[label]][measure]), 3)
    ws["A1"].value = ws["A1"].value.replace("Scenarios 1 and 2", "Scenarios 1, 2 and 4")
    ws["A2"].value = ws["A2"].value.replace("in both scenarios", "in all scenarios")
    print(sheet, "rows", last, "->", ws.max_row)

workbook.save(FOLDER + "STables_R3_final_v2.xlsx")
print("saved", FOLDER + "STables_R3_final_v2.xlsx")
