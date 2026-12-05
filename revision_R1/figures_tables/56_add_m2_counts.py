"""56_add_m2_counts.py — add the N = 500/200 strong-confounding type-1 errors (2026-12-04)

Counts of p < 0.05 were computed on the server from the result files
(checked against summary_v4N_S5_long.csv (36 values, difference 0).
Input : v6_summary/m2_t1_counts_20261204.txt (file, rows all, rows top 20, counts spline/IND/EX for all taxa and top 20, n NA)
Adds the rows to v6_summary/summary_S5_cs_T1_byN.csv (written by 52_summarize_S5_cs_T1_byN.R, which gives the same table from the raw files).
"""
import pandas as pd
D = "results/v6_summary/"
M = ["LR-PSspline", "MatchOmics-0.3-ind", "MatchOmics-0.3"]
rows = []
for l in open(D + "m2_t1_counts_20261204.txt"):
    w = l.split(); v = list(map(int, w[1:]))
    n, rate, cs = int(w[0][5:8]), float(w[0].split("RATE")[1][:3]), float(w[0].split("_cs")[1])
    assert v[0] == 2000 * {500: 83, 200: 90}[n] and v[1] == 40000 and v[8] == 0
    for j, ss in enumerate(("all", "top20")):
        for i, m in enumerate(M):
            rows.append(dict(N=n, cs=cs, rate=rate, subset=ss, method=m, T1=v[2 + 3 * j + i] / v[j], na_t1=0))
assert len(rows) == 108
old = pd.read_csv(D + "summary_S5_cs_T1_byN.csv")
key = ["N", "cs", "rate", "subset", "method"]
new = pd.concat([old, pd.DataFrame(rows)]).drop_duplicates(key)
assert len(new) == 3 * 4 * 3 * 2 * 3, len(new)
new.to_csv(D + "summary_S5_cs_T1_byN.csv", index=False)
w = new[new.method != "MatchOmics-0.3-ind"].pivot_table(index=["N", "subset", "cs"], columns=["method", "rate"], values="T1")
print(w.round(3).to_string())
