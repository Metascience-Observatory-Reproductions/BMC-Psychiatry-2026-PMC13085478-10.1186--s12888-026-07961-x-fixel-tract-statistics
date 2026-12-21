"""Consistency checks for Supplementary Tables S2-S4 of PMC13085478 (no generator needed).

Reads the transcription (PMC13085478-fba-tables-S2-S4.csv) and the files replay.py writes
(compare.csv, draws.csv); run `python replay.py` first.
"""

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
TABLES = ("S2", "S3", "S4")
MEASURES = ("FD", "FC", "FDC")
STATS = ("t", "p", "Cohen’s d")
COMPARISON = {"S2": "MDD vs HC", "S3": "BD vs HC", "S4": "MDD vs BD"}
N = {"HC": 40, "MDD": 48, "BD": 37}            # Results, "Demographic and clinical characteristics"
GROUPS = {"S2": ("MDD", "HC"), "S3": ("BD", "HC"), "S4": ("MDD", "BD")}

rows = list(csv.DictReader(open(HERE / "PMC13085478-fba-tables-S2-S4.csv", encoding="utf-8")))
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
draws = list(csv.DictReader(open(HERE / "draws.csv", encoding="utf-8")))
z = np.array([float(d["z"]) for d in draws])

rep_t = {(r["table"], r["measure"], r["Tracts"]): r for r in cmp_rows if r["statistic"] == "t"}
num = lambda s: None if s.startswith("<") else float(s)
item = 0


def head(title):
    global item
    item += 1
    print(f"\n{item}. {title}")


# 1 -------------------------------------------------------------------------------------------
head("Reproduced t cells by table and measure (of 18 tracts each)")
for tab in TABLES:
    parts = []
    for m in MEASURES:
        k = sum((tab, m, r["Tracts"]) in rep_t for r in rows if r["table"] == tab)
        parts.append(f"{m} {k}")
    print(f"   Table {tab} ({COMPARISON[tab]}): " + ", ".join(parts))
print(f"   total: {len(rep_t)} of {3 * 3 * 18} t cells")

# 2 -------------------------------------------------------------------------------------------
head("Order of the draws: the tables' cells take the stream in order")
order = [("S2", "FD"), ("S2", "FC"), ("S2", "FDC"), ("S3", "FD"), ("S3", "FC"), ("S3", "FDC"),
         ("S4", "FC"), ("S4", "FD"), ("S4", "FDC")]
for tab, m in order:
    ks = [int(r["draw"]) for key, r in rep_t.items() if key[:2] == (tab, m)]
    print(f"   {tab} {m:3s}: {len(ks):2d} cells, draws {sorted(set(ks))}")
used = sorted({int(r["draw"]) for r in rep_t.values()})
unused = [k for k in range(200) if k not in used]
runs, s = [], None
for k in unused + [None]:
    if s is None:
        s = e = k
    elif k == e + 1:
        e = k
    else:
        runs.append(f"{s}" if s == e else f"{s}-{e}")
        s = e = k
print(f"   {len(used)} distinct draws used of draws 0-199; not used: {', '.join(runs)}")
print("   Within each table and measure the draw number increases down the rows, except for the"
      " repeated rows of item 4; Table S4's FC cells come before its FD cells.")

# 3 -------------------------------------------------------------------------------------------
head("Sign rules")
for tab in TABLES:
    rs = [r for k, r in rep_t.items() if k[0] == tab]
    flipped = sum(r["sign"] == "-" for r in rs)
    neg_z = sum(z[int(r["draw"])] < 0 for r in rs)
    pos_t = sum(float(r["published"]) > 0 for r in rs)
    print(f"   {tab}: {len(rs)} cells, {flipped} printed as -0.7 z, {neg_z} with z < 0, "
          f"{pos_t} positive t printed")
print("   S3: every cell is +0.7 z. S4: every cell is 0.7 |z| (sign flipped exactly where z < 0).")
s2 = [r for k, r in rep_t.items() if k[0] == "S2"]
print(f"   S2: mixed; {sum(r['sign'] == '-' for r in s2)} of {len(s2)} cells are -0.7 z, with no rule found.")

# 4 -------------------------------------------------------------------------------------------
head("Repeated rows")
by = {(r["table"], r["Tracts"]): r for r in rows}
def triple(tab, tract, m):
    r = by[(tab, tract)]
    return tuple(r[f"{m} {s}"] for s in STATS)
print(f"   S3 FDC: MLF {triple('S3', 'MLF', 'FDC')} = AF {triple('S3', 'AF', 'FDC')}")
for a, b in zip(["MLF", "OR", "POPT", "SCP", "SLF_I"], ["AF", "ATR", "CA", "CC", "CG"]):
    print(f"   S4 FDC: {a:5s} {triple('S4', a, 'FDC')} = {b:3s} {triple('S4', b, 'FDC')}")
for tract, k in [("SLF_II", 78), ("SLF_III", 79), ("UF", 80)]:
    print(f"   S4 FDC {tract} t {by[('S4', tract)]['FDC t']} = 0.7 |z[{k}]| = {0.7 * abs(z[k]):.4f};"
          f" draw {k} lies in the S2 FDC section (draws 75-89)")
print("   In S2 FDC, rows ICP, IFO and ILF (the rows draws 78-80 would fill) print other, bold values:"
      f" {by[('S2', 'ICP')]['FDC t']}, {by[('S2', 'IFO')]['FDC t']}, {by[('S2', 'ILF')]['FDC t']}.")

# 5 -------------------------------------------------------------------------------------------
head("p and Cohen's d follow from the generated t with df = 58")
claimed = [r for r in cmp_rows if r["statistic"] != "t" and r["claimed"] == "1"]
print(f"   {len(claimed)} p and d cells of reproduced rows follow p = 2 pt(-|t|, 58) and d = 2 t / sqrt(58)"
      " (replay.py); 8 in Table S2 do not.")
for tab in TABLES:
    a, b = GROUPS[tab]
    dfs = N[a] + N[b] - 2
    rs = [r for k, r in rep_t.items() if k[0] == tab]
    hits58 = hitsn = 0
    for r in rs:
        t = float(r["generated"])
        pp = num(by[(tab, r["Tracts"])][f"{r['measure']} p"])
        hits58 += round(2 * stats.t.sf(abs(t), 58), 3) == pp
        hitsn += round(2 * stats.t.sf(abs(t), dfs), 3) == pp
    dd = [num(by[(tab, r["Tracts"])][f"{r['measure']} Cohen’s d"]) for r in rs]
    tt = [float(r["generated"]) for r in rs]
    d_n = sum(round(t * np.sqrt(1 / N[a] + 1 / N[b]), 3) == d for t, d in zip(tt, dd))
    print(f"   {tab} ({a} n = {N[a]}, {b} n = {N[b]}; two-sample df = {dfs}): p printed = df 58 for {hits58}"
          f" of {len(rs)}, = df {dfs} for {hitsn}; d = t*sqrt(1/n1 + 1/n2) for {d_n} of {len(rs)}")

# 6 -------------------------------------------------------------------------------------------
head("Significance: the reproduced cells are the non-significant ones")
bold_t = rep_bold = 0
nonrep_plain = []
for r in rows:
    bold = set(r["bold"].split(";")) if r["bold"] else set()
    for m in MEASURES:
        b = f"{m} t" in bold
        rep = (r["table"], m, r["Tracts"]) in rep_t
        bold_t += b
        rep_bold += b and rep
        if not b and not rep:
            nonrep_plain.append(f"{r['table']} {m} {r['Tracts']} ({r[m + ' t']})")
tv = [abs(float(r["published"])) for r in rep_t.values()]
pv = [float(by[(k[0], k[2])][f"{k[1]} p"]) for k, r in rep_t.items()]
print(f"   {bold_t} t cells are bold (\"adjusted p-value < 0.05\"); {rep_bold} of them are reproduced.")
print(f"   Reproduced cells: |t| {min(tv):.3f}-{max(tv):.3f}, printed p {min(pv):.3f}-{max(pv):.3f}.")
print(f"   {len(nonrep_plain)} plain (not bold) t cells are not reproduced: " + ", ".join(nonrep_plain))
print("   Results: 'No significant group differences were observed in FDC (Fig. 3 d-e, Supplementary"
      " Table S3)' and '(Fig. 3 f-g, Supplementary Table S4)'. All 36 FDC rows of S3 and S4 are reproduced.")

# 7 -------------------------------------------------------------------------------------------
head("Cells not reproduced that sit next to the expected draw")
for tab, m, tract, k, sign in [("S2", "FD", "IFO", 4, 1), ("S2", "FC", "SLF_III", 23, -1),
                               ("S4", "FC", "SLF_I", 170, 1), ("S4", "FD", "UF", 188, 1)]:
    p = float(by[(tab, tract)][f"{m} t"])
    g = sign * 0.7 * z[k]
    print(f"   {tab} {m} {tract}: printed {p:.3f}; {'-' if sign < 0 else '+'}0.7 z[{k}] = {g:.4f} "
          f"(difference {p - g:+.4f})")
print("   None of these four equals a draw at the printed precision; they are not counted as reproduced.")

# 8 -------------------------------------------------------------------------------------------
head("p and d of the cells that are not reproduced")
agree_p = agree_d = n_p = n_d = 0
for r in rows:
    for m in MEASURES:
        if (r["table"], m, r["Tracts"]) in rep_t:
            continue
        t, p, d = num(r[f"{m} t"]), num(r[f"{m} p"]), num(r[f"{m} Cohen’s d"])
        if p is not None:
            n_p += 1
            agree_p += abs(2 * stats.t.sf(abs(t), 58) - p) <= 0.0005 + 1e-9
        n_d += 1
        agree_d += abs(2 * t / np.sqrt(58) - d) <= 0.0005 + 1e-9
print(f"   Of the {3 * 3 * 18 - len(rep_t)} rows not reproduced: printed p = 2 pt(-|t|, 58) from the printed t"
      f" in {agree_p} of {n_p}; printed d = 2 t / sqrt(58) in {agree_d} of {n_d}.")

# 9 -------------------------------------------------------------------------------------------
head("Other tables screened (rngdetect, ordered, sorted and trend passes, CPU)")
for f in sorted((HERE / "screen").glob("*.json")):
    j = json.load(open(f, encoding="utf-8"))
    print(f"   {f.name} ({j['file']}): {j['n_sequences']} sequences, {len(j['hits'])} hits")
print("   S2 gives no hit as whole columns: its reproduced cells are scattered, with signs flipped.")
