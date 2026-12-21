"""Print the README's "Published vs generated values" table from compare.csv (run replay.py first).

First two and last row of each table and measure; generated values rounded as printed.
A dagger marks a derived p or d cell that does not follow from the generated t (not claimed).
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
groups = {}
for r in rows:
    groups.setdefault((r["table"], r["measure"], r["Tracts"]), {})[r["statistic"]] = r
ORDER = [("S2", "FD"), ("S2", "FC"), ("S2", "FDC"), ("S3", "FD"), ("S3", "FC"), ("S3", "FDC"),
         ("S4", "FC"), ("S4", "FD"), ("S4", "FDC")]


def cells(r):
    dec = len(r["published"].split(".")[1])
    g = f"{float(r['generated']):.{dec}f}"
    mark = "" if r["claimed"] == "1" else "†"
    return f"<td>{r['published']}</td><td>{g}{mark}</td>"


print("<table>")
print('<tr><th rowspan="2">Table</th><th rowspan="2">Measure</th><th rowspan="2">Tracts</th>'
      '<th rowspan="2">Draw</th><th colspan="2">t</th><th colspan="2">p</th><th colspan="2">Cohen’s d</th></tr>')
print("<tr><th>published</th><th>generated</th><th>published</th><th>generated</th>"
      "<th>published</th><th>generated</th></tr>")
for tab, m in ORDER:
    keys = [k for k in groups if k[:2] == (tab, m)]
    for k in (keys[:2] + keys[-1:] if len(keys) > 3 else keys):
        g = groups[k]
        t = g["t"]
        print(f"<tr><td>{tab}</td><td>{m}</td><td>{k[2]}</td><td>{t['sign']}{t['draw']}</td>"
              + cells(t) + cells(g["p"]) + cells(g["Cohen’s d"]) + "</tr>")
print("</table>")
