"""Print the HTML table of published vs generated 'After correction' cells (from compare.csv and
not_reproduced.csv).  Cells in italics do not reproduce.  Usage: python readme_tables.py"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
cells = {}
for name, ok in (("compare.csv", True), ("not_reproduced.csv", False)):
    for r in csv.DictReader(open(HERE / name, encoding="utf-8")):
        cells[(r["column"][:6], int(r["h"]))] = (r["published"], float(r["generated"]), ok, int(r["stream_position"]))
out = ['<table>', '<tr><th rowspan="2">h</th><th colspan="3">35-kV CVT, After correction (%)</th>'
       '<th colspan="3">500-kV CVT, After correction (%)</th></tr>',
       '<tr><th>published</th><th>generated (2&middot;z)</th><th>stream pos.</th>'
       '<th>published</th><th>generated (2&middot;z)</th><th>stream pos.</th></tr>']
for h in range(1, 16):
    row = [f"<td>{h}</td>"]
    for key in ("35-kV ", "500-kV"):
        pub, gen, ok, pos = cells[(key, h)]
        g = f"{gen:.2f}"
        if ok:
            row += [f"<td>{pub}</td>", f"<td>{g}</td>", f"<td>{pos}</td>"]
        else:
            row += [f"<td><i>{pub}</i></td>", f"<td><i>{g}</i></td>", f"<td>{pos}</td>"]
    out.append("<tr>" + "".join(row) + "</tr>")
out.append("</table>")
print("\n".join(out))
