"""Merge results.json (WolfSymb) with the Wolfbook comparison output (JSON files given as arguments) and print the
corpus table: status, times and the agreement verdict. Usage: table.py mres1.json mres2.json"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
m = {}
for f in sys.argv[1:]:
    for r in json.load(open(f)):
        m[r["name"]] = r
rows = json.loads((HERE / "results.json").read_text())
tally = {}
for r in rows:
    q = m.get(r["name"], {})
    v = q.get("verdict", "-")
    tally[(r["status"], q.get("mathematica"), v)] = tally.get((r["status"], q.get("mathematica"), v), 0) + 1
    print(f"{r['name']:22s} {r['class']:11s} ours={r['status'][:6]:6s} {r['seconds']:6.3f}s  M={q.get('mathematica')} "
          f"{q.get('mSeconds')}s  {v}")
print()
for k, n in sorted(tally.items(), key=str):
    print(n, k)
