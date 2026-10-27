"""Write mathematica_input.wl (cases with WolfSymb solutions) from results.json for compare.wl."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = json.loads((HERE / "results.json").read_text())
order = lambda r: 1 if r["class"] in ("riccati", "bernoulli", "homogeneous", "exact", "intfactor", "clairaut") else 2
out = ["$cases = {"]
parts = []
for r in rows:
    if r["status"] != "solved":
        ours = "{}"
    elif r.get("implicit"):
        ours = "{" + ", ".join(w for w in r["wl"]) + "}"
    else:
        ours = "{" + ", ".join(r["wl"]) + "}"
    parts.append(f'  {{"{r["name"]}", ({r["eq"]}) == 0, {ours}, {order(r)}, {"True" if r.get("implicit") else "False"}}}')
out.append(",\n".join(parts))
out.append("};")
out.append("$results = {};\nrunCases[a_, b_] := ($results = Join[$results, Apply[cmpCase, $cases[[a ;; b]], {1}]]; Length[$results]);")
(HERE / "mathematica_input.wl").write_text("\n".join(out) + "\n")
print(len(rows), "cases")
