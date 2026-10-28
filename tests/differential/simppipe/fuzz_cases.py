"""mkfuzz.py SEED N out.json : random cases from rule-database lhs instantiated with random subexpressions."""
import json, random, re, sys
from wolfsymb import simprules as S
from wolfsymb.simprules_data import MOVES
seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
R = random.Random(seed)
specs = [sp for sp in list(S.RULES) + list(S.EXPANDING) + list(MOVES)]
ATOMS = ["x", "y", "z", "t", "a", "n", "2", "3", "1/2", "-1", "pi/3", "pi/4", "pi/2", "pi", "0", "1", "5/3", "sqrt(2)"]
FUN = ["sin", "cos", "tan", "exp", "log", "sqrt", "abs", "sinh", "cosh", "atan", "floor", "sign"]
def term(d=0):
    r = R.random()
    if d >= 2 or r < 0.45: return R.choice(ATOMS)
    if r < 0.6: return f"({term(d+1)} + {term(d+1)})"
    if r < 0.7: return f"({term(d+1)} * {term(d+1)})"
    if r < 0.78: return f"({term(d+1)})^{R.choice(['2','3','1/2','-1','n'])}"
    if r < 0.83: return f"-({term(d+1)})"
    return f"{R.choice(FUN)}({term(d+1)})"
ASM = [None, ["x > 0"], ["x > 0", "y > 0"], ["x < 0"], ["element(x, reals)"], ["element(n, integers)"],
       ["element(x, reals)", "element(y, reals)", "element(n, integers)"], ["x > 0", "y < 0", "z > 1"],
       ["a > 1", "x > 0"], ["0 < x", "x < 1"], ["-1 < x", "x < 1"], ["element(t, reals)", "t > 0", "n >= 0"],
       ["x >= 0", "y >= 0"], ["element(z, integers)", "z > 0"]]
def inst(sp):
    t = sp["lhs"]
    vs = sorted(sp["vars"], key=len, reverse=True)
    m = {v: f"({term()})" if R.random() < 0.6 else R.choice(ATOMS) for v in vs}
    for v in sp.get("types", {}):
        if sp["types"][v] == "literalinteger": m[v] = str(R.choice([1, 2, 3, -1, -2]))
    return re.sub(r"\b(" + "|".join(map(re.escape, vs)) + r")\b", lambda mo: m[mo.group(1)], t)
cases = []
for i in range(n):
    e = inst(R.choice(specs))
    r = R.random()
    if r < 0.3: e = f"{e} + {term(1)}"
    elif r < 0.45: e = f"({e}) * {term(1)}"
    elif r < 0.5: e = f"({e})^{R.choice(['2','1/2','-1'])}"
    elif r < 0.6: e = f"{e} + {inst(R.choice(specs))}"
    cases.append(dict(id=f"f{seed}_{i}", kind="api", fn=R.choice("SSF"), expr=e, assume=R.choice(ASM), clear=True))
json.dump(cases, open(out, "w"))
