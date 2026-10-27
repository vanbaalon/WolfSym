"""One-off: assembles cases.json from the probe list, the raw Mathematica references and the group table.
Kept for provenance; the gate reads cases.json only (never needs the kernel)."""
import json, pathlib
here = pathlib.Path(__file__).parent
raw = json.load(open(here / "mathematica_raw.json"))
G = {}
def grp(name, ids):
    for i in ids:
        G[i] = name
grp("Algebraic numbers", [2, 4, 9, 10, 24, 55, 56, 73, 74, 75, 76, 79, 80, 81, 82, 113, 114, 115, 116, 117])
grp("Polynomial toolkit", [48, 49, 50, 51, 54, 64, 68, 69, 70, 71, 72])
grp("Simplification", [1, 3, 5, 6, 7, 8, 43, 44, 45, 46, 47, 57, 58, 59, 60, 61, 83, 84, 85, 86,
                       109, 110, 111, 118, 119, 120, 121, 122, 123, 124])
grp("Special values", [62, 63, 112, 125, 126])
grp("Solving", [25, 26, 27, 28, 39, 40, 41, 42, 77, 78, 93, 94, 95])
grp("Series and limits", list(range(11, 24)) + [53, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108])
grp("Transforms and distributions", [87, 88, 89, 90, 91, 92])
grp("Number theory", [65, 66, 67])
grp("Baseline (working)", list(range(29, 39)) + [52, 96, 97])
# hand-written native .ws forms for probes the converter rejects (None means no native form exists)
NATIVE = {
    58: "assuming(element(x, Reals), simplify(abs(x)^2))",
    86: "assuming(element(x, Reals), simplify(piecewise({{x, x > 0}, {-x, true}}) - abs(x)))",
    119: "assuming(element(x, Reals), simplify(log(exp(x))))",
    41: "reduce(x^2 < 1, x)",
    42: "reduce(x^2 - 3*x + 2 > 0 and x < 5, x)",
    45: "functionExpand(gamma(z+1)/gamma(z))",
    55: None, 79: None, 80: None,
    60: "simplify(sum[k : 1 .. n](k) - n*(n+1)/2)",
    61: "simplify(harmonicNumber(n+1) - harmonicNumber(n))",
    65: "factorInteger(2^64+1)",
    71: "polynomialGCD(x^4-1, x^6-1)",
    73: "roots(x^3 - 2 = 0, x)",
    89: "integrate(diracDelta(x-1)*x^2, x, 0, 2)",
    90: "laplaceTransform(t^2*exp(-t), t, s)",
    91: "fourierTransform(exp(-x^2), x, k)",
    92: "inverseLaplaceTransform(1/(s^2+1), s, t)",
    100: 'limit(1/x, x, 0, "+")',
    126: "functionExpand(besselJ(1/2, x))",
}
cases = []
for i, r in enumerate(raw, 1):
    c = {"id": "core%03d" % i, "input": r["input"], "group": G[i],
         "mathematica": {"inputform": r["out"], "leafcount": r["leafcount"], "seconds": float(r["seconds"]),
                         "timeout": r["timeout"], "kernel": "K7", "version": "15.0.1 ARM"}}
    if i in NATIVE:
        c["ws_native"] = NATIVE[i]
    cases.append(c)
assert all(i in G for i in range(1, 127))
json.dump(cases, open(here / "cases.json", "w"), indent=1)
print(len(cases), "cases")
