"""Exact Eigensystem corpus (core plan W9-6): matrices whose exact eigenvalues and eigenvectors WolfSymb returns as
Mathematica's Eigensystem does (same order of the values, same normalization of the vectors). Matrices are WolfSymb
text rows; ``mathematica.json`` holds Mathematica 15's answers evaluated at 30 digits (parameters at PARAMS), produced
by ``wl()`` through Wolfbook. ``run.py`` compares."""

PARAMS = {"a": "3/7", "b": "5/3", "c": "2/9", "d": "-4/5"}

CASES = [
    ("sym2", [["2", "1"], ["1", "2"]]),
    ("quad-irr", [["1", "2"], ["3", "4"]]),
    ("rotation", [["0", "1"], ["-1", "0"]]),
    ("jordan2", [["1", "1"], ["0", "1"]]),
    ("identity3", [["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]]),
    ("tridiag3", [["2", "1", "0"], ["1", "3", "1"], ["0", "1", "4"]]),
    ("swap2", [["0", "1"], ["1", "0"]]),
    ("sym-ab", [["a", "b"], ["b", "a"]]),
    ("general-2x2", [["a", "b"], ["c", "d"]]),
    ("block3", [["2", "0", "0"], ["0", "3", "4"], ["0", "4", "9"]]),
    ("cubic-root", [["0", "0", "1"], ["1", "0", "0"], ["0", "1", "1"]]),
    ("int4", [["1", "2", "0", "1"], ["2", "1", "1", "0"], ["0", "1", "3", "2"], ["1", "0", "2", "3"]]),
    ("jordan3", [["2", "1", "0"], ["0", "2", "1"], ["0", "0", "2"]]),
    ("rational-entries", [["1", "1/2"], ["1/3", "1/4"]]),
    ("gaussian", [["1", "I"], ["-I", "1"]]),
    ("triangular-sym", [["a", "b"], ["0", "c"]]),
    ("rotation-sym", [["a", "-b"], ["b", "a"]]),
    ("nilpotent3", [["0", "1", "0"], ["0", "0", "1"], ["0", "0", "0"]]),
    ("cyclic3", [["0", "1", "0"], ["0", "0", "1"], ["1", "0", "0"]]),
    ("laplacian3", [["2", "-1", "0"], ["-1", "2", "-1"], ["0", "-1", "2"]]),
    ("asym2", [["4", "1"], ["2", "3"]]),
    ("singular3", [["1", "2", "3"], ["4", "5", "6"], ["7", "8", "9"]]),
    ("cubic3", [["1", "2", "3"], ["4", "5", "6"], ["7", "8", "10"]]),
    ("diag-sym3", [["a", "1", "0"], ["0", "a", "0"], ["0", "0", "b"]]),
    ("partial-defect4", [["3", "1", "0", "0"], ["0", "3", "0", "0"], ["0", "0", "3", "0"], ["0", "0", "0", "5"]]),
    ("quartic-companion", [["0", "0", "0", "-2"], ["1", "0", "0", "0"], ["0", "1", "0", "1"], ["0", "0", "1", "0"]]),
]


def wl():
    """The Mathematica batch: writes mathematica.json, name -> N[Eigensystem[m] /. params, 30] with every number as
    the InputForm string of {re, im}."""
    rows = []
    rules = ", ".join(f"{k} -> {v}" for k, v in PARAMS.items())
    for name, m in CASES:
        mm = "{" + ", ".join("{" + ", ".join(m_ for m_ in r) + "}" for r in m) + "}"
        rows.append(f'"{name}" -> N[Eigensystem[{mm}] /. {{{rules}}}, 30]')
    # every number as {re, im} decimal strings (CForm, no precision marks)
    return ("Export[\"" + str(__import__("pathlib").Path(__file__).resolve().parent / "mathematica.json") + "\", "
            "Block[{a, b, c, d}, ExportString[Map[Replace[#, z_?NumericQ :> ToString[{Re[z], Im[z]}, InputForm], {-1}] &, "
            "Association[" + ", ".join(rows) + "]], \"JSON\", \"Compact\" -> True]], \"Text\"]")


if __name__ == "__main__":
    print(wl())
