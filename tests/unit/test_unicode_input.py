"""Unicode in scripts (FacetIR §4.2.1): identifier letters, marks and subscripts, operator glyphs,
prefix roots, superscript exponents, degrees, vulgar fractions and the double-struck domains."""
import contextlib
import io

import pytest

from wolfsymb import script


def run(src):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        script.run_text(src)
    return buf.getvalue().strip().splitlines()[-1].strip()


@pytest.mark.parametrize("src, out", [
    ("print(α^2 + β*γ)", "α^2 + β * γ"),
    ("print(x₁ + x₂^2)", "x₂^2 + x₁"),
    ("print(â + x̄ + ṗ + v⃗)", "v⃗ + x̄ + â + ṗ"),
    ("print(𝓛 + ℒ + ℋ)", "ℋ + ℒ + 𝓛"),
    ("print(𝐱 + 1)", "𝐱 + 1"),
    ("print(ℵ + Ж)", "Ж + ℵ"),
    ("print(ℏ*ω - ħ*ω)", "0"),                 # ℏ and ħ are one symbol
    ("print(ℝ)", "Reals"),
    ("print(x ∈ ℝ)", "element(x, Reals)"),
])
def test_identifiers_and_domains(src, out):
    assert run(src) == out


@pytest.mark.parametrize("src, out", [
    ("print(2×3)", "6"),
    ("print(a·b - a⋅b)", "0"),
    ("print(6 ÷ 4)", "3/2"),
    ("print(5 − 3)", "2"),
    ("print(−2)", "-2"),
    ("print(true ∧ false)", "false"),
    ("print(true ∨ false)", "true"),
    ("print(¬true)", "false"),
    ("print(1 ⩽ 2)", "true"),
    ("print(x^2 /. x ⟶ 3)", "9"),
])
def test_operator_glyphs(src, out):
    assert run(src) == out


@pytest.mark.parametrize("src, out", [
    ("print(√2 * √2)", "2"),
    ("print(√(x + 1))", "sqrt(x + 1)"),
    ("print(2√2 * √2)", "4"),
    ("print(√x^2)", "x"),                      # √ binds tighter than ^: (√x)^2
    ("print(∛8)", "2"),
    ("print(∜16)", "2"),
    ("print(x²)", "x^2"),
    ("print(x¹⁰)", "x^10"),
    ("print(x⁻¹)", "1 / x"),
    ("print(yⁿ)", "y^n"),
    ("print(sin(30°))", "1/2"),
    ("print(½ + ¾)", "5/4"),
    ("print(∂(x^3, x))", "3 * x^2"),
    ("print(∫(x, x))", "x^2 / 2"),
    ("print(∑[k : 1 .. 10](k²))", "385"),
    ("u(t) := t^3\nprint(u′(2))", "12"),
    ("u(t) := t^3\nprint(u″(2))", "12"),
])
def test_math_notation(src, out):
    assert run(src) == out


# --- NFC at the lexer, VS Code grammar, Mathematica subscripts ---------------------------------------------

@pytest.mark.parametrize("decomposed, precomposed", [
    ("é", "é"),                    # é
    ("ā", "ā"),                    # ā
    ("ế", "ế"),              # ế (stacked marks)
    ("ά", "ά"),               # ά
    ("й", "й"),               # й
    ("ö", "ö"),                    # ö
])
def test_nfc_identifiers(decomposed, precomposed):
    assert run(f"{precomposed} := 3\nprint({decomposed} + 1)") == "4"
    assert run(f"{decomposed} := 5\nprint({precomposed} * 2)") == "10"
    assert run(f"print({decomposed} - {precomposed})") == "0"


def test_nfc_leaves_uncomposable_marks():
    assert run("print(x̄ - x̄)") == "0"          # x + macron has no precomposed form
    assert run("print(é₁ - é₁)") == "0"


@pytest.mark.parametrize("text, mma", [
    ("x₁", "Subscript[x, 1]"),
    ("x₁₂", "Subscript[x, 12]"),
    ("vₓ", "Subscript[v, x]"),
    ("x₁ + x₂*y", "Subscript[x, 2]*y + Subscript[x, 1]"),
    ("αᵢ", "Subscript[α, i]"),
])
def test_mathematica_subscripts(text, mma):
    from wolfsymb import from_mathematica, parse, to_mathematica
    e = parse(text)
    assert to_mathematica(e) == mma
    if "α" not in mma:                                      # the reader takes ASCII input only
        assert from_mathematica(to_mathematica(e)) == e


def test_vscode_grammar_scopes():
    import json
    from pathlib import Path
    g = json.loads((Path(__file__).parents[2] / "tools/vscode-ws/syntaxes/wolfsymb.tmLanguage.json").read_text())
    rep = g["repository"]
    ops = rep["operators"]["match"]
    for ch in "→⟶≤≥≠≔×·÷−∧∨¬∈":
        assert ch in ops
    for key, chars in (("unicodeRoots", "√∛∜"), ("unicodeCalculus", "∂∑∏∫"), ("unicodeDomains", "ℝℂℤℚℙ"),
                       ("unicodeNumbers", "°½⁻²")):
        m = json.dumps(rep[key], ensure_ascii=False)
        assert all(c in m for c in chars), key
    assert "ħ" in rep["constants"]["match"]
    ident = rep["unicodeIdentifiers"]["match"]
    for rng in ("03B1" if False else "0386", "1D400", "2080", "1E00", "0400"):
        assert rng in ident
    assert {"include": "#unicodeIdentifiers"} in g["patterns"]
