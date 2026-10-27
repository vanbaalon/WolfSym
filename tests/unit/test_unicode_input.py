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
