"""One name table: parse, scripts and the Mathematica converter resolve a built-in name to the same head."""
import io

import pytest

import wolfsymb as w
from wolfsymb import script as S
from wolfsymb import convert


def _script_value(text):
    it = S.Interpreter(io.StringIO(), False)
    it.run(text + "\n", "t")
    return None if it.failed else it.env.get("previousResult")


def _head_of(e):
    return (e.head.name, e.head.is_builtin) if isinstance(e, w.Expr) and e.kind == "call" else None


# names whose script call evaluates or rewrites (an operation, not a head): compared only for built-in heads
def _builtin_head_names():
    names = set()
    for n in S.BUILTINS:
        for ar in (1, 2, 3, 4):
            try:
                e = w.parse(f"{n}({', '.join('xyzu'[:ar])})")
            except Exception:  # noqa: BLE001
                continue
            if e.kind == "call" and e.head.is_builtin:
                names.add((n, ar))
    return sorted(names)


def test_script_builtin_names_agree_with_parse():
    checked = 0
    for n, ar in _builtin_head_names():
        args = ", ".join("xyzu"[:ar])
        r = _script_value(f"{n}({args})")
        p = w.parse(f"{n}({args})")
        if isinstance(r, w.Expr) and r.kind == "call":
            assert _head_of(r) == _head_of(p), (n, ar, r, p)
            checked += 1
    assert checked > 50


@pytest.mark.parametrize("name,args", [("gamma", "x"), ("ceiling", "x"), ("ceil", "x"), ("sin", "x"),
                                       ("polygamma", "x, y"), ("zeta", "x")])
def test_known_aliases(name, args):
    r = _script_value(f"{name}({args})")
    p = w.parse(f"{name}({args})")
    assert p.head.is_builtin and _head_of(r) == _head_of(p)


def test_gamma_call_vs_symbol():
    assert w.parse("gamma(x)") == w.parse("Gamma(x)")
    g = w.parse("gamma")                       # a bare name stays a symbol (as in scripts)
    assert g.kind == "symbol"
    assert w.parse("gamma + 1").kind == "add"


def test_undeclared_other_names_stay_opaque():
    assert not w.parse("userFn(x)").head.is_builtin


def test_converter_names_resolve_to_script_names():
    """Every Mathematica head of convert._SAME that maps to a script name defined as a built-in head: the converted
    script call and the Mathematica parse give the same head."""
    arities = {"Gamma": 1, "Ceiling": 1, "Floor": 1, "Zeta": 1, "PolyGamma": 2, "Sin": 1, "ArcSin": 1,
               "Erf": 1, "BesselJ": 2, "LegendreP": 2}
    for mma, n in arities.items():
        args = ", ".join("xy"[:n])
        p = w.parse(f"{mma}[{', '.join('xy'[:n])}]", dialect="mathematica")
        script_name = convert._SAME.get(mma)
        if script_name is None:
            continue
        r = _script_value(f"{script_name}({args})")
        assert _head_of(r) == _head_of(p), (mma, r, p)
