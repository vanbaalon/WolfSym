"""Runtime help from the reference index (plan H0/H2, docs/plan-help.md)."""

import io
import json
import subprocess
import sys
from pathlib import Path

import wolfsymb as w
from wolfsymb import reference as R

ROOT = Path(__file__).resolve().parents[2]


def test_index_schema_and_freshness():
    idx = R.help_index()
    assert idx["schema"] == "wolfsymb-help/1" and len(idx["functions"]) > 250
    sys.path.insert(0, str(ROOT / "tools"))
    import build_reference
    _, entries, _ = build_reference.load_sources()
    missing = sorted(set(entries) - set(idx["functions"]))
    assert not missing, f"_help.json is stale (run tools/build_reference.py): {missing[:5]}"
    r = idx["functions"]["integrate"]
    for key in ("summary", "usage", "examples", "options", "errors", "aliases", "status"):
        assert key in r


def test_every_export_has_a_docstring():
    undocumented = [n for n in w.__all__ if callable(getattr(w, n)) and not (getattr(w, n).__doc__ or "").strip()]
    assert undocumented == []
    assert "help('sqrt', full=True)" in w.sqrt.__doc__ or w.sqrt.__doc__.strip()


def test_lookup_by_name_alias_and_suggestions():
    assert R.help_record("Integrate")["name"] == "integrate"         # Mathematica name, case-insensitive
    assert R.help_record("EllipticK")["name"] == "ellipticK"
    assert w.info(w.integrate).name == "integrate"
    try:
        w.info("integrat")
    except KeyError as ex:
        assert "integrate" in ex.args[0]
    else:
        raise AssertionError("expected KeyError")


def test_names_search_options_guides_explain():
    assert {"ellipticE", "ellipticF", "ellipticK", "ellipticPi"} <= set(w.names("*elliptic*"))
    assert w.search("natural logarithm")[0][0] == "log"
    assert w.options("abort")["controller"]["default"] is None
    assert "calculus" in w.guide() and "Derivatives" in w.guide("calculus")
    assert w.explain("E_ARITY").startswith("E_ARITY: ArityError")


def test_cards_and_full_pages():
    card = R.help_text("ellipticK")
    assert card.startswith("ellipticK(m)") and "Example:" in card and len(card.splitlines()) < 25
    full = R.help_text("integrate", full=True)
    assert full.startswith("# integrate") and "## Basic examples" in full
    assert w.info("integrate")._repr_markdown_() == full
    assert "besselJ" in R.help_text("*bessel*")


def test_script_and_repl_help():
    from wolfsymb.repl import help_command
    from wolfsymb.script import run_text
    out = io.StringIO()
    run_text('help(integrate)\nhelp("*bessel*")\nnames("ellipticP*")\n', out=out)
    text = out.getvalue()
    assert "integrate(f, x)" in text and "besselJ" in text and "ellipticPi" in text
    assert help_command("?evaluate").startswith("evaluate(")
    assert help_command("??integrate").startswith("# integrate")
    assert "ellipticK" in help_command("?*elliptic*")
    assert "log" in help_command("?? natural logarithm")


def test_cli_help_json():
    exe = [sys.executable, "-c", "from wolfsymb.script import main; import sys; sys.exit(main(sys.argv[1:]))"]
    r = subprocess.run(exe + ["help", "sqrt", "--json"], capture_output=True, text=True)
    assert r.returncode == 0 and json.loads(r.stdout)["name"] == "sqrt"
    r = subprocess.run(exe + ["help", "integrat"], capture_output=True, text=True)
    assert r.returncode == 1 and "did you mean integrate" in r.stderr


# ---------------------------------------------------------------- coverage and signatures (plan H1)

_ELSEWHERE = {"plot", "explore", "sample_plot", "enclosure_plot",          # graphics (documented in visualization.md)
              "slider", "gridPlot", "overlayPlot", "expressionGraph", "tensorNetwork", "listPlot", "savePlot",
              "publishPlot", "plot3d", "densityPlot", "contourPlot", "parametricPlot", "samplePlot", "enclosurePlot"}


def test_every_export_has_a_record():
    import types
    missing = [n for n in w.__all__ if not isinstance(getattr(w, n), types.ModuleType)
               and n not in _ELSEWHERE and R.help_record(n) is None]
    assert missing == [], missing


def test_every_script_name_has_a_record():
    from wolfsymb.script import BUILTINS, SPECIAL
    operators = {"+", "-", "*", "/", "^", "neg", "list", "set"}            # arithmetic and list literals
    missing = [k for k in list(BUILTINS) + list(SPECIAL)
               if k not in _ELSEWHERE | operators and R.help_record(k) is None]
    assert missing == [], missing


def test_documented_options_exist_in_the_signatures():
    import inspect
    sys.path.insert(0, str(ROOT / "tools"))
    import build_reference
    _, entries, _ = build_reference.load_sources()
    bad = []
    for name, e in entries.items():
        fn = build_reference.resolve(e)
        if not callable(fn) or not e.options:
            continue
        try:
            sig = inspect.signature(fn)
        except (TypeError, ValueError):
            continue
        if any(p.kind == p.VAR_KEYWORD for p in sig.parameters.values()):
            continue
        for opt in e.options:
            if opt not in sig.parameters:
                bad.append(f"{name}.{opt}")
    assert bad == [], bad
