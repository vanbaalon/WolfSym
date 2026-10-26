"""Coverage of the function reference examples (plan-help H6).

(a) every script builtin has a ``%ws`` (script) example on its help page;
(b) every documented option of every Python record is passed explicitly (``option=...``) in some example code
    block of that record.
Exceptions are listed below, each with its reason."""

import json
import re
from pathlib import Path

import pytest

HELP = Path(__file__).resolve().parents[2] / "python" / "wolfsymb" / "_help.json"

# Script names without a ws example: operators and plotting names (documented with the plotting reference).
WS_ALLOWLIST = {
    **{op: "operator key of the interpreter, documented in the scripts guide" for op in
       ("+", "-", "*", "/", "^", "neg", "list", "set")},
    **{n: "plotting name, documented by the plotting reference (visualization.py)" for n in
       ("plot", "plot3d", "listPlot", "contourPlot", "densityPlot", "parametricPlot", "gridPlot", "overlayPlot",
        "samplePlot", "enclosurePlot", "savePlot", "publishPlot", "slider", "expressionGraph", "tensorNetwork")},
}

# Options that are not demonstrated by an explicit call.
COMMON_OPTIONS = {
    "context": "pass-through: the Context to build in; every example uses the default context",
    "budget": "pass-through: a Budget limiting the work; shown on the `budget` page",
}
OPTION_ALLOWLIST = {
    ("Ball", "certified"): "a field of a result object that only the evaluators construct; it is read, not passed",
    ("Ball", "rad"): "the exact radius field of a result object that only the evaluators construct; read through "
                     "radius_exact / radius_text",
    ("ParametricSolutions", "form"): "constructor field filled by `solve`; read-only for users, no public attribute",
    ("ParametricSolutions", "given"): "constructor field filled by `solve`; the parameters are passed to `solve` instead",
}


@pytest.fixture(scope="module")
def functions():
    return json.loads(HELP.read_text())["functions"]


def _codes(record):
    return [b.get("code", "") for blocks in record.get("examples", {}).values() for b in blocks]


def test_every_script_builtin_has_a_ws_example():
    from wolfsymb.reference import help_record
    from wolfsymb.script import BUILTINS, SPECIAL
    missing = []
    for name in sorted(set(BUILTINS) | set(SPECIAL), key=str):
        if name in WS_ALLOWLIST:
            continue
        record = help_record(name)
        blocks = [b for bl in (record or {}).get("examples", {}).values() for b in bl]
        if not any(b.get("lang") == "ws" for b in blocks):
            missing.append(name)
    assert not missing, f"script builtins without a %ws example: {missing}"


def test_ws_allowlist_is_not_stale():
    from wolfsymb.reference import help_record
    from wolfsymb.script import BUILTINS, SPECIAL
    unknown = [n for n in WS_ALLOWLIST if n not in BUILTINS and n not in SPECIAL]
    # plotting names may be absent in a build without graphics; operators must exist
    assert not [n for n in unknown if n in ("+", "-", "*", "/", "^", "neg", "list", "set")]


def test_every_documented_option_is_passed_in_an_example(functions):
    missing = []
    for name, record in sorted(functions.items()):
        options = record.get("options") or {}
        if not options:
            continue
        code = "\n".join(_codes(record))
        for option in options:
            if option in COMMON_OPTIONS or (name, option) in OPTION_ALLOWLIST:
                continue
            if not re.search(r"\b" + re.escape(option) + r"\s*=(?!=)", code):
                missing.append(f"{name}.{option}")
    assert not missing, f"documented options never passed in an example: {missing}"


def test_option_allowlist_is_not_stale(functions):
    for (name, option), reason in OPTION_ALLOWLIST.items():
        assert reason
        record = functions.get(name)
        assert record and option in (record.get("options") or {}), f"{name}.{option} is no longer an option"
        code = "\n".join(_codes(record))
        assert not re.search(r"\b" + re.escape(option) + r"\s*=(?!=)", code), \
            f"{name}.{option} is demonstrated now: remove it from the allowlist"
