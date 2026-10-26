"""Structured errors and messages (plan H3, docs/plan-help.md §4)."""

import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

import wolfsymb as w
from wolfsymb import diagnostics, errors, messages
from wolfsymb.script import ScriptError, check_text, run_text

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))


def test_every_error_code_has_a_registry_entry_and_a_page():
    codes = {c.code for c in errors._BY_NAME.values()} | {"E_PYTHON"}
    assert codes == set(diagnostics.ERRORS)
    for code in codes:
        assert (ROOT / "docs_external" / "errors" / f"{code}.md").exists(), code


@pytest.mark.parametrize("code", [c for c, i in diagnostics.ERRORS.items() if i["example"]])
def test_every_example_raises_its_code(code):
    from build_reference import trigger
    ex = trigger(diagnostics.ERRORS[code]["example"])
    assert getattr(ex, "code", None) == code


def test_payload_fields():
    x = w.symbol("x")
    with pytest.raises(errors.UsageError) as info:
        w.integrate(x, x, asume=None)
    d = info.value.to_dict()
    assert d["code"] == "E_USAGE" and d["did_you_mean"] == ["assume", "assumptions"] and d["where"]["function"] == "integrate"
    assert "assume" in d["hint"] and d["doc"] == "docs_external/errors/E_USAGE.md"
    assert "did you mean assume" in str(info.value) and "hint:" in str(info.value)
    json.dumps(d)                                                     # serialisable


def test_usage_error_for_missing_arguments_shows_the_forms():
    with pytest.raises(errors.UsageError) as info:
        w.integrate()
    assert info.value.hint.startswith("forms: integrate(f, x)")


def test_parse_error_column_and_caret():
    with pytest.raises(errors.ParseError) as info:
        w.parse("sin(x)) + 1")
    assert info.value.where["column"] == 7 and info.value.hint.rstrip().endswith("^")


def test_wolfsymb_errors_still_derive_from_builtin_exceptions():
    with pytest.raises(ZeroDivisionError):
        w.symbol("x") / 0
    with pytest.raises(TypeError):
        w.integrate(w.symbol("x"), w.symbol("x"), bogus=1)


# ---------------------------------------------------------------- scripts

def script_error(src):
    with pytest.raises(ScriptError) as info:
        run_text(src + "\n", out=io.StringIO())
    return info.value


def test_script_errors_are_located():
    e = script_error("x := 1\ny := (1 + 2))")
    assert e.code == "E_PARSE" and e.where["line"] == 2 and e.where["column"] == 13
    assert str(e).splitlines()[-1].strip() == "^"
    assert isinstance(e, errors.WolfSymbError) and e.message.startswith("cannot parse")


def test_unknown_function_suggests():
    e = script_error('integrat("a")')
    assert isinstance(e, errors.UnknownFunctionError) and e.code == "E_UNKNOWN_FUNCTION"
    assert e.did_you_mean[0] == "integrate" and "did you mean integrate" in str(e)


def test_arity_errors_show_the_forms():
    e = script_error("range(1, 2, 3, 4)")
    assert e.code == "E_ARITY" and "range(a, b, step)" in e.hint
    e = script_error("f(x) := x^2\nf(1, 2)")
    assert e.code == "E_ARITY" and e.hint == "f(x)" and e.where["function"] == "f"


def test_underlying_codes_survive_in_scripts():
    assert script_error("1/0").code == "E_DIVISION_BY_ZERO"
    assert script_error("first({})").code == "E_SCRIPT"


def test_spell_warning_once_per_name():
    it = run_text("a := Integrate(x^2, x)\nb := Integrate(x, x)\nc := A(r) + Fn(r)\n", out=io.StringIO())
    spells = [p for p in it.warning_payloads if p["code"] == "W_SPELL"]
    assert len(spells) == 1 and "did you mean integrate" in spells[0]["message"]


def test_check_without_running():
    diags = check_text("x := 2\n  y := Integrate(x^2, z)\nv := (1 +\n   2) )\n")
    assert [(d["code"], d["line"], d["column"]) for d in diags] == [("W_SPELL", 2, 8), ("E_PARSE", 4, 7)]


def test_run_json(tmp_path):
    f = tmp_path / "a.ws"
    f.write_text("x := 2\nfirst({})\ncheck(x = 2)\n")
    exe = [sys.executable, "-c", "from wolfsymb.script import main; import sys; sys.exit(main(sys.argv[1:]))"]
    r = subprocess.run(exe + ["run", "--json", str(f)], capture_output=True, text=True)
    rows = [json.loads(line) for line in r.stdout.splitlines()]
    assert r.returncode == 1 and rows[1]["ok"] is False and rows[1]["error"]["code"] == "E_SCRIPT"
    assert rows[2]["output"].strip() == "✓ check(x = 2)" and rows[-1]["summary"]["errors"] == 1
    r = subprocess.run(exe + ["explain", "W_SPELL"], capture_output=True, text=True)
    assert r.stdout.startswith("W_SPELL: message")


# ---------------------------------------------------------------- messages

def test_messages_off_on_quiet_and_aliases():
    with messages.collect() as seen:
        messages.message("W_UNVERIFIED", "a")
        with messages.quiet("W_UNVERIFIED"):
            messages.message("W_UNVERIFIED", "b")
        messages.off("General::spell1")                              # a Mathematica tag
        messages.message("W_SPELL", "c")
        messages.on("W_SPELL")
        messages.message("W_SPELL", "d")
    assert [(m.code, m.text) for m in seen] == [("W_UNVERIFIED", "a"), ("W_SPELL", "d")]
    with pytest.warns(messages.WolfSymbWarning):
        messages.message("W_PRECISION", "e")
    assert w.explain("General::shdw").startswith("W_SHADOW")
    with pytest.raises(KeyError):
        messages.resolve("W_NOPE")


def test_script_warnings_carry_codes():
    it = run_text("sin := 3\n", out=io.StringIO())
    assert any("W_SHADOW" in t for t in it.warnings)
