"""Stage 1 contracts: conversion is distinct from execution and validation."""
import io
import json

import pytest

from wolfsymb.convert import convert_report, convert_text, main
from wolfsymb.mathematica_bridge import Session
from wolfsymb.script import Interpreter, run_text


@pytest.mark.parametrize("source,expected", [
    ("x //. {x->y,y->z}", "z"),
    ("x /. {x->y,y->z}", "y"),
    ("x //. {{x->y,y->z},{x->w}}", "{z, w}"),
    ("a=1;r=x->a;a=2;x/.r", "1"),
    ("a=1;r=x:>a;a=2;x/.r", "2"),
    ("a=2;r=f[x_]->a*x;a=3;f[4]/.r", "8"),
    ("a=2;r=f[x_]:>a*x;a=3;f[4]/.r", "12"),
    ("x=99;r=f[x_]->x^2;f[3]/.r", "9"),
    ("x=99;r=f[x_]:>x^2;f[3]/.r", "9"),
    ("a=2;r=Module[{a=7},f[x_]->a*x];a=3;f[4]/.r", "28"),
    ("a=2;r=Module[{a=7},f[x_]:>a*x];a=3;f[4]/.r", "28"),
    ("{x,x^2}/.x:>3", "{3, 9}"),
    ("a=1;r=a->2;{a,b}/.r", "{2, b}"),
    ("a=1;r=a:>2;a=3;{1,a}/.r", "{2, 3}"),
    ("n=0;r=x->n++;{x,x}/.r", "{0, 0}"),
    ("n=0;r=x:>n++;{x,x}/.r", "{0, 1}"),
    ("n=0;r=f[x_]->n++;{f[1],f[2]}/.r", "{0, 0}"),
    ("n=0;r=f[x_]:>n++;{f[1],f[2]}/.r", "{0, 1}"),
    ("n=0;{n++,n,--n,n--,n}", "{0, 1, 0, 0, -1}"),
    ("f[x_] := x^2; f[3]", "9"),
    ("f[x]", "f[x]"),
    ("System`Sin[0]", "0"),
])
def test_evaluation_contract(source, expected):
    reply = Session().eval(source)
    assert reply["ok"], reply
    assert reply["output"] == expected


@pytest.mark.parametrize("source,reason", [
    ("x //. {x->y,y->x}", "cycle"),
    ("ReplaceRepeated[x,{x->f[x]},MaxIterations->3]", "iteration_limit"),
    ("ReplaceRepeated[x,{x:>y,y:>x},MaxIterations->4]", "iteration_limit"),
])
def test_nonconvergence(source, reason):
    reply = Session().eval(source)
    assert not reply["ok"]
    assert reply["error"]["code"] == "E_REPLACE_LIMIT"
    assert reply["error"]["data"]["reason"] == reason


@pytest.mark.parametrize("source", [
    "Integrate[1/x,{x,-1,1},PrincipalValue->True]",
    "Integrate[x,x,GenerateConditions->False]",
    "NSolve[x^2==2,x,WorkingPrecision->50]",
    "N[Pi,AccuracyGoal->20]",
    "N[Pi,PrecisionGoal->20]",
    "Simplify[x,Assumptions->x>0,TimeConstraint->1]",
    "System`UnknownStageOneBuiltin[5]",
    "System`UnknownNewBuiltin[x]",
    "Map[System`UnknownStageOneBuiltin,{1,2}]",
    "Hold[Print[1]]",
    "HoldComplete[x]",
    "Monitor[1+1, x]",
    "Integrate[x,x,System`Rule[System`GenerateConditions,False]]",
    'Plot[x,{x,0,1},PlotLabel:>"label"]',
    'Needs["xAct`"]',
    '1+Get["rules.m"]',
    "ReplaceRepeated[x,x->y,MaxIterations->Infinity]",
])
def test_unsupported_semantics_are_retained_and_rejected(source):
    report = convert_report(source, "fixture.m")
    assert report["status"] == "unsupported"
    assert not report["executable"] and not report["executed"] and not report["validated"]
    assert report["statements"][0]["source_text"] == source
    assert report["statements"][0]["input_tree"]
    assert all(d["where"]["source"] == "fixture.m" for d in report["diagnostics"])
    reply = Session().eval(source)
    assert reply["error"]["code"] == "E_MMA_COMPAT"


def test_timing_returns_seconds_and_value():
    reply = Session().eval("Last[Timing[1+1]]")
    assert reply["ok"] and reply["output"] == "2"


def test_pv_retained_in_intermediate_tree():
    report = convert_report("Integrate[1/x,{x,-1,1},PrincipalValue->True]")
    assert "PrincipalValue" in json.dumps(report["statements"][0]["input_tree"])
    assert "PrincipalValue" in json.dumps(report["diagnostics"])


def test_precision_is_honored():
    reply = Session().eval("N[Pi,50]")
    assert reply["ok"]
    assert reply["output"].startswith("3.1415926535897932384626433832795028841971693993751")
    assert "`50" in reply["output"]


def test_inert_and_rejected_scripts_have_no_executable_prefix_even_keep_going():
    for source, mode in [("a=99;System`UnknownStageOneBuiltin[5];b=99", "strict"), ("a=99;b=99", "inert")]:
        report = convert_report(source, mode=mode)
        it = Interpreter(out=io.StringIO(), keep_going=True)
        it.run(report["script"])
        assert "a" not in it.env and "b" not in it.env
        assert it.errors
        assert not report["executed"] and not report["executable"]


def test_bridge_rejection_does_not_mutate_session():
    session = Session()
    session.eval("a=1")
    reply = session.eval("a=99;System`UnknownStageOneBuiltin[5]")
    assert not reply["ok"] and reply["printed"] == ""
    assert session.eval("a")["output"] == "1"


def test_source_locations_and_nested_blank_lines():
    report = convert_report("x=1;\n\n\n\nSystem`UnknownStageOneBuiltin[5]", "example.m")
    assert report["diagnostics"][0]["where"]["line_start"] == 5
    assert Session().eval("Total[{1,\n\n2}]")["output"] == "3"
    report = convert_report("(* nested (* comment *)\n\nrest *)\nx+1")
    assert report["executable"]


def test_user_symbol_is_partial_and_never_claimed_validated():
    report = convert_report("myIntegral[x]")
    assert report["status"] == "partial" and report["executable"]
    assert not report["validated"]
    assert any(d["kind"] == "user_function" for d in report["diagnostics"])


def test_cli_report_and_exit_status(tmp_path, capsys):
    path = tmp_path / "input.m"
    path.write_text("System`UnknownStageOneBuiltin[5]")
    assert main(["--report", str(path)]) == 1
    assert json.loads(capsys.readouterr().out)["status"] == "unsupported"
    path.write_text("x+1")
    assert main(["--report", "--inert", str(path)]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["mode"] == "inert" and not report["executable"]


def test_native_pattern_rules_remain_delayed():
    out = io.StringIO()
    it = run_text("a := 2\nr := f(?x) -> a*x\na := 3\ncheck(f(4) /. r = 12)", out=out)
    assert it.passed == 1 and not it.failed, out.getvalue()
