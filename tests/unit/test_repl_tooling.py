"""The REPL and the VS Code grammar for .ws scripts (round-2 plan B4)."""

import io
import json
import pathlib
import subprocess
import sys

from wolfsymb.repl import Session, needs_more

ROOT = pathlib.Path(__file__).resolve().parents[2]


def test_continuation_rules():
    assert needs_more("f(x) := x^2 +") and needs_more("g({1, 2,") and needs_more('s := "open')
    assert not needs_more("f(3)") and not needs_more("a := 1  # comment (")
    assert needs_more("m := {{1, 2},") and not needs_more("m := {{1, 2}, {3, 4}}")


def test_session_prints_results_and_survives_errors():
    out = io.StringIO()
    s = Session(out=out)
    assert s.run("f(x) := x^2 + 1") and s.run("f(3)")
    assert not s.run("1/0")
    assert s.run("P := class(fields(a), b := 2 a)") and s.run("P(a := 4)::b")
    lines = out.getvalue().splitlines()
    assert lines[0] == "10" and lines[1].startswith("error: ") and lines[2] == "8"
    assert "expand" in s.complete("exp") and "f" in s.complete("f")


def test_repl_command_line():
    r = subprocess.run([sys.executable, "-m", "wolfsymb", "repl"], input="x := 2 +\n 3\nx^2\n:quit\n",
                       capture_output=True, text=True, timeout=60)
    assert "25" in r.stdout


def test_vscode_grammar_lists_the_vocabulary():
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_vscode_grammar.py")], check=True, capture_output=True)
    g = json.loads((ROOT / "tools" / "vscode-ws" / "syntaxes" / "wolfsymb.tmLanguage.json").read_text())
    names = g["repository"]["builtins"]["match"]
    for n in ("dsolve", "frobenius", "lieAlgebra", "besselJ", "factor"):
        assert n in names
    pkg = json.loads((ROOT / "tools" / "vscode-ws" / "package.json").read_text())
    assert pkg["contributes"]["languages"][0]["extensions"] == [".ws"]
