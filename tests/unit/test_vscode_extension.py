"""The VS Code extension for .ws scripts (help plan H4): generated data, syntax of the JavaScript, node tests."""

import importlib.util
import json
import pathlib
import shutil
import subprocess

import pytest

from wolfsymb.script import BUILTINS, SPECIAL

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXT = ROOT / "tools" / "vscode-ws"
OPERATORS = {"+", "-", "*", "/", "^", "neg", "list", "set"}


def nodepath():
    found = shutil.which("node")
    if found:
        return found
    fallback = pathlib.Path("/Users/k0959535/.local/node/bin/node")
    return str(fallback) if fallback.exists() else None


def generator():
    spec = importlib.util.spec_from_file_location("make_vscode_grammar", ROOT / "tools" / "make_vscode_grammar.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_builtins_data_is_current_and_complete():
    data = json.loads((EXT / "data" / "builtins.json").read_text())
    assert data == generator().builtins(), "run python tools/make_vscode_grammar.py"
    names = {b["name"] for b in data["builtins"]}
    assert names == (set(BUILTINS) | set(SPECIAL)) - OPERATORS
    assert OPERATORS.isdisjoint(names)
    known = {b["name"]: b for b in data["builtins"]}
    assert known["integrate"]["usage"] and known["integrate"]["page"] == "integrate.md"
    for b in data["builtins"]:
        if b["page"]:
            assert (ROOT / "docs_external" / "reference" / b["page"]).exists(), b["name"]


def test_manifest_declares_the_extension():
    pkg = json.loads((EXT / "package.json").read_text())
    assert pkg["main"] == "./extension.js"
    assert "onLanguage:wolfsymb" in pkg["activationEvents"]
    assert pkg["contributes"]["commands"][0]["command"] == "wolfsymb.run"
    props = pkg["contributes"]["configuration"]["properties"]
    assert props["wolfsymb.pythonPath"]["default"] == "python3"
    assert props["wolfsymb.checkOnType"]["default"] is True


@pytest.mark.parametrize("name", ["extension.js", "lib.js"])
def test_javascript_parses(name):
    node = nodepath()
    if node is None:
        pytest.skip("node not found")
    subprocess.run([node, "--check", str(EXT / name)], check=True, capture_output=True)


def test_node_tests_pass():
    node = nodepath()
    if node is None:
        pytest.skip("node not found")
    done = subprocess.run([node, "--test", str(EXT / "test" / "lib.test.js")], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
