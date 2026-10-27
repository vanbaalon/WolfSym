"""Writes the VS Code extension for WolfSymb scripts (.ws): a TextMate grammar whose built-in names come
from the interpreter itself, the language configuration and the package manifest.

    python tools/make_vscode_grammar.py            # writes tools/vscode-ws/ (grammar, data/builtins.json)

Install for development with `code --install-extension` on a packaged .vsix (`npx vsce package` in
tools/vscode-ws), or copy the folder to ~/.vscode/extensions/wolfsymb-ws.
"""

import json
import pathlib
import re

from wolfsymb import reference
from wolfsymb.script import BUILTINS, CONSTANTS, SPECIAL, check_text

OUT = pathlib.Path(__file__).resolve().parent / "vscode-ws"
KEYWORDS = ["check", "block", "local", "dynamicBlock", "if", "while", "do", "table", "sum", "product", "class",
            "fields", "require", "alias", "uses", "isolated", "module", "import", "export", "with", "assume",
            "assuming", "show", "print", "series", "lim", "integrate", "diff"]


OPERATORS = {"+", "-", "*", "/", "^", "neg", "list", "set"}      # no hover or completion cards


def vocabulary():
    """Script builtins and special forms that get a hover and completion card."""
    return sorted((set(BUILTINS) | set(SPECIAL)) - OPERATORS, key=lambda s: (s.lower(), s))


def pagenames():
    """Reference page file names by function name (as tools/build_reference.py assigns them)."""
    names = list(reference.help_index()["functions"])
    lower = {}
    for n in names:
        lower.setdefault(n.lower(), []).append(n)
    pages = {n: (n + "-class" if len(g) > 1 and n != n.lower() else n) for g in lower.values() for n in g}
    docs = pathlib.Path(__file__).resolve().parent.parent / "docs_external" / "reference"
    for n, f in pages.items():                      # names the page builder escapes (`not` -> `not_`)
        if not (docs / (f + ".md")).exists() and (docs / (f + "_.md")).exists():
            pages[n] = f + "_"
    return pages


def firstexample(record):
    """The first example that is a valid script statement (reference examples are mostly Python)."""
    for group in (record.get("examples") or {}).values():
        for ex in group:
            code = (ex.get("code") or "").strip()
            if code and "**" not in code and not any(d["severity"] == "error" for d in check_text(code)):
                return code
    return ""


def builtins():
    """data/builtins.json: name, summary, usage forms, first example and reference page per builtin."""
    pages = pagenames()
    out = []
    for name in vocabulary():
        r = reference.help_record(name)
        item = {"name": name, "summary": "", "usage": [], "example": "", "page": ""}
        if r:
            item.update(summary=r.get("summary", ""), usage=[list(u) for u in r.get("usage", [])],
                        example=firstexample(r), page=pages.get(r["name"], r["name"]) + ".md")
        out.append(item)
    return {"schema": "wolfsymb-vscode-builtins/1", "builtins": out}


def words(names):
    return sorted({n for n in names if re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", n)}, key=lambda s: (-len(s), s))


# Unicode identifier letters (cpp/core/utf8.hpp): Latin-1/Extended, Greek, Cyrillic, letterlike symbols, math alphabets.
# pi is the constant, so it is excluded from the letter class; marks and subscripts continue an identifier.
UNI_LETTER = ("\\x{00C0}-\\x{00D6}\\x{00D8}-\\x{00F6}\\x{00F8}-\\x{024F}\\x{1E00}-\\x{1EFF}\\x{0386}-\\x{03BF}"
              "\\x{03C1}-\\x{03FF}\\x{0400}-\\x{04FF}\\x{2107}\\x{2113}\\x{2118}\\x{2128}\\x{212C}-\\x{212D}"
              "\\x{2130}-\\x{2131}\\x{2133}-\\x{2134}\\x{210A}-\\x{2112}\\x{2135}-\\x{2138}\\x{1D400}-\\x{1D7CB}")
UNI_CONT = "\\x{0300}-\\x{036F}\\x{20D0}-\\x{20F0}\\x{2080}-\\x{2089}\\x{2090}-\\x{209C}\\x{1D62}-\\x{1D6A}"
UNI_IDENT = f"[A-Za-z]*[{UNI_LETTER}][A-Za-z0-9{UNI_LETTER}{UNI_CONT}]*"


def grammar():
    builtins = [n for n in words(set(BUILTINS) | set(SPECIAL)) if n not in KEYWORDS]
    return {
        "$schema": "https://raw.githubusercontent.com/martinring/tmlanguage/master/tmlanguage.json",
        "name": "WolfSymb script",
        "scopeName": "source.wolfsymb",
        "patterns": [
            {"include": "#comments"}, {"include": "#strings"}, {"include": "#numbers"},
            {"include": "#definitions"}, {"include": "#keywords"}, {"include": "#builtins"},
            {"include": "#constants"}, {"include": "#patterns"}, {"include": "#unicodeNumbers"},
            {"include": "#unicodeDomains"}, {"include": "#unicodeCalculus"}, {"include": "#unicodeRoots"},
            {"include": "#operators"}, {"include": "#unicodeIdentifiers"},
        ],
        "repository": {
            "comments": {"patterns": [
                {"name": "comment.block.wolfsymb", "begin": "#\\|", "end": "\\|#"},
                {"name": "comment.line.number-sign.wolfsymb", "match": "#.*$"}]},
            "strings": {"name": "string.quoted.double.wolfsymb", "begin": "\"", "end": "\"",
                        "patterns": [{"name": "constant.character.escape.wolfsymb", "match": "\\\\."}]},
            "numbers": {"name": "constant.numeric.wolfsymb", "match": "\\b\\d+(/\\d+)?\\b"},
            "definitions": {"match": "^\\s*([\\p{L}][\\p{L}\\p{N}]*)(?=\\s*\\(.*\\)\\s*:=)",
                            "captures": {"1": {"name": "entity.name.function.wolfsymb"}}},
            "keywords": {"name": "keyword.control.wolfsymb", "match": "\\b(" + "|".join(sorted(KEYWORDS, key=len, reverse=True)) + ")\\b"},
            "builtins": {"name": "support.function.wolfsymb", "match": "\\b(" + "|".join(builtins) + ")(?=\\s*[\\(\\[])"},
            "constants": {"name": "constant.language.wolfsymb",
                          "match": "\\b(" + "|".join(words(set(CONSTANTS) | {"true", "false"})) + ")\\b|[πℯ∞ⅈħℏ]"},
            "patterns": {"name": "variable.parameter.wolfsymb", "match": "\\?[\\p{L}][\\p{L}\\p{N}]*(\\.\\.\\.\\??)?"},
            "operators": {"name": "keyword.operator.wolfsymb",
                          "match": ":=|::|\\|->|->|/\\.|//|&&|\\|\\||<=|>=|!=|==|@|[+\\-*/^=<>!]|[→⟶↦≤≥≠⩽⩾≔×·⋅÷−∧∨¬∈]"},
            "unicodeNumbers": {"patterns": [
                {"name": "constant.numeric.fraction.wolfsymb", "match": "[¼½¾⅐-⅞]"},
                {"name": "constant.numeric.degree.wolfsymb", "match": "°"},
                {"name": "constant.numeric.superscript.wolfsymb", "match": "[⁰¹²³⁴-⁹⁺⁻ⁿ]+"},
                {"name": "keyword.operator.prime.wolfsymb", "match": "[′″‴]"}]},
            "unicodeDomains": {"name": "support.constant.domain.wolfsymb", "match": "[ℝℂℤℚℙ]"},
            "unicodeCalculus": {"name": "keyword.operator.calculus.wolfsymb", "match": "[∂∑∏∫]"},
            "unicodeRoots": {"name": "keyword.operator.root.wolfsymb", "match": "[√∛∜]"},
            "unicodeIdentifiers": {"name": "variable.other.unicode.wolfsymb", "match": UNI_IDENT},
        },
    }


def main():
    (OUT / "syntaxes").mkdir(parents=True, exist_ok=True)
    (OUT / "syntaxes" / "wolfsymb.tmLanguage.json").write_text(json.dumps(grammar(), indent=1, ensure_ascii=False) + "\n")
    (OUT / "data").mkdir(exist_ok=True)
    (OUT / "data" / "builtins.json").write_text(json.dumps(builtins(), indent=1, ensure_ascii=False) + "\n")
    (OUT / "language-configuration.json").write_text(json.dumps({
        "comments": {"lineComment": "#", "blockComment": ["#|", "|#"]},
        "brackets": [["(", ")"], ["[", "]"], ["{", "}"]],
        "autoClosingPairs": [{"open": "(", "close": ")"}, {"open": "[", "close": "]"}, {"open": "{", "close": "}"},
                             {"open": "\"", "close": "\"", "notIn": ["string"]}],
        "surroundingPairs": [["(", ")"], ["[", "]"], ["{", "}"], ["\"", "\""]],
    }, indent=1) + "\n")
    (OUT / "package.json").write_text(json.dumps({
        "name": "wolfsymb-ws", "displayName": "WolfSymb scripts", "version": "0.1.0", "publisher": "wolfsymb",
        "description": "WolfSymb scripts (.ws): syntax highlighting, hover, completion, signature help, diagnostics, run",
        "engines": {"vscode": "^1.80.0"}, "categories": ["Programming Languages"],
        "main": "./extension.js", "activationEvents": ["onLanguage:wolfsymb"],
        "contributes": {
            "commands": [{"command": "wolfsymb.run", "title": "WolfSymb: Run script"}],
            "configuration": {"title": "WolfSymb", "properties": {
                "wolfsymb.pythonPath": {"type": "string", "default": "python3", "description":
                    "Python with the wolfsymb package; a .venv/bin/python in the workspace is preferred when this is the default."},
                "wolfsymb.checkOnType": {"type": "boolean", "default": True, "description":
                    "Check scripts while typing (debounced); otherwise on open and save only."}}},
            "languages": [{"id": "wolfsymb", "aliases": ["WolfSymb script", "wolfsymb"], "extensions": [".ws"],
                           "configuration": "./language-configuration.json"}],
            "grammars": [{"language": "wolfsymb", "scopeName": "source.wolfsymb", "path": "./syntaxes/wolfsymb.tmLanguage.json"}],
        },
    }, indent=1) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
