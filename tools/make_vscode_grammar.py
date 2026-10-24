"""Writes the VS Code extension for WolfSymb scripts (.ws): a TextMate grammar whose built-in names come
from the interpreter itself, the language configuration and the package manifest.

    python tools/make_vscode_grammar.py            # writes tools/vscode-ws/

Install for development with `code --install-extension` on a packaged .vsix (`npx vsce package` in
tools/vscode-ws), or copy the folder to ~/.vscode/extensions/wolfsymb-ws.
"""

import json
import pathlib
import re

from wolfsymb.script import BUILTINS, CONSTANTS, SPECIAL

OUT = pathlib.Path(__file__).resolve().parent / "vscode-ws"
KEYWORDS = ["check", "block", "local", "dynamicBlock", "if", "while", "do", "table", "sum", "product", "class",
            "fields", "require", "alias", "uses", "isolated", "module", "import", "export", "with", "assume",
            "assuming", "show", "print", "series", "lim", "integrate", "diff"]


def words(names):
    return sorted({n for n in names if re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", n)}, key=lambda s: (-len(s), s))


def grammar():
    builtins = [n for n in words(set(BUILTINS) | set(SPECIAL)) if n not in KEYWORDS]
    return {
        "$schema": "https://raw.githubusercontent.com/martinring/tmlanguage/master/tmlanguage.json",
        "name": "WolfSymb script",
        "scopeName": "source.wolfsymb",
        "patterns": [
            {"include": "#comments"}, {"include": "#strings"}, {"include": "#numbers"},
            {"include": "#definitions"}, {"include": "#keywords"}, {"include": "#builtins"},
            {"include": "#constants"}, {"include": "#patterns"}, {"include": "#operators"},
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
                          "match": "\\b(" + "|".join(words(set(CONSTANTS) | {"true", "false"})) + ")\\b|[πℯ∞ⅈ]"},
            "patterns": {"name": "variable.parameter.wolfsymb", "match": "\\?[\\p{L}][\\p{L}\\p{N}]*(\\.\\.\\.\\??)?"},
            "operators": {"name": "keyword.operator.wolfsymb",
                          "match": ":=|::|\\|->|->|/\\.|//|&&|\\|\\||<=|>=|!=|==|@|[+\\-*/^=<>!]|[→↦≤≥≠]"},
        },
    }


def main():
    (OUT / "syntaxes").mkdir(parents=True, exist_ok=True)
    (OUT / "syntaxes" / "wolfsymb.tmLanguage.json").write_text(json.dumps(grammar(), indent=1, ensure_ascii=False) + "\n")
    (OUT / "language-configuration.json").write_text(json.dumps({
        "comments": {"lineComment": "#", "blockComment": ["#|", "|#"]},
        "brackets": [["(", ")"], ["[", "]"], ["{", "}"]],
        "autoClosingPairs": [{"open": "(", "close": ")"}, {"open": "[", "close": "]"}, {"open": "{", "close": "}"},
                             {"open": "\"", "close": "\"", "notIn": ["string"]}],
        "surroundingPairs": [["(", ")"], ["[", "]"], ["{", "}"], ["\"", "\""]],
    }, indent=1) + "\n")
    (OUT / "package.json").write_text(json.dumps({
        "name": "wolfsymb-ws", "displayName": "WolfSymb scripts", "version": "0.1.0", "publisher": "wolfsymb",
        "description": "Syntax highlighting for WolfSymb scripts (.ws, FacetIR Surface syntax)",
        "engines": {"vscode": "^1.80.0"}, "categories": ["Programming Languages"],
        "contributes": {
            "languages": [{"id": "wolfsymb", "aliases": ["WolfSymb script", "wolfsymb"], "extensions": [".ws"],
                           "configuration": "./language-configuration.json"}],
            "grammars": [{"language": "wolfsymb", "scopeName": "source.wolfsymb", "path": "./syntaxes/wolfsymb.tmLanguage.json"}],
        },
    }, indent=1) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
