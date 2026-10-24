"""Reading Mathematica notebooks (.nb) without Mathematica: the cells as text.

A notebook is a Notebook[{Cell[...], ...}] expression; input cells hold their code as boxes
(BoxData[RowBox[{"f", "[", "x_", "]", ":=", ...}]]). The boxes are decoded back into InputForm
source text with its line breaks, so wolfsymb.mathematica can read the statements of a cell one by
one. Text cells (Title, Section, Text, ...) are returned as text. Nothing in the notebook is
evaluated.
"""

from __future__ import annotations

import re

__all__ = ["notebook_cells"]

_TEXT_STYLES = {"Title", "Subtitle", "Chapter", "Section", "Subsection", "Subsubsection", "Text", "Item",
                "ItemNumbered", "Subitem"}
_CODE_STYLES = {"Input", "Code"}


def _matching(text: str, start: int) -> int:
    """Index of the bracket closing the one at text[start] ('[' or '{'), skipping strings."""
    depth, k, n, in_str = 0, start, len(text), False
    while k < n:
        c = text[k]
        if in_str:
            if c == "\\":
                k += 2
                continue
            if c == '"':
                in_str = False
        elif c == '"':
            in_str = True
        elif c in "[{(":
            depth += 1
        elif c in "]})":
            depth -= 1
            if depth == 0:
                return k
        k += 1
    raise ValueError("unbalanced brackets in the notebook")


def _split_args(s: str):
    args, depth, cur, k, in_str = [], 0, [], 0, False
    while k < len(s):
        c = s[k]
        if in_str:
            cur.append(c)
            if c == "\\" and k + 1 < len(s):
                cur.append(s[k + 1])
                k += 2
                continue
            if c == '"':
                in_str = False
        else:
            if c == '"':
                in_str = True
            elif c in "[{(":
                depth += 1
            elif c in "]})":
                depth -= 1
            elif c == "," and depth == 0:
                args.append("".join(cur).strip())
                cur = []
                k += 1
                continue
            cur.append(c)
        k += 1
    if cur or args:
        args.append("".join(cur).strip())
    return args


def _cells(text: str):
    """(style, content) of every innermost Cell[content, "Style", ...] (cell groups are entered)."""
    out, i = [], 0
    while True:
        j = text.find("Cell[", i)
        if j < 0:
            return out
        if j > 0 and (text[j - 1].isalnum() or text[j - 1] in "$`"):
            i = j + 5          # e.g. TextCell[ or ExpressionCell[
            continue
        k = _matching(text, j + 4)
        args = _split_args(text[j + 5:k])
        if args and args[0].startswith("CellGroupData["):
            i = j + 5          # enter the group
            continue
        style = args[1].strip('"') if len(args) > 1 and args[1].startswith('"') else ""
        out.append((style, args[0] if args else ""))
        i = k + 1


# named characters that are operators in InputForm
_OPERATOR_CHARS = {
    "Rule": " -> ", "RuleDelayed": " :> ", "Equal": " == ", "LongEqual": " == ", "NotEqual": " != ",
    "LessEqual": " <= ", "GreaterEqual": " >= ", "And": " && ", "Or": " || ", "Not": "!", "Times": "*",
    "Cross": " ** ", "CenterDot": ".", "Function": " & ", "Element": " \\[Element] ", "Minus": "-",
    "Divide": "/", "InvisibleTimes": " ", "InvisibleSpace": "", "InvisibleComma": ",",
    "InvisibleApplication": "@", "LeftAssociation": "<|", "RightAssociation": "|>", "SameQ": " === ",
    "Implies": " => ", "TwoWayRule": " <-> ", "DirectedEdge": " -> ", "UndirectedEdge": " <-> ",
    "Transpose": "", "ConjugateTranspose": "", "Prime": "'", "DoublePrime": "''", "Degree": " Degree ",
    "LeftDoubleBracket": "[[", "RightDoubleBracket": "]]", "VeryThinSpace": " ", "ThinSpace": " ",
    "NonBreakingSpace": " ", "SpaceIndicator": " ", "Null": "", "NoBreak": "", "AlignmentMarker": "",
    "InvisiblePrefixScriptBase": "", "InvisiblePostfixScriptBase": "", "AutoSpace": " ",
}


def _named_chars(s: str) -> str:
    return re.sub(r"\\\[([A-Za-z]+)\]", lambda m: _OPERATOR_CHARS.get(m.group(1), m.group(0)), s)


def _string(token: str) -> str:
    s = token[1:-1]
    s = s.replace('\\"', '"').replace("\\n", "\n").replace("\\t", " ")
    s = s.replace("\\[IndentingNewLine]", "\n").replace("\\[NewLine]", "\n")
    s = re.sub(r"\\\.([0-9a-fA-F]{2})|\\:([0-9a-fA-F]{4})", lambda m: chr(int(m.group(1) or m.group(2), 16)), s)
    s = s.replace("\\\\", "\\")
    s = s.replace("\\<", "").replace("\\>", "")      # string continuation marks
    return _named_chars(s)


def _decode(b: str) -> str:
    """Boxes as source text."""
    b = b.strip()
    if b.startswith('"'):
        return _string(b)
    if b.startswith("{"):
        return _join(_decode(x) for x in _split_args(b[1:-1]))
    m = re.match(r"^([A-Za-z]+)\[", b)
    if not m:
        return b
    head = m.group(1)
    args = _split_args(b[m.end():_matching(b, m.end() - 1)])
    opts = [a for a in args[1:] if "->" in a or ":>" in a]
    args = [args[0]] + [a for a in args[1:] if a not in opts]
    if head in ("BoxData", "RowBox", "TagBox", "StyleBox", "FormBox", "InterpretationBox", "ButtonBox",
                "AdjustmentBox", "FrameBox", "TooltipBox", "PaneBox", "ItemBox"):
        return _decode(args[0])
    if head == "FractionBox":
        return f"(({_decode(args[0])})/({_decode(args[1])}))"
    if head == "SuperscriptBox":
        if re.match(r"TagBox\[.*,\s*Derivative\s*\]$", args[1].strip(), re.S):
            orders = _decode(args[1]).strip().strip("()")
            return f"Derivative[{orders}][{_decode(args[0])}]"      # f^(1,0)
        sup = _decode(args[1]).strip()
        if sup and set(sup) <= {"'", "′"}:
            return _decode(args[0]) + "'" * len(sup)
        if sup in ("\\[Dagger]", "†", "*"):
            return f"SuperDagger[{_decode(args[0])}]"
        return f"({_decode(args[0])})^({sup})"
    if head == "SubscriptBox":
        sub = _decode(args[1]).strip()
        if sub.startswith("[[") and sub.endswith("]]"):
            return f"({_decode(args[0])}){sub}"       # a part index shown as a subscript
        return f"Subscript[{_decode(args[0])}, {sub}]"
    if head == "SubsuperscriptBox":
        return f"(Subscript[{_decode(args[0])}, {_decode(args[1])}])^({_decode(args[2])})"
    if head == "SqrtBox":
        return f"Sqrt[{_decode(args[0])}]"
    if head == "RadicalBox":
        return f"(({_decode(args[0])})^(1/({_decode(args[1])})))"
    if head in ("OverscriptBox", "UnderscriptBox", "UnderoverscriptBox"):
        return _decode(args[0])
    if head == "GridBox":
        rows = _split_args(args[0][1:-1])
        return "{" + ", ".join("{" + ", ".join(_decode(c) for c in _split_args(r[1:-1])) + "}" for r in rows) + "}"
    if head == "TextData":
        return _decode(args[0])
    if head == "Cell":
        return _decode(args[0])
    return ""      # graphics and other boxes carry no code


def _join(parts):
    """Concatenates box tokens; adjacent identifiers or numbers get a space (juxtaposition)."""
    out = ""
    for p in parts:
        if out and p and (out[-1].isalnum() or out[-1] in "_$") and (p[0].isalnum() or p[0] in "$"):
            out += " "
        out += p
    return out


def notebook_cells(path: str):
    """[(kind, text)] with kind "code" (an input cell's source) or the text style of a text cell."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    start = text.find("Notebook[")
    body = text[start:] if start >= 0 else text
    out = []
    for style, content in _cells(body):
        if style in _CODE_STYLES:
            src = _decode(content)
            if src.strip():
                out.append(("code", src))
        elif style in _TEXT_STYLES:
            words = " ".join(_decode(content).split())
            if words:
                out.append((style, words))
    return out
