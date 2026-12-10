"""A reader for Mathematica InputForm programs (not only expressions): assignments, patterns,
rules, pure functions, parts and compound statements. It produces trees with Mathematica's
FullForm heads (Plus, Times, Set, SetDelayed, Pattern, Blank, Rule, ReplaceAll, Part, Function,
Slot, ...) as FacetIR-shaped dicts: {"atom": kind, "value": text} or {"head": name, "args": [...]};
a compound head such as f[a][b] or f'[x] is {"head": "Call", "args": [head, args...]}.

Nothing is evaluated. wolfsymb.convert uses the trees to translate notebooks into scripts.
"""

from __future__ import annotations

import re

__all__ = ["parse_program", "MathematicaSyntaxError"]


class MathematicaSyntaxError(ValueError):
    pass


def sym(name):
    return {"atom": "sym", "value": name}


def call(head, *args):
    return {"head": head, "args": list(args)}


INT = lambda v: {"atom": "int", "value": str(v)}  # noqa: E731

# ---------------------------------------------------------------- tokens

_OPS = sorted([
    "//.", "/;", "/.", "//", "/@", "@@@", "@@", "@*", "/*", "===", "=!=", "==", "!=", "<=", ">=", "->", ":>",
    ":=", "^:=", "^=", "+=", "-=", "*=", "/=", "++", "--", "&&", "||", "<>", "~~", "**", "...", "..", "=.", ";;",
    "[[", "::", ">>", "<<", "<|", "|>",
    "+", "-", "*", "/", "^", "=", "<", ">", "!", "&", "@", "~", "?", ";", ",", "(", ")", "[", "]", "{", "}",
    "'", ".", "|", ":",
], key=len, reverse=True)

_NAMED = {"Infinity": "Infinity", "Pi": "Pi", "ImaginaryI": "I", "ExponentialE": "E", "Degree": "Degree"}
_LETTER = r"A-Za-z$À-ɏͰ-Ͽ℀-⅏\U0001d400-\U0001d7ff"
_NAME = re.compile(rf"[{_LETTER}][{_LETTER}0-9`\u00b2\u00b3\u00b9\u2070-\u209f]*")
_BLANK = re.compile(rf"([{_LETTER}][{_LETTER}0-9`]*)?(_{{1,3}})(\.)?([{_LETTER}][{_LETTER}0-9`]*)?")
_NUM = re.compile(r"\d+\^\^[0-9a-zA-Z.]+|(?:\d+\.?\d*|\.\d+)(?:`[\d.]*)?(?:\*\^-?\d+)?")


def _greek_escape(name):
    """\\[Alpha] -> the Greek letter, \\[CapitalOmega] -> Ω; other named characters keep their name."""
    import unicodedata
    capital = name.startswith("Capital")
    base = name[7:] if capital else name
    for prefix in ("", "Curly", "Final"):
        if base.startswith(prefix) and prefix:
            base = base[len(prefix):]
    try:
        return unicodedata.lookup(f"GREEK {'CAPITAL' if capital else 'SMALL'} LETTER {base.upper()}")
    except KeyError:
        return name


def _letter_escape(m):
    """\\[CapitalGamma] -> Γ, \\[ScriptCapitalA] -> 𝒜: letter-like named characters become the
    characters, so that \\[CapitalGamma]new reads as the one name Γnew, as in Mathematica."""
    import unicodedata
    name = m.group(1)
    if name in _NAMED:
        return m.group(0)
    if name in ("NoBreak", "InvisibleSpace", "AlignmentMarker", "InvisiblePrefixScriptBase",
                "InvisiblePostfixScriptBase"):
        return ""
    g = _greek_escape(name)
    if g != name:
        return g
    mm = re.match(r"(Script|DoubleStruck|Gothic)(Capital)?([A-Za-z])$", name)
    if mm:
        style = {"Script": "SCRIPT", "DoubleStruck": "DOUBLE-STRUCK", "Gothic": "FRAKTUR"}[mm.group(1)]
        case = "CAPITAL" if mm.group(2) else "SMALL"
        for full in (f"MATHEMATICAL {style} {case} {mm.group(3).upper()}", f"{style} {case} {mm.group(3).upper()}",
                     f"BLACK-LETTER {case} {mm.group(3).upper()}"):
            try:
                return unicodedata.lookup(full)
            except KeyError:
                pass
    return m.group(0)


def _tokens(text: str):
    """[(kind, text, space_before)]; kinds: num, str, name, blank, slot, op, end."""
    text = re.sub(r"\\\[([A-Za-z]+)\]", _letter_escape, text)
    text = re.sub(r"\\[ \t]*\n[ \t]*|\\[ \t]+", "", text)     # \ + line break: a continued line
    out, i, n = [], 0, len(text)
    while True:
        space = False
        while i < n:
            if text[i].isspace():
                space = "nl" if text[i] == "\n" else (space or True)
                i += 1
            elif text.startswith("(*", i):
                depth, i = 1, i + 2
                while i < n and depth:
                    if text.startswith("(*", i):
                        depth, i = depth + 1, i + 2
                    elif text.startswith("*)", i):
                        depth, i = depth - 1, i + 2
                    else:
                        i += 1
                space = True
            else:
                break
        if i >= n:
            out.append(("end", "", space))
            return out
        c = text[i]
        if c == '"':
            j, buf = i + 1, []
            while j < n and text[j] != '"':
                if text[j] == "\\" and j + 1 < n:
                    buf.append({"n": "\n", "t": "\t", '"': '"', "\\": "\\"}.get(text[j + 1], text[j + 1]))
                    j += 2
                else:
                    buf.append(text[j])
                    j += 1
            out.append(("str", "".join(buf), space))
            i = j + 1
            continue
        if c in "0123456789" or (c == "." and i + 1 < n and text[i + 1] in "0123456789"):
            m = _NUM.match(text, i)
            out.append(("num", m.group(0), space))
            i = m.end()
            continue
        if text.startswith("\\[", i):
            j = text.index("]", i)
            name = text[i + 2:j]
            out.append(("name", _NAMED.get(name, _greek_escape(name)), space))
            i = j + 1
            continue
        if c == "%":
            m = re.compile(r"%+\d*").match(text, i)
            out.append(("out", m.group(0), space))
            i = m.end()
            continue
        if c == "\u221e":
            out.append(("name", "Infinity", space))
            i += 1
            continue
        if c == "#":
            m = re.compile(r"##?\d*").match(text, i)
            out.append(("slot", m.group(0), space))
            i = m.end()
            continue
        m = _BLANK.match(text, i)
        if m and m.group(2):
            out.append(("blank", m.group(0), space))
            i = m.end()
            continue
        m = _NAME.match(text, i)
        if m:
            out.append(("name", m.group(0), space))
            i = m.end()
            continue
        for op in _OPS:
            if text.startswith(op, i):
                out.append(("op", op, space))
                i += len(op)
                break
        else:
            raise MathematicaSyntaxError(f"unexpected character {c!r} at offset {i}")


# ---------------------------------------------------------------- parser

# binary operators: token -> (precedence, right-associative, head)
_BIN = {
    ";": (10, False, "CompoundExpression"),
    "=": (40, True, "Set"), ":=": (40, True, "SetDelayed"), "^=": (40, True, "UpSet"),
    "^:=": (40, True, "UpSetDelayed"),
    "//": (70, False, "Postfix"),
    "+=": (100, True, "AddTo"), "-=": (100, True, "SubtractFrom"), "*=": (100, True, "TimesBy"),
    "/=": (100, True, "DivideBy"),
    "/.": (110, False, "ReplaceAll"), "//.": (110, False, "ReplaceRepeated"),
    "->": (120, True, "Rule"), ":>": (120, True, "RuleDelayed"),
    "/;": (130, False, "Condition"),
    "|": (160, False, "Alternatives"),
    "||": (215, False, "Or"), "&&": (216, False, "And"),
    "==": (290, False, "Equal"), "!=": (290, False, "Unequal"), "<": (290, False, "Less"),
    ">": (290, False, "Greater"), "<=": (290, False, "LessEqual"), ">=": (290, False, "GreaterEqual"),
    "===": (290, False, "SameQ"), "=!=": (290, False, "UnsameQ"),
    ";;": (305, False, "Span"),
    "+": (310, False, "Plus"), "-": (310, False, "Subtract"),
    "*": (400, False, "Times"), "/": (470, False, "Divide"),
    ".": (490, False, "Dot"), "**": (490, False, "NonCommutativeMultiply"),
    "^": (590, True, "Power"),
    "<>": (600, False, "StringJoin"), "~~": (600, False, "StringExpression"),
    "@@": (620, True, "Apply"), "@@@": (620, True, "MapApply"), "/@": (620, True, "Map"),
    "@*": (625, False, "Composition"), "/*": (625, False, "RightComposition"),
    "@": (640, True, "Prefix"),
    "?": (680, False, "PatternTest"),
}
_FLAT = {"Plus", "Times", "And", "Or", "Alternatives", "Dot", "StringJoin"}
_NEG = 480          # unary minus
_FUNCTION = 90      # postfix &


class _Parser:
    def __init__(self, text):
        self.toks = _tokens(text)
        self.i = 0
        self.depth = 0      # brackets open: a newline ends a statement only at depth 0

    def peek(self):
        return self.toks[self.i]

    def next(self):
        t = self.toks[self.i]
        self.i += 1
        return t

    def at(self, kind, text=None):
        t = self.toks[self.i]
        return t[0] == kind and (text is None or t[1] == text)

    def expect(self, text):
        t = self.next()
        if t[1] != text:
            raise MathematicaSyntaxError(f"expected {text!r}, got {t[1]!r}")

    @staticmethod
    def starts_operand(t):
        return t[0] in ("num", "str", "name", "blank", "slot", "out") or (t[0] == "op" and t[1] in ("(", "{"))

    def _span_end(self, k):
        """The token k ahead ends a span operand (a;; or ;; with nothing after)."""
        t = self.toks[self.i + k]
        return t[0] == "end" or (t[0] == "op" and t[1] in (")", "]", ",", "}", "|>", ";", ";;")) or \
            (t[2] == "nl" and self.depth == 0)

    def closing(self):
        return self.at("end") or (self.at("op") and self.peek()[1] in (")", "]", ",", "}", "|>"))

    def expr(self, min_prec=0):
        left = self.prefix()
        while True:
            t = self.peek()
            if t[2] == "nl" and self.depth == 0:
                break       # a newline after a complete expression ends the statement
            if t[0] == "op" and t[1] == ";;" and 305 >= min_prec and self._span_end(1):
                self.next()
                left = call("Span", left, sym("All"))
                continue
            if t[0] == "op" and t[1] in _BIN:
                prec, right_assoc, head = _BIN[t[1]]
                if prec < min_prec:
                    break
                self.next()
                if head == "CompoundExpression":
                    args = left["args"] if left.get("head") == "CompoundExpression" else [left]
                    args = args + [sym("Null") if self.closing() or self.at("op", ";") else self.expr(prec + 1)]
                    left = call("CompoundExpression", *args)
                    continue
                right = self.expr(prec if right_assoc else prec + 1)
                left = self.binary(head, left, right)
                continue
            if t[0] == "op" and t[1] == "=." and 40 >= min_prec:
                self.next()
                left = call("Unset", left)
                continue
            if t[0] == "op" and t[1] in ("..", "...") and 170 >= min_prec:
                self.next()
                left = call("Repeated" if t[1] == ".." else "RepeatedNull", left)
                continue
            if t[0] == "op" and t[1] == "&":
                if _FUNCTION < min_prec:
                    break
                self.next()
                left = call("Function", left)
                continue
            if t[0] == "op" and t[1] == "!" and not t[2] and 610 >= min_prec:
                nxt = self.toks[self.i + 1]
                if not self.starts_operand(nxt) or nxt[2]:
                    self.next()
                    left = call("Factorial", left)
                    continue
            if t[0] == "op" and t[1] in ("++", "--") and 660 >= min_prec:
                self.next()
                left = call("Increment" if t[1] == "++" else "Decrement", left)
                continue
            if self.starts_operand(t) and 400 >= min_prec:
                left = self.binary("Times", left, self.expr(401))   # juxtaposition
                continue
            break
        return left

    @staticmethod
    def binary(head, left, right):
        if head == "Subtract":
            return _flat("Plus", left, _negate(right))
        if head == "Divide":
            return call("Divide", left, right)
        if head == "Postfix":
            return _apply(right, [left])
        if head == "Prefix":
            return _apply(left, [right])
        if head in _FLAT:
            return _flat(head, left, right)
        return call(head, left, right)

    def prefix(self):
        t = self.peek()
        if t[0] == "op" and t[1] == "-":
            self.next()
            return _negate(self.expr(_NEG + 1))
        if t[0] == "op" and t[1] == "+":
            self.next()
            return self.expr(_NEG + 1)
        if t[0] == "op" and t[1] == "!":
            self.next()
            return call("Not", self.expr(231))
        if t[0] == "op" and t[1] == "<<":
            self.next()       # <<package` or <<"file": Get
            name = self.next()
            if name[0] not in ("name", "str"):
                raise MathematicaSyntaxError("expected a package name after <<")
            return call("Get", {"atom": "str", "value": name[1]})
        if t[0] == "op" and t[1] == ";;":
            self.next()       # ;;b and ;; (from the start)
            if self._span_end(0):
                return call("Span", INT(1), sym("All"))
            return call("Span", INT(1), self.expr(306))
        if t[0] == "op" and t[1] in ("++", "--"):
            self.next()
            return call("PreIncrement" if t[1] == "++" else "PreDecrement", self.expr(660))
        return self.postfix(self.primary())

    def primary(self):
        kind, text, _ = self.next()
        if kind == "num":
            return _number(text)
        if kind == "str":
            return {"atom": "str", "value": text}
        if kind == "slot":
            if text.startswith("##"):
                return call("SlotSequence", INT(text[2:] or "1"))
            return call("Slot", INT(text[1:] or "1"))
        if kind == "blank":
            pat = _blank(text)
            if self.at("op", ":") and self.peek()[2] != "nl":
                self.next()       # x_:default and x_ : default
                pat = call("Optional", pat, self.expr(141))
            return pat
        if kind == "out":
            return call("Out", INT(-len(text)) if text.strip("%") == "" else INT(text.strip("%")))
        if kind == "name":
            return sym(text)  # context is needed to distinguish System heads from user symbols
        if kind == "op" and text == "(":
            self.depth += 1
            e = self.expr(0)
            self.expect(")")
            self.depth -= 1
            return e
        if kind == "op" and text == "{":
            return call("List", *self.args("}"))
        if kind == "op" and text == "<|":
            return call("Association", *self.args("|>"))
        raise MathematicaSyntaxError(f"unexpected {text!r}")

    def args(self, close):
        out = []
        self.depth += 1
        try:
            if self.at("op", close):
                self.next()
                return out
            while True:
                out.append(sym("Null") if self.at("op", ",") or self.at("op", close) else self.expr(0))
                if self.at("op", ","):
                    self.next()
                    continue
                self.expect(close)
                return out
        finally:
            self.depth -= 1

    def postfix(self, e):
        while True:
            t = self.peek()
            if t[0] == "op" and t[1] == "[[":
                self.next()
                self.depth += 1
                idx = [self.expr(0)]
                while self.at("op", ","):
                    self.next()
                    idx.append(self.expr(0))
                self.expect("]")
                self.expect("]")
                self.depth -= 1
                e = call("Part", e, *idx)
            elif t[0] == "op" and t[1] == "[":
                self.next()
                e = _apply(e, self.args("]"))
            elif t[0] == "op" and t[1] == "'" and not t[2]:
                k = 0
                while self.at("op", "'"):
                    self.next()
                    k += 1
                e = _apply(call("Derivative", INT(k)), [e])
            elif t[0] == "op" and t[1] == "::":
                self.next()
                e = call("MessageName", e, {"atom": "str", "value": self.next()[1]})
            else:
                return e


def _apply(head, args):
    if head.get("atom") == "sym":
        return {"head": head["value"], "args": list(args)}
    return {"head": "Call", "args": [head] + list(args)}


def _negate(e):
    if e.get("atom") in ("int", "real", "rat") and not e["value"].startswith("-"):
        return {"atom": e["atom"], "value": "-" + e["value"]}
    if e.get("atom") in ("int", "real", "rat"):
        return {"atom": e["atom"], "value": e["value"][1:]}
    return call("Times", INT(-1), e)


def _flat(head, a, b):
    return {"head": head, "args": (a["args"] if a.get("head") == head else [a]) +
            (b["args"] if b.get("head") == head else [b])}


def _number(text):
    if "^^" in text:
        base, digits = text.split("^^")
        return INT(int(digits, int(base)))
    mant, _, exp = text.partition("*^")
    mant = mant.split("`")[0]
    exp = int(exp) if exp else 0
    if "." in mant or "`" in text:
        return {"atom": "real", "value": mant + (f"e{exp}" if exp else "")}
    if exp >= 0:
        return INT(int(mant) * 10 ** exp)
    return {"atom": "rat", "value": f"{int(mant)}/{10 ** -exp}"}


def _blank(text):
    name, unders, dot, typ = _BLANK.match(text).groups()
    blank = call({1: "Blank", 2: "BlankSequence", 3: "BlankNullSequence"}[len(unders)], *([sym(typ)] if typ else []))
    pat = call("Pattern", sym(name), blank) if name else blank
    return call("Optional", pat) if dot else pat


def parse_program(text: str):
    """The statements of an InputForm program: a top-level CompoundExpression is split, and a
    statement followed by ';' is wrapped in {"head": "Silent", ...}."""
    p = _Parser(text)
    out = []
    while not p.at("end"):
        e = p.expr(0)
        if e.get("head") == "Span" and e["args"][1] == sym("All"):
            e = call("Silent", e["args"][0])      # a statement ending in ;; (a doubled ;)
        elif e.get("head") in ("Set", "SetDelayed") and e["args"][1].get("head") == "Span" \
                and e["args"][1]["args"][1] == sym("All"):
            e = call("Silent", call(e["head"], e["args"][0], e["args"][1]["args"][0]))
        if e.get("head") == "CompoundExpression":
            args = e["args"]
            for k, a in enumerate(args):
                if a != sym("Null"):
                    out.append(call("Silent", a) if k + 1 < len(args) else a)
        elif e != sym("Null"):
            out.append(e)
        if p.at("op", ","):
            p.next()    # several inputs of one cell, separated by commas in the extraction
        elif p.peek()[2] == "nl":
            pass        # a newline separates statements
        elif not p.at("end"):
            raise MathematicaSyntaxError(f"unexpected {p.peek()[1]!r}")
    return out
