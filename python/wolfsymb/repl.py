"""wolfsymb repl: an interactive session for WolfSymb scripts.

Statements are read as in a .ws file: one per line, continuing while brackets are open or the line ends
with an operator or a comma. Results are printed; an error is reported and the session goes on. Names
persist for the session. Commands: :names (the names table), :help, :quit (or end of input).
History is kept in ~/.wolfsymb_history; Tab completes built-in and session names.
"""

from __future__ import annotations

import os
import sys

__all__ = ["main", "Session"]

_CONTINUE = ("+", "-", "*", "/", "^", "=", ",", ":=", "|->", "@", "(", "[", "{", "->", "&&", "||", "/.", "//")


def needs_more(text: str) -> bool:
    """True while the statement is incomplete: open brackets or a trailing operator."""
    depth, in_str, i = 0, False, 0
    while i < len(text):
        ch = text[i]
        if ch == '"' and (i == 0 or text[i - 1] != "\\"):
            in_str = not in_str
        elif not in_str:
            if ch == "#":                      # a comment runs to the end of the line
                while i < len(text) and text[i] != "\n":
                    i += 1
                continue
            depth += ch in "([{"
            depth -= ch in ")]}"
        i += 1
    last = text.rstrip().splitlines()[-1].split("#")[0].rstrip() if text.strip() else ""
    return depth > 0 or in_str or last.endswith(_CONTINUE)


class Session:
    """A REPL session: run(text) runs one complete statement and returns the printed output."""

    def __init__(self, out=None, strict: bool = False):
        from .script import Interpreter
        import wolfsymb.script as S
        self.it = Interpreter(out or sys.stdout, echo=True, strict=strict)
        self.it.echo_source = False
        S._CURRENT = self.it

    def run(self, text: str) -> bool:
        """Runs a statement; False on an error (reported to the output)."""
        from .script import ScriptError
        try:
            self.it.run(text, "<repl>")
            return True
        except ScriptError as ex:
            msg = str(ex).split("\n")[0].replace("<repl>:1: ", "")
            print(f"error: {msg}", file=self.it.out)
            return False
        except KeyboardInterrupt:
            print("interrupted", file=self.it.out)
            return False

    def complete(self, prefix: str):
        from .script import BUILTINS, SPECIAL
        names = set(BUILTINS) | set(SPECIAL) | set(self.it.env)
        return sorted(n for n in names if n.startswith(prefix) and n.isidentifier())


def help_command(line: str) -> str:
    """The REPL's help lines: ?name (usage card), ??name (everything), ?*pat* (matching names),
    ?? words (full-text search)."""
    from . import reference as R
    full = line.startswith("??")
    arg = line[2:].strip() if full else line[1:].strip()
    if not arg:
        return R.help_text()
    if full and " " in arg:
        hits = R.search(arg)
        return "\n".join(f"{n:28s} {s}" for n, s in hits) or "nothing found"
    return R.help_text(arg, full)


def main(argv=None) -> int:
    argv = list(argv or [])
    session = Session(strict="--strict" in argv)
    try:
        import readline
        hist = os.path.expanduser("~/.wolfsymb_history")
        try:
            readline.read_history_file(hist)
        except OSError:
            pass
        import atexit
        atexit.register(lambda: _save_history(readline, hist))
        readline.set_completer(lambda text, k: (session.complete(text) + [None])[k])
        readline.parse_and_bind("tab: complete")
        readline.set_completer_delims(" \t\n()[]{},;+-*/^=<>!&|@")
    except ImportError:
        pass
    print("WolfSymb REPL (FacetIR syntax). :help for help, :quit to leave.")
    buf = []
    while True:
        try:
            line = input("... " if buf else ">>> ")
        except EOFError:
            print()
            return 0
        except KeyboardInterrupt:
            print()
            buf = []
            continue
        if not buf and line.strip() in (":quit", ":q", ":exit"):
            return 0
        if not buf and line.strip() == ":names":
            print(session.it.names_report())
            continue
        if not buf and line.strip() == ":help":
            print(__doc__)
            continue
        if not buf and line.lstrip().startswith("?"):   # ?name, ??name, ?*pat* (FacetIR's ?x is a pattern)
            print(help_command(line.strip()))
            continue
        buf.append(line)
        text = "\n".join(buf)
        if not text.strip():
            buf = []
            continue
        if needs_more(text):
            continue
        buf = []
        session.run(text)


def _save_history(readline, path):
    try:
        readline.set_history_length(2000)
        readline.write_history_file(path)
    except OSError:
        pass
