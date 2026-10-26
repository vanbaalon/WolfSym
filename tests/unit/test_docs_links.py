"""User documentation checks: links and runnable examples.

(a) Every relative link in README.md and docs_external/**/*.md points to an existing file, and every
    ``#anchor`` to a heading of the target page (GitHub's heading slugs).
(b) Every fenced ``python`` and ``ws`` block of the user guides runs. The blocks of one page run in order in
    one namespace (Python) or one interpreter (``ws``), like a notebook, in a temporary directory with the web
    browser disabled. A block that starts with ``>>>`` is a doctest: its outputs are compared (whitespace
    normalised, ``...`` matches anything).
    A block that is not meant to run (a fragment, a sketch with placeholders, a block that needs Mathematica,
    a network or a long computation) carries the marker ``<!-- doc-example: skip (reason) -->`` on the
    nearest non-blank line before its fence; other languages (``sh``, ``text``, ``wolfram``, ...) never run.

Run one page's examples with ``pytest tests/unit/test_docs_links.py -k user_guide``.
"""

from __future__ import annotations

import doctest
import io
import re
import unicodedata
import webbrowser
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs_external"

# Pages owned by another work stream (math layout); neither their links nor their examples are checked here.
EXCLUDED = {"math-layout-and-pagination.md", "development/math-layout-handoff.md"}

# Pages whose code blocks are not run, with the reason. Their links are still checked.
NOT_RUN = {
    "visual_system_plan_v1.md": "design plan of the graphics system; its code blocks are interface sketches",
    "upstream-graphics-stage3-tasks.md": "hand-off notes between work streams, not a user guide",
    "upstream-graphics-stage8-tasks.md": "hand-off notes between work streams, not a user guide",
    "upstream-wfolio-native-driver.md": "hand-off notes between work streams, not a user guide",
    "upstream-wfolio-series-compatibility.md": "hand-off notes between work streams, not a user guide",
}

SKIP_MARK = "doc-example: skip"
FENCE = re.compile(r"^(\s*)```+\s*([\w+-]*)")
LINK = re.compile(r"(?<!\!)\[(?:[^\[\]]|\[[^\]]*\])*\]\(\s*<?([^)\s>]+)>?(?:\s+\"[^\"]*\")?\s*\)")
IMAGE = re.compile(r"!\[[^\]]*\]\(\s*<?([^)\s>]+)>?(?:\s+\"[^\"]*\")?\s*\)")
REFDEF = re.compile(r"^\s{0,3}\[[^\]]+\]:\s*<?(\S+?)>?(?:\s+\"[^\"]*\")?\s*$")
HTML_SRC = re.compile(r"""<(?:img|a)\s[^>]*?(?:src|href)=["']([^"']+)["']""")


def doc_pages():
    pages = [ROOT / "README.md"]
    pages += sorted(p for p in DOCS.rglob("*.md")
                    if p.relative_to(DOCS).as_posix() not in EXCLUDED and "math-layout" not in p.parts)
    return pages


def _rel(p: Path) -> str:
    return p.relative_to(ROOT).as_posix()


# ---------------------------------------------------------------- Markdown structure

def split_fences(text: str):
    """[(kind, start line (1-based), lines, lang, marker line)]: kind 'text' or 'code'."""
    lines = text.split("\n")
    out, buf, start, i = [], [], 1, 0
    while i < len(lines):
        m = FENCE.match(lines[i])
        if m:
            if buf:
                out.append(("text", start, buf, "", ""))
            prev = next((lines[k] for k in range(i - 1, -1, -1) if lines[k].strip()), "")
            ticks = lines[i].strip()[: len(lines[i].strip()) - len(lines[i].strip().lstrip("`"))]
            j = i + 1
            while j < len(lines) and not lines[j].strip().startswith(ticks):
                j += 1
            out.append(("code", i + 2, lines[i + 1:j], m.group(2), prev))
            i, buf, start = j + 1, [], j + 2
        else:
            buf.append(lines[i])
            i += 1
    if buf:
        out.append(("text", start, buf, "", ""))
    return out


def slug(heading: str) -> str:
    """GitHub's anchor of a heading."""
    h = re.sub(r"<[^>]+>", "", heading)
    h = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", h)           # links keep their text
    h = h.replace("`", "").strip().lower()
    out = []
    for ch in h:
        cat = unicodedata.category(ch)
        if ch in "-_" or ch.isalnum() or cat.startswith("M"):
            out.append(ch)
        elif ch == " ":
            out.append("-")
    return "".join(out)


_ANCHORS: dict = {}


def anchors(path: Path) -> set:
    if path not in _ANCHORS:
        seen, result = {}, set()
        for kind, _, lines, _, _ in split_fences(path.read_text(encoding="utf-8")):
            if kind != "text":
                continue
            for ln in lines:
                m = re.match(r"^\s{0,3}(#{1,6})\s+(.*?)\s*#*\s*$", ln)
                if m:
                    s = slug(m.group(2))
                    n = seen.get(s, 0)
                    seen[s] = n + 1
                    result.add(s if n == 0 else f"{s}-{n}")
                for a in re.findall(r"""<a\s+(?:name|id)=["']([^"']+)["']""", ln):
                    result.add(a)
        _ANCHORS[path] = result
    return _ANCHORS[path]


def links(path: Path):
    """[(line, target)] of the relative links of a page (code blocks and inline code excluded)."""
    found = []
    for kind, start, lines, _, _ in split_fences(path.read_text(encoding="utf-8")):
        if kind != "text":
            continue
        for k, ln in enumerate(lines):
            ln = re.sub(r"``.*?``|`[^`]*`", "", ln)
            for rx in (LINK, IMAGE, REFDEF, HTML_SRC):
                for m in rx.finditer(ln):
                    found.append((start + k, m.group(1)))
    return found


def broken_links(path: Path):
    bad = []
    for line, target in links(path):
        if re.match(r"^[a-z][a-z0-9+.-]*:", target, re.I):      # http:, https:, mailto:, vscode: ...
            continue
        file, _, anchor = target.partition("#")
        dest = path if not file else (path.parent / file.split("?")[0]).resolve()
        if not dest.exists():
            bad.append(f"{_rel(path)}:{line}: {target} (no such file)")
            continue
        if anchor and dest.suffix == ".md" and anchor not in anchors(dest) and anchor.lower() not in anchors(dest):
            bad.append(f"{_rel(path)}:{line}: {target} (no heading #{anchor})")
    return bad


@pytest.mark.parametrize("page", doc_pages(), ids=_rel)
def test_links(page):
    bad = broken_links(page)
    assert not bad, "broken links:\n" + "\n".join(bad)


# ---------------------------------------------------------------- examples

def guide_pages():
    return [p for p in doc_pages() if p.parent in (ROOT, DOCS) and p.name not in NOT_RUN]


def example_blocks(path: Path):
    """[(line, lang, code)] of the runnable blocks of a page."""
    out = []
    for kind, start, lines, lang, prev in split_fences(path.read_text(encoding="utf-8")):
        if kind == "code" and lang in ("python", "ws") and SKIP_MARK not in prev:
            out.append((start, lang, "\n".join(lines)))
    return out


def run_examples(path: Path):
    """Runs the blocks of a page in order; returns the failures as text."""
    from wolfsymb.script import Interpreter
    ns: dict = {"__name__": "__doc_example__"}
    interp = None
    failures = []
    for line, lang, code in example_blocks(path):
        where = f"{_rel(path)}:{line}"
        try:
            if lang == "ws":
                if interp is None:
                    interp = Interpreter(io.StringIO(), echo=False)
                interp.out = io.StringIO()
                interp.run(code.rstrip("\n") + "\n", where)
            elif code.lstrip().startswith(">>>"):
                test = doctest.DocTestParser().get_doctest(code, ns, where, where, line - 1)
                runner = doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE | doctest.ELLIPSIS)
                report = io.StringIO()
                runner.run(test, out=report.write, clear_globs=False)
                if runner.failures:
                    failures.append(f"{where}: doctest output differs\n{report.getvalue()}")
            else:
                exec(compile(code, where, "exec"), ns)
        except BaseException as ex:  # noqa: BLE001 - OperationAborted is a KeyboardInterrupt
            failures.append(f"{where}: {type(ex).__name__}: {ex}")
    return failures


@pytest.mark.parametrize("page", guide_pages(), ids=_rel)
def test_guide_examples_run(page, tmp_path, monkeypatch):
    if not example_blocks(page):
        pytest.skip("no runnable examples")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(webbrowser, "open", lambda *a, **k: True)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        failures = run_examples(page)
    assert not failures, "\n\n".join(failures)


def test_not_run_list_is_current():
    for name, reason in NOT_RUN.items():
        assert reason and (DOCS / name).exists(), f"{name} is listed in NOT_RUN but does not exist"


def test_skip_markers_give_a_reason():
    bad = []
    for page in doc_pages():
        for n, ln in enumerate(page.read_text(encoding="utf-8").split("\n"), 1):
            if SKIP_MARK in ln and not re.search(SKIP_MARK + r"\s*\(\s*\S[^)]*\)", ln):
                bad.append(f"{_rel(page)}:{n}")
    assert not bad, "skip markers without a reason: " + ", ".join(bad)
