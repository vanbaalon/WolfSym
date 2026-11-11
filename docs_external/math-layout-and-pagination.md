# Responsive mathematical output and pagination

WFolio 0.2.8 reflows long mathematical results to the available cell width. It
keeps the normal 21 px output font and breaks at mathematical operators instead
of shrinking or clipping the expression. Narrowing the window, opening a panel,
or resizing a cell recalculates the presentation automatically.

![Long output at notebook width](images/math-layout/wide.png)

Results with more than eight outer lines are paginated. The small **‹ 1 / n ›**
control appears below the formula only when needed. Buttons work with mouse,
Tab and Enter/Space. Grey continuation marks show that an expression continues
on another page. All pages are retained locally; changing page or window width
never reruns a calculation or contacts the computation service.

![The same expression at a narrow width](images/math-layout/narrow.png)

The original artifact, full LaTeX, expression and provenance are unchanged.
Existing cached results also gain responsive layout when loaded. Documentation
and inline prose math continue to use the prose typesetter.

## Where the implementation comes from

This is a port of the native **wolfbook-btl 2.2.34** C++ line breaker, including
its Knuth–Plass-style dynamic programming, mathematical glyph estimates,
relation/operator break penalties, fraction handling, balanced delimiters,
paging and continuation markers. Attribution and original source hashes are
in the shipped `BTL-NOTICE.md`.

WolfSymb owns the standalone C++ implementation in `cpp/math_layout/`. Its small
C ABI builds independently from the symbolic `_core` extension. A native library
serves Python callers; the **same C++ code**, compiled to WebAssembly, runs in one
reusable browser worker. This keeps width adjustment independent of Python,
the server and the symbolic engine. Short formulas bypass the worker entirely.
The browser refines estimated widths against actual KaTeX measurements, using
the widest page. Measurement DOM is invisible and outside notebook outputs.

The port additionally handles escaped braces, nested wide fractions and
pagination of existing `matrix`, bracketed matrix, `aligned`, `gathered` and
`cases` environments without splitting rows inside nested environments.

## WolfSymb Python API

```python
import wolfsymb as w

original = w.latex(expr)                   # unchanged canonical projection
reflowed = w.latex(expr, page_width=40)     # width in math em units
layout = w.layout_latex(original, 40, max_rows=8)
first_page = layout["result"]
all_pages = layout["pages"]
page_count = layout["totalPages"]

# Or use CSS pixels and the actual KaTeX font size:
layout = w.layout_latex(original, page_width_px=900,
                       font_size_px=25.41, max_rows=8)
```

`max_rows=0` disables pagination. It limits outer rows, not the height of a
fraction or a matrix row. Individual indivisible atoms, unusually wide matrix
rows and custom environments keep horizontal scrolling at readable size.
Input is bounded to 64 KiB and 64 nesting levels; layout failure preserves the
original expression as scrollable output.

## Building and validating

The normal WolfSymb wheel build installs the native layout library separately.
For an existing checkout, without rebuilding `_core`:

```sh
python tools/build_math_layout.py
# With the Emscripten compiler, also regenerate the browser artifact:
python tools/build_math_layout.py --emcc /path/to/em++
```

WFolio vendors the generated browser artifact for standalone builds. When the
sibling WolfSymb checkout is present, `npm run build` refreshes it. Set
`WOLFSYMB_LAYOUT_ASSETS` to use another assets directory. Runtime use needs no
compiler, network assets or proprietary kernel.

Validation includes native input bounds and concurrent calls; expression and
row preservation across pages; byte-for-byte parity between native and browser
pages; long sums, fractions, the native tenth derivative; resizing after output;
page navigation without evaluation requests; and the existing notebook suite.

![Native tenth derivative](images/math-layout/derivative.png)
