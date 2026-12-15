# Citations: the papers behind a computation

WolfSymb records which papers its algorithms implement while they run. Any piece of code (a notebook cell, a
script or a whole pipeline) can therefore report the bibliography it relied on, as BibTeX.

## Python

```python
import wolfsymb as ws
from wolfsymb.hpl_algebra import sv_transform

with ws.citations.track() as c:
    sv_transform([0, 0, 1, 1], ws.symbol("z"), "conj")
c.keys          # ['BluemleinBroadhurstVermaseren2010', 'Brown2004svmpl', 'DixonDuhrPennington2012', ...]
c.report()      # one line per paper: authors, title, and which WolfSymb functions used it
print(c.bibtex())   # BibTeX, with WolfSymb and FLINT first
```

- `ws.citations.used()`: `{key: uses}` for the whole session; `ws.citations.reset()` clears it.
- `ws.citations.cite(f, *args)`: `(f(*args), keys)`.
- `ws.citations.bibtex(keys)`, `ws.citations.entry(key)`, `ws.citations.entries()`.
- Scopes nest: an outer `track()` sees everything an inner one sees.

## Mathematica

```mathematica
c = WolfSymbCitations[WSSVConjugate[{0, 0, 1, 1}, z]];
c["Result"]; c["Keys"]; c["BibTeX"]
WolfSymbCitations[]        (* key -> uses for the session *)
WolfSymbBibTeX[]           (* BibTeX of everything used in the session *)
WolfSymbCitationsReset[]
```

## For packages built on WolfSymb

A package registers its own papers once and records a use wherever its algorithms run. Its users then get one
bibliography covering both the package and the WolfSymb algorithms it called:

```python
ws.citations.register(r"""@article{Me2027, author = {Me}, title = {My method}, year = {2027},
                           uses = {mypackage.solve}}""")

def solve(problem):
    ws.citations.use("Me2027")
    return problem
```

In C++ (the kernel and code linked against it) an algorithm records a use with `WOLFSYMB_CITE("Key")`
(`cpp/core/cite.hpp`) at its entry, not in inner loops. In Mathematica: `WolfSymbRegisterCitations[bibtex]`,
`WolfSymbCite[key]`.

The BibTeX entries of WolfSymb itself are in `python/wolfsymb/citations.bib`. Each has a `uses` field naming the
functions that cite it; the field is dropped from the output unless `bibtex(..., uses=True)`.
