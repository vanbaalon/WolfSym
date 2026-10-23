# ADR-002: Licence

- **Status:** proposed (default until the maintainers decide otherwise), 22 October 2026
- **Decision:** Apache-2.0 for WolfSymb's own code.

## Rules for third-party components

| Mode | Allowed | Rule |
|---|---|---|
| Link (shipped in wheels) | MIT, BSD, Apache-2.0, LGPL-3.0+ | LGPL libraries (FLINT, GMP, MPFR) linked dynamically, with notices kept and relinking possible |
| Process (separate executable) | GPL family | Talk only through files or pipes in documented formats; never bundled |
| Reference / oracle | Any open licence | Differential tests and published algorithms only; no code copied |

## Notes

- **FacetIR** syntax is implemented from its published specification. Its repository had no licence file when this was written, so no code from it is included. If it gains a compatible licence, linking its C++ library directly is an option.
- Mathematica is used only as an external oracle for differential tests.
- This is an engineering rule, not legal advice; review before distributing binaries.
