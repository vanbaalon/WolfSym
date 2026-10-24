# ADR-004: Syntax

- **Status:** accepted, 22 October 2026
- **Decision:** WolfSymb's text syntax is FacetIR; Mathematica syntax is a supported option.

## FacetIR

FacetIR (github.com/vanbaalon/facet-ir) defines one tree with Surface, Strict, Core (S-expression) and Object (JSON) projections, plus LaTeX. It is also the transport format of a multi-kernel notebook federation, and WolfSymb is meant to plug into that federation as a kernel. Using it means:

- `_` in an identifier marks an index, so WolfSymb names are `[A-Za-z][A-Za-z0-9]*`, and heads use camelCase;
- `I`, `pi` and `inf` are protected names;
- rationals are `rat` atoms in Core and Object;
- prefix minus binds below `^`, so `-x^2` is `-(x^2)` (FacetIR amendment of 24 October 2026; it was `(-x)^2`, which silently broke a physics derivation), and juxtaposition multiplies (`2 x`, `a b`), with `-`/`+` after an operand always binary;
- `/.` substitutes at precedence 42 (above `=`, `:=`, `|->`), `//` applies a function, `u'(x)` differentiates;
- heads outside the kernel's vocabulary are reported as unsupported, never guessed.

Tree-level conformance is tested against the examples in FacetIR's documentation.

## Mathematica option

Many users have years of Mathematica code, and Mathematica is the main oracle for differential tests. WolfSymb therefore reads and writes InputForm and FullForm, and `set_syntax("mathematica")` switches display and the default parse dialect. The setting is presentation only: it is never stored in a context and never changes what an expression is.
