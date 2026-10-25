# E_NUMERICAL_PRECISION

**Class:** `NumericalPrecisionError` (`WolfSymbError`, `ArithmeticError`, `Exception`)

A numerical evaluation could not reach the requested accuracy, or is ill-posed.

## Causes

- Degenerate parameters (a Weierstrass lattice with g2^3 = 27 g3^2).
- A numerical integral that does not converge.

## Fixes

- Change the parameters, raise `digits`, or split the range at singular points.

## Example

```python
w.evaluate(w.parse("weierstrassP(1, 3, 1)"), backend="arb")
```

```text
NumericalPrecisionError (E_NUMERICAL_PRECISION): evaluate: no period lattice for these invariants (g2^3 = 27 g3^2 is degenerate)
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
