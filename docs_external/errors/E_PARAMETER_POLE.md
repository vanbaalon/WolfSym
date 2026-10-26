# E_PARAMETER_POLE

**Class:** `ParameterPole` (`WolfSymbError`, `ArithmeticError`, `Exception`)

The function has a pole at these parameter values (e.g. 2F1 with c = 0, -1, -2, ...).

## Causes

- A lower parameter at a non-positive integer without a terminating upper parameter.
- 2F1 at z = 1 with Re(c - a - b) <= 0 (the series diverges there).

## Fixes

- Use the regularized function (hypergeometric2F1Regularized), `hypergeom.hyper_laurent` for the Laurent jet in the parameter, or `hypergeom.hyper_parameter_limit` for a combined limit.

## Example

```python
w.hyper_eval(w.parse("hypergeometric2F1(1, 1, -1, 1/2)"))
```

```text
ParameterPole (E_PARAMETER_POLE): hypergeometric2F1(1, 1, -1, 1/2): the lower parameter -1 is a pole of the ordinary function
  hint: use the regularized form (finite there) or hyper_laurent
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
