# E_PARAMETER_POLE

**Class:** `ParameterPole` (`WolfSymbError`, `ArithmeticError`, `Exception`)

The function has a pole at these parameter values (e.g. 2F1 with c = 0, -1, -2, ...).

## Causes

- A lower parameter at a non-positive integer without a terminating upper parameter.

## Fixes

- Use the regularized function (hypergeometric2F1Regularized) or hyper_laurent for the jet.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
