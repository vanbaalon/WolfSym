# E_RESONANCE

**Class:** `ResonanceNeedsLimit` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

Parameters on a resonant locus: separate connection terms diverge, only their combined limit exists.

## Causes

- c - a - b or a - b an integer in a connection formula of 2F1.
- A Horn system whose rank drops at these parameters.

## Fixes

- `hypergeom.hyper_parameter_limit(F, at=1)` computes the combined limit (with its logarithmic terms); evaluation by `hyper_eval` chooses such routes itself.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
