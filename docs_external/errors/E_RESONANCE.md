# E_RESONANCE

**Class:** `ResonanceNeedsLimit` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

Parameters on a resonant locus: separate connection terms diverge, only their combined limit exists.

## Causes

- c - a - b or a - b an integer in a connection formula.

## Fixes

- hyper_parameter_limit computes the combined Laurent limit (logarithmic terms).

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
