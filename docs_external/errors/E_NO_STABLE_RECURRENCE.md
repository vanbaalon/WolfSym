# E_NO_STABLE_RECURRENCE

**Class:** `NoStableRecurrence` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

No numerically stable direction for the parameter recurrence was found.

## Causes

- Forward recurrence would lose too many digits and no minimal solution is decided.
- The requested solution is dominant but forward recurrence is ill-conditioned, or Olver's algorithm did not reach the accuracy.
- A degenerate recurrence (a leading or trailing coefficient vanishes).

## Fixes

- Compute independent anchors near the target, or evaluate the target directly (`hyper_eval`, whose planner chooses another route); `solution="minimal"` when the minimal solution is meant.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
