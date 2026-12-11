# E_CONFIRMATION_REQUIRED

**Class:** `ConfirmationRequiredError` (`WolfSymbError`, `Exception`)

A job's budget is above the policy limit (`confirm_over_seconds`, 4 hours by default), so it was not started; `data` holds the estimate and the budget.

## Causes

- `jobs.submit(..., budget={"seconds": 86400})` without `confirm=True`.

## Fixes

- Ask the user, then resubmit with `confirm=True`, or narrow the problem or the budget.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
