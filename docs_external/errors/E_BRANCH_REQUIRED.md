# E_BRANCH_REQUIRED

**Class:** `BranchRequired` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

A value off the principal sheet was asked for without a continuation path.

## Causes

- hyper_eval at a point on a branch cut with sheet= but no path.

## Fixes

- Pass a ContinuationPath (or continue a germ along one); plain calls use the principal branch.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
