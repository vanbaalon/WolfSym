# E_BRANCH_REQUIRED

**Class:** `BranchRequired` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

A value off the principal sheet was asked for without a continuation path.

## Causes

- An Appell or Horn function at a point whose radial path from the origin meets the singular locus (the point is on a cut of the principal sheet) and the side is not fixed.
- A germ, transport or asymptotic expansion asked for another sheet without `path=`.

## Fixes

- Pass a ContinuationPath (`path=`, `hyper_continue`, `hypergeom.multi_continue`) that fixes the side of the cut; plain calls use the principal branch.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
