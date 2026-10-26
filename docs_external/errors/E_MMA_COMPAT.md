# E_MMA_COMPAT

**Class:** `CompatibilityError` (`WolfSymbError`, `Exception`)

A Mathematica calculation requests unsupported semantics; it was not silently approximated.

## Causes

- An unsupported System function, option, held construct or package dependency.

## Fixes

- Inspect convert_report() for source locations and the retained input tree.
- Use a supported form or keep the conversion inert until the dependency is implemented.

## Example

```ws
mmaUnsupported("NIntegrate", "not implemented")
```

```text
ScriptError (E_MMA_COMPAT): <script>:1: CompatibilityError: Mathematica compatibility: NIntegrate is unsupported
  in: mmaUnsupported("NIntegrate", "not implemented")
  hint: Inspect convert_report() or `wolfsymb convert --report FILE`; no mathematical option is discarded.
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
