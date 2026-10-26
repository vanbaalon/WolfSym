# E_REPLACE_LIMIT

**Class:** `ReplacementLimitError` (`WolfSymbError`, `Exception`)

ReplaceRepeated reached a cycle or exhausted its iteration budget.

## Causes

- Rules cycle between expressions or continue to grow the expression.

## Fixes

- Check rule orientation and termination; set an explicit finite MaxIterations.

## Example

```ws
replaceRepeated(x, {x -> y, y -> x})
```

```text
ScriptError (E_REPLACE_LIMIT): <script>:1: ReplacementLimitError: ReplaceRepeated entered a cycle
  in: replaceRepeated(x, {x -> y, y -> x})
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
