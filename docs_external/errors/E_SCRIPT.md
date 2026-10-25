# E_SCRIPT

**Class:** `ScriptError` (`WolfSymbError`, `Exception`)

An error found by the script interpreter (a statement it cannot evaluate).

## Causes

- A list function applied to an unsuitable value (`first({})`).
- A malformed special form.

## Fixes

- The message names the line and the statement; `help(name)` shows the accepted forms.

## Example

```ws
first({})
```

```text
ScriptError (E_SCRIPT): <script>:1: first: the list is empty
  in: first({})
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
