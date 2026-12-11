# E_UNKNOWN_FUNCTION

**Class:** `UnknownFunctionError` (`ScriptError`, `WolfSymbError`, `Exception`)

A script calls a name that is neither a built-in nor defined, with arguments that cannot make a symbolic function (strings, lists, objects).

## Causes

- A typo in a function name.
- A Mathematica name without its WolfSymb spelling.

## Fixes

- `did_you_mean` lists the nearest names; `names("*part*")` searches.

## Example

```ws
stringLenght("abc")
```

```text
UnknownFunctionError (E_UNKNOWN_FUNCTION): <script>:1: unknown function stringLenght
  in: stringLenght("abc")
      ^
  did you mean stringLength?
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
