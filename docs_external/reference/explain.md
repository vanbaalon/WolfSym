# explain

> `explain(code)`  
> what an error or message code means: its class, causes, fixes and page.
>
> `explain("General::spell1")`  
> Mathematica message tags are accepted for the message codes.

*Module:* `wolfsymb`

## Details

- Error codes (`E_ARITY`, `E_NOT_ELEMENTARY`, …) come from the registry `wolfsymb.diagnostics.ERRORS`: the text gives the class with its bases, the meaning, typical causes, fixes and the page docs_external/errors/<code>.md.
- Message (warning) codes (`W_SPELL`, `W_PRINCIPAL`, …) and their Mathematica tags give the meaning and how to suppress the message (`messages.off(code)`, `messages.quiet(code)`).
- Every error payload names its code (`err.code`, `err.to_dict()['code']`), so `explain` is the step after catching an error. CLI: `wolfsymb explain CODE [--json]`; the MCP server has an `explain` tool.
- An unknown code raises `KeyError`.

## Examples

### Basic examples

```python
print(explain('E_ARITY'))
```
```text
E_ARITY: ArityError (WolfSymbError, TypeError, Exception, BaseException)
A function was called with a number of arguments it does not accept.
Causes:
  - A declared function (`function("f", 2)`) called with another count.
  - A script built-in or user function called with the wrong number of arguments.
Fixes:
  - The hint lists the accepted forms (`help(name)` shows them with meanings).
See: docs_external/errors/E_ARITY.md
```

### Scope

```python
print(explain('W_PRINCIPAL'))
```
```text
W_PRINCIPAL: message (Mathematica: Integrate::idiv)
An integral diverges at simple poles on the path; the result is its Cauchy principal value.
Suppress: messages.off("W_PRINCIPAL") or quiet("W_PRINCIPAL").
```

```python
print(explain('General::spell1'))
```
```text
W_SPELL: message (Mathematica: General::spell, General::spell1)
A name close to a built-in is used undefined (a symbolic function or symbol); probably a typo.
Suppress: messages.off("W_SPELL") or quiet("W_SPELL").
```

### Applications

```python
try:
    parse('x +')
except ws.errors.WolfSymbError as err:
    text = explain(err.code)
print(text)
```
```text
E_PARSE: ParseError (WolfSymbError, ValueError, Exception, BaseException)
The text is not a valid expression in the requested dialect.
Causes:
  - An unbalanced bracket or a dangling operator.
  - Mathematica syntax given to the native dialect (use `dialect="mathematica"` or `from_mathematica`).
Fixes:
  - The message gives the offset; scripts show a caret under it.
  - Write `x^2` or `x**2`, calls with ().
See: docs_external/errors/E_PARSE.md
```

### Scripts

```ws
explain("E_ARITY")
```
```text
E_ARITY: ArityError (WolfSymbError, TypeError, Exception, BaseException)
A function was called with a number of arguments it does not accept.
Causes:
  - A declared function (`function("f", 2)`) called with another count.
  - A script built-in or user function called with the wrong number of arguments.
Fixes:
  - The hint lists the accepted forms (`help(name)` shows them with meanings).
See: docs_external/errors/E_ARITY.md
```

## Related functions

[`errors`](errors.md) · [`messages`](messages.md) · [`help`](help.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
