# explain

> `explain(code)`  
> what an error code means and which class raises it.

*Module:* `wolfsymb`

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

[`errors`](errors.md) · [`help`](help.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
