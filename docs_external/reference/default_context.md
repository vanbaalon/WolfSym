# default_context

> `default_context()`  
> the context used when no context is given.

*Module:* `wolfsymb`

## Details

- It has characteristic 0 and no conventions; `context()` returns the same object.
- The module constants `I`, `pi`, `E` and `EulerGamma` live in it.

## Examples

### Basic examples

```python
default_context()
```
```text
= <wolfsymb.Context ctx:e603fb8652fd524e>
```

```python
pi.context is default_context(), x.context is default_context()
```
```text
= (True, True)
```

## Related functions

[`context`](context.md) · [`Context`](Context-class.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
