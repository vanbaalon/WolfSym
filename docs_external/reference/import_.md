# import_

> `import_(e, context)`  
> the same expression in another context (symbols, functions and constants are re-created there).

*Module:* `wolfsymb`

## Details

- Expressions of different contexts never combine (`ContextMismatchError`); `import_` moves one across.
- The constants `I`, `pi`, `E`, `EulerGamma` live in the default context: `import_(pi, c)` gives π in `c`.
- Implemented through the deterministic CBOR form (`serialize` / `deserialize`), which also backs `pickle` and `copy`.

## Examples

### Basic examples

```python
c = context(gauge='Feynman')
x = symbol('x', context=c)
import_(pi, c) * x
```
```text
= pi * x
```

```python
(import_(sin(symbol('y')) + 1, c)).context == c
```
```text
= True
```

### Possible issues

```python
# raises: without import_, expressions of two contexts do not combine
symbol('x', context=context(gauge='Feynman')) + symbol('x')
```
```text
! ContextMismatchError: expressions from different contexts cannot be combined; use wolfsymb.import_
```

## Related functions

[`context`](context.md) · [`serialize`](serialize.md) · [`deserialize`](deserialize.md) · [`Context`](Context-class.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
