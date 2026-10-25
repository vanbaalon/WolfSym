# deserialize

> `deserialize(data)`  
> the expression encoded by `serialize`, in its original context.
>
> `deserialize(data, context=ctx)`  
> rebuilds it in the context `ctx`.
>
> `deserialize(data, max_bytes=n)`  
> refuses inputs longer than n bytes (default 256 MiB).

*Module:* `wolfsymb`

## Details

- A validating decoder that never executes code: every field is checked (canonical rationals, UTF-8 text, backward node references only, known node kinds, schema version), and the expression is rebuilt through the L0 constructors.
- Malformed, truncated or oversized input raises `DeserializationError`.
- Without `context`, the context is recreated from the stored settings (the same object as `context(**conventions)`).
- The `validate` argument is accepted for compatibility; validation is always on.

## Examples

### Basic examples

```python
b = serialize(x**2 + f(x) + diff(f(x), x))
deserialize(b)
```
```text
= x^2 + f(x) + diff[x](f(x))
```

### Options

```python
c = context(metric='mostly-minus')
deserialize(b, context=c).context is c
```
```text
= True
```

```python
# raises
deserialize(b, max_bytes=10)
```
```text
! DeserializationError: input exceeds max_bytes
```

```python
deserialize(serialize(x + 1), validate=True)
```
```text
= x + 1
```

### Possible issues

```python
# raises
deserialize(b[:-3])
```
```text
! DeserializationError: invalid WolfSymb data: string length exceeds input
```

```python
# raises
deserialize(b'not cbor')
```
```text
! DeserializationError: invalid WolfSymb data: string length exceeds input
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `validate` | bool | `True` | Must be True (default); the decoder always validates the structure of the input, and validate=False raises UnsupportedDomainError. |
| `max_bytes` | int \| None | `None` | Upper bound on the size of the input in bytes; longer input raises DeserializationError, and None (default) allows up to 256 MiB. |
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |

## Algorithms and credits

- CBOR: C. Bormann, P. Hoffman, *Concise Binary Object Representation (CBOR)*,
  [RFC 8949](https://www.rfc-editor.org/rfc/rfc8949) (2020), with deterministic encoding
  (§4.2: shortest-form integers and lengths) and bignum tags 2 and 3 (§3.4.3) for large integers.
- Nodes are written in post-order (children before parents) with backward references, so the shared
  DAG produced by hash-consing is preserved.

## Related functions

[`serialize`](serialize.md) · [`digest`](digest.md) · [`context`](context.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
