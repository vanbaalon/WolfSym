# serialize

> `serialize(e)`  
> deterministic bytes (CBOR, schema version 1) encoding `e` and its context.

*Module:* `wolfsymb`

## Details

- The output is a CBOR map with `format` ("wolfsymb"), `schema` (1), `context` (characteristic and conventions), `nodes` (every distinct node once, in post-order, children referenced by index) and `root`. Shared subexpressions are stored once, so the size follows the DAG, not the tree.
- Byte-identical across processes, hash seeds, thread counts and machines: the encoding depends only on the canonical structure. Symbols keep their assumptions, calls their heads and derivative orders.
- Only `format="cbor"`, `schema_version=1` are supported (others raise `UnsupportedDomainError`).
- `pickle` and `copy` use this encoding, so expressions can be sent to other processes directly.
- Mathematica: `BinarySerialize` (a different format).

## Examples

### Basic examples

```python
e = (x + 1)**2/(y - 2) + sin(x)
b = serialize(e)
len(b), b[:16]
```
```text
= (180, b'\xa5fformathwolfsym')
```

```python
deserialize(b) == e
```
```text
= True
```

### Scope

Sharing is preserved: 30 powers of one sum stay small


```python
len(serialize(add((x + 1)**k for k in range(30))))
```
```text
= 658
```

```python
deserialize(serialize(symbol('p', positive=True))).assumptions
```
```text
= 27
```

### Options

```python
len(serialize(x + 1, schema_version=1))
```
```text
= 96
```

### Properties and relations

```python
serialize(e) == serialize(deserialize(serialize(e)))
```
```text
= True
```

digest is SHA-256 over these bytes:


```python
len(digest(e))
```
```text
= 64
```

### Possible issues

```python
# raises
serialize(e, format='json')
```
```text
! UnsupportedDomainError: only format='cbor', schema_version=1 is supported
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` | str | `'cbor'` | Serialisation format; only 'cbor' (deterministic CBOR, default) is supported and any other value raises UnsupportedDomainError. |
| `schema_version` | int | `1` | Version of the byte layout; only 1 (default) is supported and any other value raises UnsupportedDomainError. |

## Algorithms and credits

- CBOR: C. Bormann, P. Hoffman, *Concise Binary Object Representation (CBOR)*,
  [RFC 8949](https://www.rfc-editor.org/rfc/rfc8949) (2020), with deterministic encoding
  (§4.2: shortest-form integers and lengths) and bignum tags 2 and 3 (§3.4.3) for large integers.
- Nodes are written in post-order (children before parents) with backward references, so the shared
  DAG produced by hash-consing is preserved.

- Hash-consing (maximal sharing of structurally equal nodes): A. P. Ershov, *On programming of
  arithmetic operations*, Commun. ACM 1 (1958); E. Goto, *Monocopy and associative algorithms in an
  extended Lisp*, Univ. Tokyo TR 74-03 (1974); J.-C. Filliâtre, S. Conchon, *Type-safe modular
  hash-consing*, ML Workshop 2006, [doi:10.1145/1159876.1159880](https://doi.org/10.1145/1159876.1159880).
  WolfSymb interns every node in a sharded hash table of its context, with reference counts (a node
  is freed when its last reference goes).
- Node hashes are seedless and address-free (FNV-1a for strings, a SplitMix64-style finaliser for
  mixing: G. L. Steele, D. Lea, C. H. Flood, *Fast splittable pseudorandom number generators*,
  OOPSLA 2014, [doi:10.1145/2660193.2660195](https://doi.org/10.1145/2660193.2660195)), so they are
  identical across runs and machines.

## Related functions

[`deserialize`](deserialize.md) · [`digest`](digest.md) · [`to_text`](to_text.md) · [`Context`](Context-class.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
