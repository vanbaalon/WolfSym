# digest

> `digest(e)`  
> a stable SHA-256 hex digest of the L0 form of `e`.

*Module:* `wolfsymb`

## Details

- Computed as SHA-256 of the tag `wolfsymb-digest-v1` followed by `serialize(e)`, so it covers the structure, exact numbers, symbol names and assumptions, function heads and the context settings.
- The same on every platform, process and thread count: suitable as a cache key or for deduplication across machines (Python's `hash(e)` is also deterministic, but only 64 bits).
- Equal digests mean L0-equal expressions (up to SHA-256 collisions), not merely equivalent ones.
- Mathematica: `Hash[e, "SHA256"]` (different input encoding).

## Examples

### Basic examples

```python
digest(x + 1)
```
```text
= 4162c2c44603ec6064716217e2c9f8977e6a3ab82ed5d0c42acb6eb8b4b8c403
```

```python
digest(x + 1) == digest(1 + x)
```
```text
= True
```

### Scope

```python
digest(symbol('x', real=True)) == digest(x)
```
```text
= False
```

```python
digest(symbol('x', context=context(m='1'))) == digest(x)
```
```text
= False
```

### Properties and relations

Equivalent but not L0-equal expressions have different digests:


```python
digest((x + 1)**2) == digest(x**2 + 2*x + 1)
```
```text
= False
```

## Algorithms and credits

- SHA-256: NIST FIPS 180-4, *Secure Hash Standard* (2015), [doi:10.6028/NIST.FIPS.180-4](https://doi.org/10.6028/NIST.FIPS.180-4).

- CBOR: C. Bormann, P. Hoffman, *Concise Binary Object Representation (CBOR)*,
  [RFC 8949](https://www.rfc-editor.org/rfc/rfc8949) (2020), with deterministic encoding
  (§4.2: shortest-form integers and lengths) and bignum tags 2 and 3 (§3.4.3) for large integers.
- Nodes are written in post-order (children before parents) with backward references, so the shared
  DAG produced by hash-consing is preserved.

## Related functions

[`serialize`](serialize.md) · [`Expr`](Expr.md) · [`stats`](stats.md) · [`capabilities`](capabilities.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
