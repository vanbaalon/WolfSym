# Assumptions

> `Assumptions(*conditions)`  
> an immutable conjunction of predicates, native strings or other fact sets.
>
> `facts.ask(predicate)`  
> True, False or None (unknown).
>
> `facts.to_json()`  
> text predicates, residual predicates and a stable structural fingerprint.

*Module:* `wolfsymb`

## Details

- Understands symbol/rational bounds, equality, exclusions, real/complex/integer domains, conservative algebraic intervals and direct signed differences of stated comparisons.
- x>=0 includes zero. x<=0 includes zero. complex means membership in the complex domain, not a claim that the imaginary part is nonzero.
- Inconsistent intervals, integer intervals or explicit opposite predicates raise E_ASSUMPTION. Consistency of arbitrary residual predicates is not decidable here.
- Residual predicates are retained constraints outside the interval representation; matching one explicitly does not prove unrelated facts.
- The JSON description contains native predicate text; reconstruct with Assumptions(data['predicates']) in the intended expression context. It does not serialize interpreter state.

## Examples

### Basic examples

```python
f = Assumptions('x>=0')
f.ask('x=0'), f.ask('x<0')
```
```text
= (None, False)
```

```python
Assumptions('element(x,integers) && x>0').ask('x>=1')
```
```text
= True
```

### Scope

```python
Assumptions('sin(x)>0').to_json()['residual']
```
```text
= ['0 < sin(x)']
```

## Errors

- `E_ASSUMPTION`: contradiction in the supported fragment

## Related functions

[`refine`](refine.md) · [`assuming`](assuming.md)

## Guides

[Assumptions and conditional calculation](guide-assumptions.md)
