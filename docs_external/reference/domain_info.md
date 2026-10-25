# domain_info

> `domain_info(e, real=False)`  
> where e is defined and where its principal branches jump: a `DomainInfo` of entries with typed predicates and provenance.

*Module:* `wolfsymb`

## Details

- Each entry is a dict: `kind` (`denominator`, `realLog`, `realPower`, `realInverse`, `pole`, `undefined`, `realArgument`, `cut`, `branchPoint`, `boundary`, `assumption`, `unknown`); a `condition` (a predicate that holds wherever e is defined) or a `set` (a predicate for a cut, pole, branch point or boundary); `provenance`; `source` (the subexpression); `note` (the convention in words).
- Provenance: `known` for a restriction of the retained expression; `candidate` where it applies only where a piecewise branch is chosen, or the set is a superset (multiple polylogarithm cuts); `unknown` for declared functions and derivative heads.
- `real=True` is the real view (log needs f > 0, f^(1/2) needs f ≥ 0, asin needs −1 ≤ f ≤ 1); the default complex view reports the principal cuts and the side the value takes on them (log(−1) = iπ: from above; HPL on x > 1 and MPL letters on the path: read at + i0).
- `DomainInfo`: `conditions(provenance)`, `sets(kind)`, `mask()` (the conjunction of the known conditions, a predicate for `truth`, `evaluate_batch` or `codegen.compile`), `to_json()`, `notes`.
- Not recoverable: exclusions removed before the expression was built (x/x is 1, `together` cancels common factors). Values are always principal: crossing a cut never continues to another sheet.

## Examples

### Basic examples

```python
d = domain_info(sqrt(x) / log(x), real=True)
d
```
```text
= DomainInfo(3 entries: denominator, realLog, realPower)
```

```python
d.mask()
```
```text
= 0 <= x && 0 < x && 0 != log(x)
```

```python
[(e['kind'], to_text(e.get('condition', e.get('set')))) for e in domain_info(log(x))]
```
```text
= [('undefined', '0 != x'), ('cut', 'eq(0, im(x)) && re(x) < 0')]
```

### Scope

```python
[(e['kind'], e['provenance']) for e in domain_info(piecewise([(0, le(x, 0))], default=log(x)), real=True)]
```
```text
= [('boundary', 'known'), ('realLog', 'candidate')]
```

```python
domain_info(hpl(x, 0, 1)).to_json()['entries'][1]['note']
```
```text
= on the cut x > 1 the value is read at x + i0 (the catalogue's side convention)
```

### Possible issues

```python
# a cancelled restriction is not recoverable:
len(domain_info(together((x**2 - 1)/(x - 1))))
```
```text
= 0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `real` | bool | `False` | False (default) reports domain restrictions, poles and branch cuts of the principal complex branches; True treats all variables as real and reports the real-domain conditions instead, such as f > 0 for log(f) or -1 <= f <= 1 for asin(f). |

## Related functions

[`evaluate_batch`](evaluate_batch.md) · [`function_catalogue`](function_catalogue.md) · [`piecewise`](piecewise.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
