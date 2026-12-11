# dirac.gamma_trace

> `gamma_trace(slots, momenta=(), D=symbol('D'), trace_norm=4, gamma5_scheme=None)`  
> tr(γ^{s1} … γ^{sn}) in D dimensions; slots are index names, momentum names (listed in momenta) or "5".

*Module:* `wolfsymb.dirac`

## Details

- `Pair(a, b)`: the metric g^{ab} for two indices, p^a for a momentum and an index, p·q for two momenta; arguments in canonical order. An odd number of γ gives 0; `trace_norm` is tr(1).
- An index in more than two slots is an error. D may be a number (`D=4`).
- γ5: `gamma5_scheme='NDR'` for traces with γ5 and at most four other γ (see the guide for the ε convention); otherwise E_CONVENTION_REQUIRED (no scheme) or E_UNSUPPORTED_DOMAIN.

## Examples

### Basic examples

```python
gamma_trace(['mu', 'nu'])
```
```text
= 4 * Pair(mu, nu)
```

```python
gamma_trace(['mu', 'a', 'mu', 'b'])
```
```text
= 8 * Pair(a, b) - 4 * D * Pair(a, b)
```

```python
gamma_trace(['p', 'q', 'p', 'q'], momenta=['p', 'q'])
```
```text
= 8 * Pair(p, q)^2 - 4 * Pair(p, p) * Pair(q, q)
```

```python
gamma_trace(['a', 'b', 'c', 'd', '5'], gamma5_scheme='NDR')
```
```text
= -4 * I * eps(a, b, c, d)
```

### Scope

```python
gamma_trace(['mu', 'nu', 'rho', 'mu', 'nu', 'rho'])
```
```text
= 24 * D^2 - 4 * D^3 - 16 * D
```

```python
gamma_trace(['mu', 'mu'], D=4)
```
```text
= 16
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `momenta` |  | `'()'` |  |
| `D` |  | `None` |  |
| `trace_norm` |  | `4` |  |
| `gamma5_scheme` |  | `None` |  |

## Errors

- `E_CONVENTION_REQUIRED`: γ5 without gamma5_scheme
- `E_UNSUPPORTED_DOMAIN`: an unsupported γ5 case

## Related functions

[`gammaTrace`](gammaTrace.md)

## Guides

[Dirac traces in D dimensions](guide-dirac.md)
