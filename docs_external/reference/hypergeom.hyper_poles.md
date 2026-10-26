# hypergeom.hyper_poles

> `hypergeom.hyper_poles(F, wrt=c)`  
> the pole families of F in the parameter c; `.at(c0)` classifies a point as Regular, Removable, Pole(order) or Unknown.

*Module:* `wolfsymb.hypergeom`

## Details

- Generic statements carry `conditions` (e.g. an upper parameter in ℤ≤0 would cancel the pole); a terminating upper parameter removes poles beyond the degree; the regularized family is Regular everywhere.
- Simple poles report the residue in closed form: (−1)^K/(K!(K+1)!) ∏(a)_{K+1}/∏'(b)_{K+1} z^{K+1} pFq(a+K+1; b'+K+1, K+2; z).

## Examples

### Basic examples

```python
hyper_poles(F, wrt=c)
```
```text
= HyperPoles(2F1([a, b]; [c]; z) in c: [PoleFamily(c = 0, -1, -2, ..., order 1)])
```

```python
hyper_poles(F, wrt=c).at(0)
```
```text
= Pole(1), unless ['a ∈ ℤ≤0', 'b ∈ ℤ≤0']
```

```python
hyper_poles(F, wrt=c).at(0).residue
```
```text
= (a * b * z) * 2F1([a + 1, b + 1]; [2]; z)
```

### Scope

```python
hyper_poles(hyper_family([-2, b], [c], z), wrt=c).at(-3)
```
```text
= Regular, unless ['b ∈ ℤ≤0']
```

```python
hyper_poles(hyper_family([a, b], [c, c + 1], z), wrt=c).at(-2)
```
```text
= Pole(2), unless ['a ∈ ℤ≤0', 'b ∈ ℤ≤0']
```

```python
hyper_poles(hyper_family([c, b], [c], z), wrt=c).at(-1)
```
```text
= Removable, unless ['b ∈ ℤ≤0']
```

### Scripts

```ws
hyperPoles(hypergeometric2F1(a, b, c, z), c)
```
```text
HyperPoles(2F1([a, b]; [c]; z) in c: [PoleFamily(c = 0, -1, -2, ..., order 1)])
```

## Algorithms and credits

- Regularized families: DLMF 15.2.2, 15.2.3_5 (2F1~ at c = −m), 16.2.5; poles counted from the zeros of the
  Pochhammer factors of every series coefficient (terminating upper parameters cut the series).
- Resonant connection formulas: DLMF 15.8.4 (generic), 15.8.10 (c − a − b = m), 15.8.8 (a − b = m at ∞): the
  two parts are expanded in δ with Gamma/polygamma jets (the series engine) for a symbolic index and their
  negative orders shown to cancel after normalising Gamma arguments with integer offsets (HGE §6.2).
- Gauss's sum 2F1(a, b; c; 1) = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)) for Re(c − a − b) > 0 (DLMF 15.4.20).

## Related functions

[`hypergeom.hyper_laurent`](hypergeom.hyper_laurent.md) · [`hypergeom.hyper_parameter_limit`](hypergeom.hyper_parameter_limit.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
