# feynman_de.balance

> `balance(P, x1, x2, x)`  
> the balance (1 − P) + k(x) P, k = (x − x2)/(x − x1), for a projector P; x1 or x2 may be "infinity".

*Module:* `wolfsymb.feynman_de`

## Details

- For P = u vᵀ/(v·u) with u a right eigenvector of the residue at x1 and v a left one at x2, the gauge shifts the eigenvalue of u at x1 by +1 and that of v at x2 by −1, and keeps the system Fuchsian.

## Examples

### Basic examples

```python
balance([[1, 0], [0, 0]], 0, 1, x)
```
```text
= [[(x - 1) / x, 0], [0, 1]]
```

```python
balance([[1, 0], [0, 0]], 0, 'infinity', x)
```
```text
= [[-1 / x, 0], [0, 1]]
```

## Algorithms and credits

- Canonical (ε-form) differential equations: J. M. Henn, *Multiloop integrals in dimensional regularization made
  simple*, [arXiv:1304.1806](https://arxiv.org/abs/1304.1806); *Lectures on differential equations for Feynman
  integrals*, [arXiv:1412.2296](https://arxiv.org/abs/1412.2296) (the one-loop box example).
- Reduction to ε-form: R. N. Lee, *Reducing differential equations for multiloop master integrals*,
  [arXiv:1411.0911](https://arxiv.org/abs/1411.0911) (the constant ε-factorising gauge implemented here);
  *Libra*, [arXiv:2012.00279](https://arxiv.org/abs/2012.00279); R. N. Lee, A. A. Pomeransky,
  [arXiv:1707.07856](https://arxiv.org/abs/1707.07856); *Fuchsia*, O. Gituliar, V. Magerya,
  [arXiv:1701.04269](https://arxiv.org/abs/1701.04269) (the balances, Fuchsification and normalisation follow Fuchsia's
  algorithm); *epsilon*, M. Prausa, [arXiv:1701.00725](https://arxiv.org/abs/1701.00725);
  *CANONICA*, C. Meyer, [arXiv:1611.01087](https://arxiv.org/abs/1611.01087), [arXiv:1705.06252](https://arxiv.org/abs/1705.06252).
- Certified numerical transport (implemented here on the Pfaffian kernel of the hypergeometric engine): M. Mezzarobba,
  *Rigorous multiple-precision evaluation of D-finite functions*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967),
  and *NumGfun*, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); FLINT/Arb ball arithmetic (F. Johansson).
- Other numerical approaches to Feynman DEs: F. Moriello, [arXiv:1907.13234](https://arxiv.org/abs/1907.13234); *DiffExp*,
  M. Hidding, [arXiv:2006.05510](https://arxiv.org/abs/2006.05510); *AMFlow*, X. Liu, Y.-Q. Ma,
  [arXiv:2201.11669](https://arxiv.org/abs/2201.11669); M. Mezzarobba, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).

## Related functions

[`feynman_de.normalize`](feynman_de.normalize.md) · [`feynman_de.gauge_transform`](feynman_de.gauge_transform.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
