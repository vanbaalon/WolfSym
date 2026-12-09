# feynman_de.solve_canonical

> `solve_canonical(A, x, eps, boundary, n)`  
> the solution of a canonical system ∂_x I = ε Σ M_i/(x − x_i) I through ε^n as Goncharov polylogarithms; boundary[k] is the regularised value of the ε^k part at x = 0.

*Module:* `wolfsymb.feynman_de`

## Details

- I^(k)(x) = Σ_{j≤k} Σ_{|w|=j} M_(w1)…M_(wj) G(x_(w1), …, x_(wj); x) c_(k−j) (the path-ordered exponential), with G(…; x) = mpl(x, …); words in the letters 0 and −1 become HPLs.

## Examples

### Basic examples

```python
solve_canonical([[eps/(x - 1)]], x, eps, [[1], [0], [0]], 2)
```
```text
= [eps^2 * hpl(x, 1, 1) + eps * log(1 - x) + 1]
```

```python
solve_canonical(box, x, eps, [[1, 1, 1], [0, 0, 0], [0, 0, 0]], 2)[2]
```
```text
= 5 * eps^2 * log(x)^2 / 2 + 5 * eps^2 * hpl(x, -1, -1) - 5 * eps^2 * hpl(x, -1, 0) - 5 * eps^2 * hpl(x, 0, -1) - 3 * eps * log(x) + 5 * eps * log(x + 1) + 1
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

[`feynman_de.epsilon_factor`](feynman_de.epsilon_factor.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
