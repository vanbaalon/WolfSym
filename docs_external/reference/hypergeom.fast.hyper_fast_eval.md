# hypergeom.fast.hyper_fast_eval

> `hyper_fast_eval(expr, z_values)`  
> the fast path for a head with numeric parameters at the points z_values (the head's argument a symbol).

*Module:* `wolfsymb.hypergeom.fast`

## Details

- With `z_values` the head's argument must be a symbol; with z_values=None the argument must be numeric. Other options are passed to hyper_fast. Script name `hyperFast`.

## Examples

### Basic examples

```python
hyper_fast_eval(G, np.array([0.1, 0.2])).values
```
```text
= [1.01396401+0.j 1.02936647+0.j]
```

```python
hyper_fast_eval(hypergeometricU(rational(1, 3), rational(1, 2), 3), tol=1e-10).values
```
```text
= (0.6453007574620244+0j)
```

### Options

```python
hyper_fast_eval(G, z_values=[0.5j]).values
```
```text
= [0.98651656+0.06272349j]
```

### Scripts

```ws
hyperFast(hypergeometric2F1(1/3, 1/2, 5/4, 1/2))
hyperFast(hypergeometric2F1(1/3, 1/2, 5/4, z), {1/2, 2 + I, -3})
```
```text
1.088374844323589
{1.088374844323589, (0.9881941492270305+0.3506648427461494j), 0.8055889760823951}
```

## Related functions

[`hypergeom.fast.hyper_fast_function`](hypergeom.fast.hyper_fast_function.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
