# viz.appell_f1_slice

> `viz.appell_f1_slice(a, b1, b2, c)`  
> Appell F1 on a real (x, y) slice with the singular locus and the convergence square, and the complex x-plane at fixed y0.

*Module:* `wolfsymb.viz`

## Details

- Values by single sums of fast 2F1 values: Σ (a)_m (b1)_m/((c)_m m!) x^m 2F1(a+m, b2; c+m; y) where |x| ≤ |y| and |x| < 0.95, the symmetric sum in y where |y| < 0.95; blank elsewhere.

## Examples

### Basic examples

```python
doc = viz.appell_f1_slice(1/3, 1/2, 1/4, 3/2, resolution=15)
[p['name'] for p in doc.spec.to_dict()['panels']]
```
```text
= ['real slice', 'complex x-plane']
```

### Options

```python
viz.appell_f1_slice(1/3, 1/2, 1/4, 3/2, x=(-1.2, 1.2), y=(-1.2, 1.2), y0=0.3,
    resolution=11, component='abs', complex_x=(-1.5, 2.5), complex_y=(-1.5, 1.5),
    tol=1e-9, threads=1, title='F1', width=1000)
```
```text
= Figure(wolfsymb.visual/3, 1000×474, 8d98d6f99d0f)
```

### Scripts

```ws
w = appellF1Slice(1/3, 1/2, 2/7, 5/4)
```
```text
w = Figure(wolfsymb.visual/3, 1200×474, c754685bd6f5)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `'(-1.5, 1.5)'` | the x range of the real slice |
| `y` |  | `'(-1.5, 1.5)'` | the y range of the real slice |
| `y0` |  | `0.5` | the fixed y of the complex x-plane panel (\|y0\| < 1) |
| `resolution` |  | `41` | grid points per axis |
| `component` |  | `'re'` | the real-slice value shown: 're' (default), 'im' or 'abs' |
| `complex_x` |  | `'(-2.0, 3.0)'` | the real-part range of the complex x-plane |
| `complex_y` |  | `'(-2.0, 2.0)'` | the imaginary-part range of the complex x-plane |
| `tol` |  | `1e-10` | relative tolerance of the fast path's error estimate; points above it are recomputed by Arb (default 1e-10) |
| `threads` |  | `None` | worker threads of the fast path (None: automatic for large batches) |
| `title` |  | `None` | the figure title (None: generated from F) |
| `width` |  | `1200` | the figure width in pixels |

## Related functions

[`hypergeom.appell_f1`](hypergeom.appell_f1.md) · [`hypergeom.multi_eval`](hypergeom.multi_eval.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
