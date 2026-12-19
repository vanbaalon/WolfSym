# Perturbative world-sheet saddles

Integrals over a world-sheet point u of products of log|u − z_i|², as they arise in the perturbative solution of a
σ-model around a flat-space saddle (L. F. Alday, arXiv:2612.28047, appendix B): vertices ∫ d²u/π |∂F|² with a cutoff at
the punctures, the Green's function ∫ d²v/π log|u − v|² ρ(v), and regular values at the punctures, with the results in
single-valued polylogarithms of the external point z.

## Free fields and products

- [`sv_mpl.sv_log`](sv_mpl.sv_log.md) — log|u − a|² = svmpl(u, a) + svmpl(a, 0), as a function of u with the letter a.
- [`sv_mpl.sv_product`](sv_mpl.sv_product.md) — the shuffle-reduced product of linear combinations of svmpl with arbitrary coefficients, collected in svmpl(z, w).
- [`sv_mpl.sv_weight`](sv_mpl.sv_weight.md) — {weight: part}: expand(expr) by transcendental weight.

## Vertices

- [`sv_mpl.sv_plane_integral_sv`](sv_mpl.sv_plane_integral_sv.md) — ∫_ℂ d²u/π expr(u; z) as a function of the external point z, in svmpl(z, w) with letters free of z.
- [`sv_mpl.sv_plane_integral`](sv_mpl.sv_plane_integral.md) — ∫_ℂ d²z/π expr, d²z = dRe z dIm z.

## Green's function and punctures

- [`sv_mpl.sv_convolve_log`](sv_mpl.sv_convolve_log.md) — ∫_ℂ d²v/π log|u − v|² ρ(v) as a single-valued function of u: the solution of ∂_u ∂_ū C = ρ.
- [`sv_mpl.sv_regular_value`](sv_mpl.sv_regular_value.md) — the constant term of expr at u = point with log|u − point|² → 0, in svmpl(z, w) with letters free of z.

## Constants with z in the letters

- [`sv_mpl.sv_fibration`](sv_mpl.sv_fibration.md) — every svmpl(x, a1, …, an) with x and the letters rational in z, such as svmpl(1, 0, 1, z/(z − 1)), in svmpl(z, w) with letters free of z.
- [`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md) — a single-valued combination of HPLs of z and z̄ (and of svhpl/svmpl heads of z, 1 − z, 1/z, … and their conjugates) as Σ c svhpl(z, w), read off from its holomorphic part.

## Tutorial

Punctures at 0, z, 1 (the fourth at infinity), G_ij the Gram matrix with G_12 = s, G_23 = t, G_13 = −s − t.

```python
from wolfsymb import parse, expand
from wolfsymb.sv_mpl import *

s, t = parse("s"), parse("t")
G = [[0, s, -s - t], [s, 0, t], [-s - t, t, 0]]
punctures = ["0", "z", "1"]
pairs = [(a, b) for a in range(3) for b in range(3) if a != b]

ell = [sv_log("u", p) for p in punctures]                 # log|u - z_i|^2; svmpl(u, z) alone is log|1 - u/z|^2
F = sum(G[a][b] * ell[a] * ell[b] for a, b in pairs) / 2

# the order g vertex with log(eps_i^2) = kappa_i at the punctures: W_3 of arXiv:2612.28047, eq. (2.14)
L0, L1 = parse("svmpl(z,0)"), parse("svmpl(z,1)")
kappa = {"0": L1 - L0, "z": L0 + L1, "1": L0 - L1}
W3 = sv_plane_integral_sv(sv_dz(F, "u") * sv_dzbar(F, "u") / 4, "u", "z", regularization="LogCutoff", log_radii=kappa)

# the first correction of the field, psi_k = int d^2v/pi log|u - v|^2 l_k(v) Q(v)
lv = [sv_log("v", p) for p in punctures]
Q = sum(G[a][b] * sv_dz(lv[a], "v") * sv_dzbar(lv[b], "v") for a, b in pairs) / 2
psi = [sv_convolve_log(lv[k] * Q, "v", "u") for k in range(3)]

# M = xi_0 . xi_1 and its regular values at the punctures (log|u - z_i|^2 -> 0)
M = sum(G[a][b] * ell[a] * psi[b] for a, b in pairs) / 2
Mi = [sv_regular_value(M, "u", p, external="z") for p in punctures]

sorted(sv_weight(W3)), [sorted(sv_weight(m)) for m in Mi]  # ([3], [[4], [4], [4]])
```

In Mathematica, with the large intermediate sums kept in the WolfSymb session:

```wolfram
ell = SVLog[u, #] & /@ {0, z, 1};
G = {{0, s, -s - t}, {s, 0, t}, {-s - t, t, 0}};
F = WSSVGPack[ell . G . ell/2];
L0 = SVG[{0}, z]; L1 = SVG[{1}, z];
W3 = Normal[WSSVGPlaneIntegralSV[WSSVGD[F, u] WSSVGDBar[F, u]/4, u, z, "Regularization" -> "LogCutoff",
  "LogCutoffRadii" -> <|0 -> L1 - L0, z -> L0 + L1, 1 -> L0 - L1|>]]
lv = ell /. u -> v;
Q = WSSVGPack[(WSSVGD[#, v] & /@ lv) . G . (WSSVGDBar[#, v] & /@ lv)/2];
psi = WSSVGConvolveLog[# Q, v, u] & /@ lv;
M = WSSVGProduct[ell . G . psi/2];
Mi = Normal[WSSVGRegularValue[M, u, #, "External" -> z]] & /@ {0, z, 1}
```
