"""Guide: a perturbative world-sheet saddle with single-valued polylogarithms (functions of wolfsymb.sv_mpl)."""

GUIDE = dict(
    name="worldsheet-saddle",
    title="Perturbative world-sheet saddles",
    summary="""
Integrals over a world-sheet point u of products of log|u − z_i|², as they arise in the perturbative solution of a
σ-model around a flat-space saddle (L. F. Alday, arXiv:2612.28047, appendix B): vertices ∫ d²u/π |∂F|² with a cutoff at
the punctures, the Green's function ∫ d²v/π log|u − v|² ρ(v), and regular values at the punctures, with the results in
single-valued polylogarithms of the external point z.
""",
    sections=[
        ("Free fields and products", ["sv_mpl.sv_log", "sv_mpl.sv_product", "sv_mpl.sv_weight"]),
        ("Vertices", ["sv_mpl.sv_plane_integral_sv", "sv_mpl.sv_plane_integral"]),
        ("Green's function and punctures", ["sv_mpl.sv_convolve_log", "sv_mpl.sv_regular_value"]),
        ("Constants with z in the letters", ["sv_mpl.sv_fibration", "hpl_algebra.sv_reduce"]),
    ],
    tutorial="""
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
""",
)
