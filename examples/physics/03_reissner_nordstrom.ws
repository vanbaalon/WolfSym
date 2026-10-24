# Charged black hole: the Reissner-Nordstrom solution of the Einstein-Maxwell equations.
# Geometrized Gaussian units: G_ab = 8 pi T_ab, T_ab = (F_ac F_b^c - g_ab F_cd F^cd / 4) / (4 pi).
# Run: wolfsymb run examples/physics/03_reissner_nordstrom.ws

"== Reissner-Nordstrom black hole from the Einstein-Maxwell equations =="
X := list(t, r, th, ph)
gm := metric(diag(-h(r) f(r)^2, 1/h(r), r^2, r^2 sin(th)^2), X)
gl := components(gm)
gi := inverse(gl)
"Static electric potential A = At(r) dt; F_ab = d_a A_b - d_b A_a (repeated indices are summed):"
A := list(At(r), 0, 0, 0)
F[a, b] := diff(A[b], X[a]) - diff(A[a], X[b])
Fup[a, b] := gi[a, c] gi[b, d] F[c, d]

"-- Maxwell's equations d_a (sqrt(-g) F^ab) = 0 (sqrt(-g) = f r^2 sin(th)):"
maxwell[b] := diff(sqrtDet(gm) Fup[a, b], X[a])
maxwell
"Only the t component is nontrivial."

"-- Stress tensor and mixed components T^a_b, G^a_b:"
F2 := F[a, b] Fup[a, b]
T[a, b] := (F[a, c] F[b, d] gi[c, d] - gl[a, b] F2/4) / (4 pi)
"G^t_t - G^r_r is proportional to f', and for a radial electric field T^t_t = T^r_r:"
G := einstein(gm)
Tm[a] := gi[a, c] T[c, a]
Gm[a] := gi[a, c] G[c, a]
check(Tm[0] = Tm[1])
simplify(Gm[0] - Gm[1])
"so f is constant (f = 1 after rescaling t)."
gm1 := metric(diag(-h(r), 1/h(r), r^2, r^2 sin(th)^2), X)
gi1 := inverse(components(gm1))

"Maxwell's equation now reads (r^2 At')' = 0:"
maxwell1 := maxwell[0] /. f(r) -> 1
dsolve(maxwell1, At(r))
"Choosing At = Q/r (the radial field is E = -d_r At = Q/r^2):"
check(maxwell1 /. At(r) -> Q/r = 0)

"-- Einstein's equation G^t_t = 8 pi T^t_t is a first-order linear equation for h:"
T1 := T /. list(f(r) -> 1, At(r) -> Q/r)
G1 := einstein(gm1)
eq := simplify(gi1[0, c] (G1[c, 0] - 8 pi T1[c, 0]))
eq
hsol := dsolve(eq, h(r))
"Matching the Newtonian limit (coefficient of 1/r equal to -2M):"
hRN := hsol /. first(solve(coefficient(expand(hsol), r, -1) = -2 M, C1))
hRN
check(hRN = 1 - 2 M/r + Q^2/r^2)

"-- All Einstein-Maxwell equations hold for the solution:"
gRN := metric(diag(-hRN, 1/hRN, r^2, r^2 sin(th)^2), X)
check(einstein(gRN) - 8 pi (T1 /. h(r) -> hRN) = 0)
"The Maxwell stress tensor is traceless, so R = 0 although R_ab != 0:"
check(ricciScalar(gRN) = 0)
"Horizons at h = 0: r = M +- sqrt(M^2 - Q^2):"
horizons := solve(numerator(hRN) = 0, r)
horizons
check(map(s |-> hRN /. s, horizons) = 0)
check(kretschmann(gRN) = 8 (6 M^2 r^2 - 12 M Q^2 r + 7 Q^4)/r^8)
