# Charged black hole: the Reissner-Nordstrom solution of the Einstein-Maxwell equations.
# Geometrized Gaussian units: G_ab = 8 pi T_ab, T_ab = (F_ac F_b^c - g_ab F_cd F^cd / 4) / (4 pi).
# Run: wolfsymb run examples/physics/03_reissner_nordstrom.ws

"== Reissner-Nordstrom black hole from the Einstein-Maxwell equations =="
X := list(t, r, th, ph)
gm := metric(diag(-h(r)*f(r)^2, 1/h(r), r^2, r^2*sin(th)^2), X)
gl := components(gm)
gi := inverse(gl)
"Static electric potential A = At(r) dt; field strength F_ab = d_a A_b - d_b A_a:"
A := list(At(r), 0, 0, 0)
F := table[i : 0 .. 3](table[j : 0 .. 3](diff(A[j], X[i]) - diff(A[i], X[j])))
Fup := table[i : 0 .. 3](table[j : 0 .. 3](sum[k : 0 .. 3](sum[l : 0 .. 3](gi[i, k] * gi[j, l] * F[k, l]))))

"-- Maxwell's equations d_a (sqrt(-g) F^ab) = 0 (sqrt(-g) = f r^2 sin(th)):"
maxwell := table[j : 0 .. 3](sum[i : 0 .. 3](diff(sqrtDet(gm) * Fup[i, j], X[i])))
maxwell
"Only the t component is nontrivial. Gauss's law fixes the charge Q: E_r = Q/r^2 at large r (f = 1)."

"-- Stress tensor and Einstein tensor (mixed components T^a_b):"
F2 := sum[i : 0 .. 3](sum[j : 0 .. 3](F[i, j] * Fup[i, j]))
T := table[i : 0 .. 3](table[j : 0 .. 3](simplify((sum[k : 0 .. 3](sum[l : 0 .. 3](F[i, k] * F[j, l] * gi[k, l])) - gl[i, j] * F2 / 4) / (4*pi))))
G := einstein(gm)
mixed(M2, ginv, i, j) := simplify(sum[k : 0 .. 3](ginv[i, k] * M2[k, j]))
"G^t_t - G^r_r is proportional to f'(r), and for a radial electric field T^t_t = T^r_r:"
check(simplify(mixed(T, gi, 0, 0) - mixed(T, gi, 1, 1)) = 0)
simplify(mixed(G, gi, 0, 0) - mixed(G, gi, 1, 1))
"so f is constant (f = 1 after rescaling t)."
gm1 := metric(diag(-h(r), 1/h(r), r^2, r^2*sin(th)^2), X)
gi1 := inverse(components(gm1))

"Maxwell's equation now reads (r^2 At')' = 0:"
maxwell1 := maxwell[0] @ subst(f(r) -> 1)
Atsol := dsolve(maxwell1, At(r))
Atsol
"Choosing At = Q/r (the radial field is E = -d_r At = Q/r^2):"
At1 := Q/r
check((maxwell1 @ subst(At(r) -> At1)) = 0)

"-- Einstein's equation G^t_t = 8 pi T^t_t is a first-order linear equation for h:"
T1 := T @ subst(f(r) -> 1, At(r) -> At1)
G1 := einstein(gm1)
eq := simplify(mixed(G1, gi1, 0, 0) - 8*pi*mixed(T1, gi1, 0, 0))
eq
hsol := dsolve(eq, h(r))
hsol
"Matching the Newtonian limit (coefficient of 1/r equal to -2M):"
hRN := hsol @ subst(solve(coefficient(expand(hsol), r, -1) = -2*M, C1))
hRN
check(hRN = 1 - 2*M/r + Q^2/r^2)

"-- All Einstein-Maxwell equations hold for the solution:"
gRN := metric(diag(-hRN, 1/hRN, r^2, r^2*sin(th)^2), X)
TRN := T1 @ subst(h(r) -> hRN)
check(simplify(einstein(gRN) - 8*pi*TRN) = 0)
"The trace of the Maxwell stress tensor vanishes, so R = 0 although R_ab != 0:"
check(ricciScalar(gRN) = 0)
"Horizons at h = 0: r = M +- sqrt(M^2 - Q^2):"
horizons := solve(numerator(hRN) = 0, r)
horizons
check(map(s |-> hRN @ subst(s), horizons) = 0)
"Kretschmann scalar:"
kretschmann(gRN)
check(kretschmann(gRN) = 8*(6*M^2*r^2 - 12*M*Q^2*r + 7*Q^4)/r^8)
