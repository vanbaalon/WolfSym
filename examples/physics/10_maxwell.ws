# Electrodynamics: Maxwell's equations from the action, gauge invariance, conservation laws and waves.
# Heaviside-Lorentz units, c = 1, metric diag(-1, 1, 1, 1), A_mu = (-phi, A), J^mu = (rho, j).
# Run: wolfsymb run examples/physics/10_maxwell.ws

"== Maxwell's equations from the action S = integral (-F_mn F^mn / 4 + J^m A_m) d^4x =="
X := list(t, x, y, z)
eta := diag(-1, 1, 1, 1)
A := list(A0(t, x, y, z), A1(t, x, y, z), A2(t, x, y, z), A3(t, x, y, z))
J := list(rho(t, x, y, z), j1(t, x, y, z), j2(t, x, y, z), j3(t, x, y, z))
F := table[m : 0 .. 3](table[n : 0 .. 3](diff(A[n], X[m]) - diff(A[m], X[n])))
Fup := table[m : 0 .. 3](table[n : 0 .. 3](eta[m, m]*eta[n, n]*F[m, n]))
Lag := -sum[m : 0 .. 3](sum[n : 0 .. 3](F[m, n]*Fup[m, n]))/4 + sum[m : 0 .. 3](J[m]*A[m])

"-- 1. Euler-Lagrange equations for the four components of A:"
EL := eulerLagrange(Lag, A0(t, x, y, z), A1(t, x, y, z), A2(t, x, y, z), A3(t, x, y, z))
"They are d_m F^mn + J^n = 0:"
check(EL = table[n : 0 .. 3](sum[m : 0 .. 3](diff(Fup[m, n], X[m])) + J[n]))

"-- 2. In terms of E_i = F_i0 and B_i = eps_ijk F_jk / 2:"
eps(i, j, k) := (i - j)*(j - k)*(k - i)/2
Ef := table[i : 1 .. 3](F[i, 0])
Bf := table[i : 1 .. 3](sum[j : 1 .. 3](sum[k : 1 .. 3](eps(i, j, k)*F[j, k]))/2)
div(V) := sum[i : 0 .. 2](diff(V[i], X[i + 1]))
curl(V) := table[i : 0 .. 2](sum[j : 0 .. 2](sum[k : 0 .. 2](eps(i, j, k)*diff(V[k], X[j + 1]))))
jv := list(J[1], J[2], J[3])
"Gauss's law, div E = rho:"
check(EL[0] = rho(t, x, y, z) - div(Ef))
"Ampere-Maxwell law, curl B = j + dE/dt:"
check(table[i : 0 .. 2](EL[i + 1]) = jv + diff[t](Ef) - curl(Bf))
"The homogeneous equations hold identically because F = dA:"
check(div(Bf) = 0)
check(curl(Ef) + diff[t](Bf) = 0)
"and the Lagrangian density of the field is (E^2 - B^2)/2:"
check(-sum[m : 0 .. 3](sum[n : 0 .. 3](F[m, n]*Fup[m, n]))/4 = (sum[i : 0 .. 2](Ef[i]^2) - sum[i : 0 .. 2](Bf[i]^2))/2)

"-- 3. Gauge invariance: A_m -> A_m + d_m chi leaves F unchanged"
gauge := list(A0(t, x, y, z) -> A0(t, x, y, z) + diff[t](chi(t, x, y, z)), A1(t, x, y, z) -> A1(t, x, y, z) + diff[x](chi(t, x, y, z)), A2(t, x, y, z) -> A2(t, x, y, z) + diff[y](chi(t, x, y, z)), A3(t, x, y, z) -> A3(t, x, y, z) + diff[z](chi(t, x, y, z)))
check((F @ subst(gauge)) = F)
"-- 4. Charge conservation follows from the field equations: d_n d_m F^mn = 0 identically, so d_n J^n = 0:"
check(sum[n : 0 .. 3](sum[m : 0 .. 3](diff(diff(Fup[m, n], X[m]), X[n]))) = 0)

"-- 5. In Lorenz gauge d_m A^m = 0 the equations become wave equations, box A^n = -J^n:"
Aup := table[m : 0 .. 3](eta[m, m]*A[m])
box(f) := sum[m : 0 .. 3](eta[m, m]*diff(f, X[m], 2))
divA := sum[m : 0 .. 3](diff(Aup[m], X[m]))
check(table[n : 0 .. 3](sum[m : 0 .. 3](diff(Fup[m, n], X[m]))) = table[n : 0 .. 3](box(Aup[n]) - eta[n, n]*diff(divA, X[n])))

"-- 6. Plane waves in vacuum: A = (0, cos(kz z - w t), 0, 0) (transverse, so the Lorenz condition holds):"
wave := list(A0(t, x, y, z) -> 0, A1(t, x, y, z) -> cos(kz*z - w*t), A2(t, x, y, z) -> 0, A3(t, x, y, z) -> 0)
ELwave := simplify(EL @ subst(wave) @ subst(rho(t, x, y, z) -> 0, j1(t, x, y, z) -> 0, j2(t, x, y, z) -> 0, j3(t, x, y, z) -> 0))
ELwave
"Only the x component is nonzero; divided by the cosine it is the dispersion relation, solved by w = +-kz (light travels at c = 1):"
dispersion := simplify(ELwave[1] / cos(kz*z - w*t))
dispersion
solve(dispersion = 0, w)
check((ELwave @ subst(w -> kz)) = 0)
"E and B are transverse, orthogonal and of equal magnitude:"
Ew := simplify(Ef @ subst(wave) @ subst(w -> kz))
Bw := simplify(Bf @ subst(wave) @ subst(w -> kz))
Ew
Bw
check(sum[i : 0 .. 2](Ew[i]*Bw[i]) = 0)
check(sum[i : 0 .. 2](Ew[i]^2) = sum[i : 0 .. 2](Bw[i]^2))

"-- 7. Poynting's theorem: with u = (E^2 + B^2)/2 and S = E x B, du/dt + div S = -j.E,"
"where j is given by the Ampere-Maxwell law (Gauss's law is not needed):"
u := (sum[i : 0 .. 2](Ef[i]^2) + sum[i : 0 .. 2](Bf[i]^2))/2
S := table[i : 0 .. 2](sum[j : 0 .. 2](sum[k : 0 .. 2](eps(i, j, k)*Ef[j]*Bf[k])))
jAmpere := curl(Bf) - diff[t](Ef)
check(diff[t](u) + div(S) = -sum[i : 0 .. 2](jAmpere[i]*Ef[i]))
