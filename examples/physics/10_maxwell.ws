# Electrodynamics: Maxwell's equations from the action, gauge invariance, conservation laws and waves.
# Heaviside-Lorentz units, c = 1, metric diag(-1, 1, 1, 1), A_mu = (-phi, A), J^mu = (rho, j).
# Run: wolfsymb run examples/physics/10_maxwell.ws

"== Maxwell's equations from the action S = integral (-F_mn F^mn/4 + J^m A_m) d^4x =="
X := list(t, x, y, z)
eta := diag(-1, 1, 1, 1)
A := list(A0(t, x, y, z), A1(t, x, y, z), A2(t, x, y, z), A3(t, x, y, z))
J := list(rho(t, x, y, z), j1(t, x, y, z), j2(t, x, y, z), j3(t, x, y, z))
"F_mn = d_m A_n - d_n A_m and F^mn (repeated indices are summed):"
F[m, n] := diff(A[n], X[m]) - diff(A[m], X[n])
Fup[m, n] := eta[m, a] eta[n, b] F[a, b]
Lag := -F[m, n] Fup[m, n]/4 + J[m] A[m]

"-- 1. The Euler-Lagrange equations for the four components of A are d_m F^mn + J^n = 0:"
EL := eulerLagrange(Lag, A0(t, x, y, z), A1(t, x, y, z), A2(t, x, y, z), A3(t, x, y, z))
divF[n] := diff(Fup[m, n], X[m])
check(EL = divF + J)

"-- 2. With E_i = F_i0 and B_i = eps_ijk F_jk/2 (spatial indices shifted to 0..2, X3 = (x, y, z)):"
X3 := list(x, y, z)
Ef[i : 3] := F[i + 1, 0]
Bf[i] := epsilon(i, j, k) F[j + 1, k + 1]/2
"Gauss's law div E = rho and the Ampere-Maxwell law curl B = j + dE/dt:"
check(EL[0] = rho(t, x, y, z) - diff(Ef[i], X3[i]))
curlB[i] := epsilon(i, j, k) diff(Bf[k], X3[j])
check(table[i : 0 .. 2](EL[i + 1]) = list(J[1], J[2], J[3]) + diff[t](Ef) - curlB)
"The homogeneous equations hold identically because F = dA:"
check(diff(Bf[i], X3[i]) = 0)
curlE[i] := epsilon(i, j, k) diff(Ef[k], X3[j])
check(curlE + diff[t](Bf) = 0)
"The field Lagrangian is (E^2 - B^2)/2:"
check(-F[m, n] Fup[m, n]/4 = (Ef[i] Ef[i] - Bf[i] Bf[i])/2)

"-- 3. Gauge invariance: A_m -> A_m + d_m chi leaves F unchanged"
gauge := table[m : 0 .. 3](A[m] -> A[m] + diff(chi(t, x, y, z), X[m]))
check(F /. gauge = F)
"-- 4. Charge conservation: d_n d_m F^mn = 0 identically, so the field equations force d_n J^n = 0:"
check(diff(divF[n], X[n]) = 0)

"-- 5. In Lorenz gauge d_m A^m = 0 the equations become wave equations, box A^n = -J^n:"
Aup[m] := eta[m, a] A[a]
check(divF = table[n : 0 .. 3](sum[m : 0 .. 3](eta[m, m] diff(Aup[n], X[m], 2)) - eta[n, n] diff(sum[m : 0 .. 3](diff(Aup[m], X[m])), X[n])))

"-- 6. Plane waves in vacuum: A = (0, cos(kz z - w t), 0, 0), transverse so the Lorenz condition holds:"
wave := list(A0(t, x, y, z) -> 0, A1(t, x, y, z) -> cos(kz z - w t), A2(t, x, y, z) -> 0, A3(t, x, y, z) -> 0)
vacuum := list(rho(t, x, y, z) -> 0, j1(t, x, y, z) -> 0, j2(t, x, y, z) -> 0, j3(t, x, y, z) -> 0)
ELwave := simplify(EL /. wave /. vacuum)
ELwave
"Divided by the cosine, the x component is the dispersion relation: w = +-kz (light moves at c = 1)."
dispersion := simplify(ELwave[1]/cos(kz z - w t))
solve(dispersion = 0, w)
check(ELwave /. w -> kz = 0)
"E and B are transverse, orthogonal and of equal magnitude:"
Ew := simplify(Ef /. wave /. w -> kz)
Bw := simplify(Bf /. wave /. w -> kz)
check(Ew[i] Bw[i] = 0)
check(Ew[i] Ew[i] = Bw[i] Bw[i])

"-- 7. Poynting's theorem: with u = (E^2 + B^2)/2 and S = E x B, du/dt + div S = -j.E, where j is"
"given by the Ampere-Maxwell law (Gauss's law is not needed):"
u := (Ef[i] Ef[i] + Bf[i] Bf[i])/2
S[i] := epsilon(i, j, k) Ef[j] Bf[k]
jA := curlB - diff[t](Ef)
check(diff[t](u) + diff(S[i], X3[i]) = -jA[i] Ef[i])
