# Schwarzschild black hole from the Einstein-Hilbert action (units G = c = 1).
# Run: wolfsymb run examples/physics/02_schwarzschild.ws

"== Schwarzschild solution from the Einstein-Hilbert action =="
"Static, spherically symmetric ansatz: ds^2 = -h(r) f(r)^2 dt^2 + dr^2/h(r) + r^2 (dth^2 + sin(th)^2 dph^2)."
coords := list(t, r, th, ph)
g := metric(diag(-h(r)*f(r)^2, 1/h(r), r^2, r^2*sin(th)^2), coords)

"Volume element and Ricci scalar of the ansatz:"
sqrtDet(g)
R := ricciScalar(g)

"Reduced Lagrangian sqrt(-g) R per unit solid angle (Weyl's method; symmetric criticality):"
L := simplify(sqrtDet(g) * R / sin(th))
L

"Euler-Lagrange equations for the two metric functions:"
Eh := simplify(eulerLagrange(L, h(r)))
Ef := simplify(eulerLagrange(L, f(r)))
Eh
Ef

"E_h = 0 forces f'(r) = 0: f is constant and is set to 1 by rescaling t."
check((Eh @ subst(f(r) -> 1)) = 0)
"With f = 1, E_f = 0 is a first-order equation for h:"
eqh := Ef @ subst(f(r) -> 1)
hsol := dsolve(eqh, h(r))
hsol

"The constant is fixed by the Newtonian limit g_tt = -(1 + 2 Phi) with Phi = -M/r:"
const := solve(coefficient(expand(hsol), r, -1) = -2*M, C1)
hS := hsol @ subst(const)
hS
check(hS = 1 - 2*M/r)

"== Checks on the full field equations =="
gS := metric(diag(-hS, 1/hS, r^2, r^2*sin(th)^2), coords)
"The Ricci tensor vanishes, so the vacuum Einstein equations G_ab = 0 hold:"
check(ricci(gS) = 0)
check(einstein(gS) = 0)

"Curvature invariant (Kretschmann scalar): finite at the horizon r = 2M, singular at r = 0."
K := kretschmann(gS)
K
check(K = 48*M^2/r^6)
check((K @ subst(r -> 2*M)) = 3/(4*M^4))

"The same solution directly from G_ab = 0 for the general static metric diag(-A, B, r^2, r^2 sin^2):"
G2 := einstein(metric(diag(-A(r), B(r), r^2, r^2*sin(th)^2), coords))
"G_tt involves only B:"
Bsol := dsolve(numerator(G2[0, 0]), B(r))
Bsol
"G_rr then gives A' / A = -B' / B:"
Asol := dsolve(numerator(G2[1, 1]) @ subst(B(r) -> Bsol), A(r))
Asol
"A B is constant (the constant is absorbed into t):"
check(diff[r](simplify(Asol * Bsol)) = 0)
