# Schwarzschild black hole from the Einstein-Hilbert action (units G = c = 1).
# Run: wolfsymb run examples/physics/02_schwarzschild.ws

"== Schwarzschild solution from the Einstein-Hilbert action =="
"Static, spherically symmetric ansatz: ds^2 = -h(r) f(r)^2 dt^2 + dr^2/h(r) + r^2 (dth^2 + sin(th)^2 dph^2)."
coords := list(t, r, th, ph)
g := metric(diag(-h(r) f(r)^2, 1/h(r), r^2, r^2 sin(th)^2), coords)

"Volume element and reduced Lagrangian sqrt(-g) R per unit solid angle (Weyl's method):"
sqrtDet(g)
L := simplify(sqrtDet(g) ricciScalar(g) / sin(th))
L

"Euler-Lagrange equations for the two metric functions:"
Eh := simplify(eulerLagrange(L, h(r)))
Ef := simplify(eulerLagrange(L, f(r)))
Eh
Ef
"E_h = 0 forces f' = 0: f is constant and is set to 1 by rescaling t. Then E_f = 0 is first order in h:"
check(Eh /. f(r) -> 1 = 0)
hsol := dsolve(Ef /. f(r) -> 1, h(r))
hsol
"The constant is fixed by the Newtonian limit g_tt = -(1 + 2 Phi), Phi = -M/r:"
hS := hsol /. first(solve(coefficient(expand(hsol), r, -1) = -2 M, C1))
check(hS = 1 - 2 M/r)

"== Checks on the full field equations =="
gS := metric(diag(-hS, 1/hS, r^2, r^2 sin(th)^2), coords)
check(ricci(gS) = 0)
check(einstein(gS) = 0)
"Kretschmann scalar: finite at the horizon r = 2M, singular at r = 0."
K := kretschmann(gS)
check(K = 48 M^2/r^6)
check(K /. r -> 2 M = 3/(4 M^4))

"The same solution directly from G_ab = 0 for the general static metric diag(-A, B, r^2, r^2 sin^2):"
G2 := einstein(metric(diag(-A(r), B(r), r^2, r^2 sin(th)^2), coords))
Bsol := dsolve(numerator(G2[0, 0]), B(r))
Bsol
"G_rr then gives A'/A = -B'/B, so A B is constant (absorbed into t):"
Asol := dsolve(numerator(G2[1, 1]) /. B(r) -> Bsol, A(r))
Asol
check(diff[r](simplify(Asol Bsol)) = 0)
