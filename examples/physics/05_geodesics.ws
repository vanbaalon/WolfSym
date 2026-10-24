# Orbits around a black hole: geodesics of the Schwarzschild metric, the perihelion precession
# of Mercury, the bending of light and the innermost stable circular orbit. Units G = c = 1.
# Run: wolfsymb run examples/physics/05_geodesics.ws

"== Geodesics of the Schwarzschild metric =="
f := 1 - 2*M/r
"Motion in the equatorial plane th = pi/2 (a totally geodesic surface): metric diag(-f, 1/f, r^2) in (t, r, ph)."
geq := metric(diag(-f, 1/f, r^2), list(t, r, ph))
curve := list(t(s), r(s), ph(s))
"Geodesic Lagrangian L = g_ab x'^a x'^b along the curve x(s):"
fs := f @ subst(r -> r(s))
Lg := -fs*diff[s](t(s))^2 + diff[s](r(s))^2/fs + r(s)^2*diff[s](ph(s))^2
"Its Euler-Lagrange equations are the geodesic equations, E_a = -2 g_ab (x''^b + Gamma^b_cd x'^c x'^d):"
geo := geodesics(geq, curve)
check(eulerLagrange(Lg, r(s)) = -2/fs * geo[1])
check(eulerLagrange(Lg, t(s)) = 2*fs * geo[0])
"t and ph are cyclic: the energy En = f t' and the angular momentum l = r^2 ph' are conserved:"
check(eulerLagrange(Lg, t(s)) = -diff[s](partial(Lg, diff[s](t(s)))))
check(eulerLagrange(Lg, ph(s)) = -diff[s](partial(Lg, diff[s](ph(s)))))
check(partial(Lg, diff[s](t(s))) = -2*fs*diff[s](t(s)))

"-- Orbit equation for u = 1/r as a function of ph (kappa = 1 for massive particles, 0 for light):"
"with t' = En/(1 - 2 M u), ph' = l u^2 and r' = (dr/dph) ph' = -l u'(ph), the normalisation L = -kappa reads"
norm := (Lg + kappa) @ subst(diff[s](t(s)) -> En/(1 - 2*M*u), diff[s](ph(s)) -> l*u^2, diff[s](r(s)) -> -l*U1, r(s) -> 1/u)
energy := simplify(norm * (1 - 2*M*u))
energy
"Differentiating with respect to ph (u -> u(ph)) and dividing by 2 l^2 u' gives the orbit equation:"
energyPh := energy @ subst(U1 -> diff[ph](u(ph)), u -> u(ph))
orbit := simplify(diff[ph](energyPh) / (2*l^2*diff[ph](u(ph))))
orbit
check(orbit = diff[ph, ph](u(ph)) + u(ph) - kappa*M/l^2 - 3*M*u(ph)^2)
"The last term, 3 M u^2, is the correction to Newtonian gravity."

"-- Perihelion precession: expand in the small correction, u = u0 + u1"
u0gen := dsolve(diff[ph, ph](u(ph)) + u(ph) - M/l^2, u(ph))
u0gen
"Newtonian ellipse with eccentricity e (perihelion at ph = 0):"
u0 := u0gen @ subst(C1 -> e*M/l^2, C2 -> 0)
u1gen := dsolve(diff[ph, ph](u(ph)) + u(ph) - 3*M*u0^2, u(ph))
u1 := u1gen @ subst(C1 -> 0, C2 -> 0)
u1
"The secular term grows like ph sin(ph); its coefficient is 3 M^3 e / l^4:"
secular := coefficient(expand(u1), ph*sin(ph))
check(secular = 3*M^3*e/l^4)
"u = (M/l^2)(1 + e cos(ph) + e (3 M^2/l^2) ph sin(ph)) = (M/l^2)(1 + e cos((1 - 3 M^2/l^2) ph)) to this order,"
"so the perihelion advances by 2 pi * 3 M^2/l^2 per orbit; with l^2 = M a (1 - e^2):"
dphi := 2*pi*secular/(e*M/l^2) @ subst(l -> sqrt(M*a*(1 - e^2)))
dphi
check(dphi = 6*pi*M/(a*(1 - e^2)))
"Mercury: M_sun = 1476.6 m (G M/c^2), a = 5.7909e10 m, e = 0.2056, 415.2 orbits per century; in arcseconds per century:"
mercury := dphi @ subst(M -> 14766/10, a -> 57909*10^6, e -> 2056/10000) * 4152/10 * 180*3600/pi
N(mercury)
check(mercury > 42)
check(mercury < 44)

"-- Bending of light (kappa = 0): straight line u0 = sin(ph)/b, then the correction"
v1gen := dsolve(diff[ph, ph](u(ph)) + u(ph) - 3*M*(sin(ph)/b)^2, u(ph))
uL := sin(ph)/b + (v1gen @ subst(C1 -> 0, C2 -> 0))
uL
"The ray comes from infinity (u = 0) near ph = 0 and returns to u = 0 near ph = pi + al;"
"to first order al = -u(pi)/u'(pi), and the total deflection is 2 al:"
al := -(uL @ subst(ph -> pi)) / (diff[ph](uL) @ subst(ph -> pi))
deflection := normal(series[M -> 0](2*al) @ need(order(1)))
deflection
check(deflection = 4*M/b)
"For the Sun (b = solar radius 6.957e8 m), in arcseconds:"
N(deflection @ subst(M -> 14766/10, b -> 6957*10^5) * 180*3600/pi)

"-- Circular orbits: effective potential V = f (1 + l^2/r^2); dV/dr = 0 gives l^2(r):"
V := f*(1 + l2/r^2)
l2circ := rhs(first(first(solve(diff[r](V) = 0, l2))))
l2circ
"The innermost stable circular orbit is where d^2V/dr^2 also vanishes:"
isco := solve(numerator(together(diff[r, r](V) @ subst(l2 -> l2circ))) = 0, r)
isco
check(isco = list(list(r -> 6*M)))
