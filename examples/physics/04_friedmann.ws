# Cosmology: the Friedmann equations from the FLRW metric, and their classic solutions.
# Units G = c = 1. Run: wolfsymb run examples/physics/04_friedmann.ws

"== Friedmann-Lemaitre-Robertson-Walker cosmology =="
"Homogeneous and isotropic metric with spatial curvature k: ds^2 = -dt^2 + a(t)^2 (dr^2/(1 - k r^2) + r^2 dOmega^2)."
X := list(t, r, th, ph)
gm := metric(diag(-1, a(t)^2/(1 - k*r^2), a(t)^2*r^2, a(t)^2*r^2*sin(th)^2), X)
gi := inverse(components(gm))
G := einstein(gm)
"Mixed components G^a_b = g^ac G_cb are diagonal; G^t_t and G^r_r:"
Gtt := simplify(gi[0, 0] * G[0, 0])
Grr := simplify(gi[1, 1] * G[1, 1])
Gtt
Grr
check(simplify(gi[2, 2] * G[2, 2]) = Grr)
check(simplify(gi[3, 3] * G[3, 3]) = Grr)

"Perfect fluid at rest, T^a_b = diag(-rho, p, p, p), and a cosmological constant:"
"G^a_b + Lam delta^a_b = 8 pi T^a_b."
F1 := Gtt + Lam + 8*pi*rho(t)
F2 := Grr + Lam - 8*pi*p(t)
"First Friedmann equation, H^2 = (a'/a)^2 = 8 pi rho/3 - k/a^2 + Lam/3:"
rhoF := rhs(first(first(solve(F1 = 0, rho(t)))))
check(rhoF = 3*((diff[t](a(t))/a(t))^2 + k/a(t)^2 - Lam/3)/(8*pi))
"Second equation solved for a'':"
aDDot := rhs(first(first(solve(F2 = 0, diff[t, t](a(t))))))
aDDot
"With rho from the first equation it is the acceleration equation a''/a = -4 pi (rho + 3 p)/3 + Lam/3:"
check((aDDot/a(t) + 4*pi*(rho(t) + 3*p(t))/3 - Lam/3) @ subst(rho(t) -> rhoF) = 0)

"-- Energy conservation follows from the two equations (the contracted Bianchi identity):"
"d/dt of the first equation, with a'' from the second, gives rho' + 3 (a'/a)(rho + p) = 0:"
continuity := (diff[t](rhoF) + 3*diff[t](a(t))/a(t)*(rhoF + p(t))) @ subst(diff[t, t](a(t)) -> aDDot @ subst(rho(t) -> rhoF))
check(simplify(continuity) = 0)

"-- Equation of state p = w rho: rho as a function of the scale factor A (rho' = drho/dA * A'):"
rhoA := dsolve(diff[A](rhoOfA(A)) + 3*(1 + w)*rhoOfA(A)/A, rhoOfA(A))
rhoA
"Dust (w = 0) dilutes as A^-3, radiation (w = 1/3) as A^-4, vacuum energy (w = -1) stays constant."
check(rhoA @ subst(w -> 0) = C1/A^3)
check(rhoA @ subst(w -> 1/3) = C1/A^4)
check(rhoA @ subst(w -> -1) = C1)

"-- Flat, matter-dominated universe: a'^2 = K/a with K = 8 pi rho0/3, solved by separation:"
amatter := dsolve(diff[t](a(t)) - sqrt(K/a(t)), a(t))
amatter
"The big bang at t = -C1; with C1 = 0, a grows as t^(2/3):"
check(powerExpand(amatter @ subst(C1 -> 0)) = (9*K/4)^(1/3) * t^(2/3))
"Radiation domination: a'^2 = K/a^2 gives a ~ t^(1/2):"
arad := dsolve(diff[t](a(t)) - sqrt(K)/a(t), a(t))
arad
"De Sitter: rho = 0, k = 0: a' = a sqrt(Lam/3), exponential expansion:"
adS := dsolve(diff[t](a(t)) - a(t)*sqrt(Lam/3), a(t))
adS
check(simplify((F1 @ subst(k -> 0, rho(t) -> 0, a(t) -> adS))) = 0)

"-- Closed dust universe (k = 1): the cycloid a = Am (1 - cos(eta)), t = Am (eta - sin(eta))"
"solves a'^2 = 2 Am/a - 1 (da/dt = (da/deta)/(dt/deta)):"
aE := Am*(1 - cos(eta))
tE := Am*(eta - sin(eta))
adot := diff[eta](aE) / diff[eta](tE)
check(simplify(adot^2 - (2*Am/aE - 1)) = 0)
"It recollapses at eta = 2 pi, after the time t = 2 pi Am; the maximum radius is 2 Am."
check((tE @ subst(eta -> 2*pi)) = 2*pi*Am)

"-- Deceleration parameter q = -a a''/a'^2 for a flat universe with p = w rho and Lam = 0:"
q := simplify(-(a(t)*aDDot/diff[t](a(t))^2) @ subst(p(t) -> w*rho(t), Lam -> 0, k -> 0, rho(t) -> rhoF @ subst(Lam -> 0, k -> 0)))
q
check(q = (1 + 3*w)/2)
