# Cosmology: the Friedmann equations from the FLRW metric, and their classic solutions.
# Units G = c = 1. Run: wolfsymb run examples/physics/04_friedmann.ws

"== Friedmann-Lemaitre-Robertson-Walker cosmology =="
"ds^2 = -dt^2 + a(t)^2 (dr^2/(1 - k r^2) + r^2 dOmega^2), spatial curvature k."
X := list(t, r, th, ph)
gm := metric(diag(-1, a(t)^2/(1 - k r^2), a(t)^2 r^2, a(t)^2 r^2 sin(th)^2), X)
gi := inverse(components(gm))
G := einstein(gm)
"Mixed components G^a_b = g^ac G_cb (diagonal):"
Gm[a] := gi[a, c] G[c, a]
Gm := simplify(Gm)
Gm
check(Gm[2] = Gm[1])
check(Gm[3] = Gm[1])

"Perfect fluid at rest, T^a_b = diag(-rho, p, p, p), and a cosmological constant:"
"G^a_b + Lam delta^a_b = 8 pi T^a_b."
F1 := Gm[0] + Lam + 8 pi rho(t)
F2 := Gm[1] + Lam - 8 pi p(t)
"First Friedmann equation, H^2 = (a'/a)^2 = 8 pi rho/3 - k/a^2 + Lam/3:"
rhoF := solveFor(F1 = 0, rho(t))
check(rhoF = 3 ((a'(t)/a(t))^2 + k/a(t)^2 - Lam/3)/(8 pi))
"The second equation gives a''; with rho from the first it is a''/a = -4 pi (rho + 3 p)/3 + Lam/3:"
aDDot := solveFor(F2 = 0, a''(t))
check(aDDot/a(t) + 4 pi (rho(t) + 3 p(t))/3 - Lam/3 /. rho(t) -> rhoF = 0)

"-- Energy conservation follows from the two equations (the contracted Bianchi identity):"
continuity := diff[t](rhoF) + 3 a'(t)/a(t) (rhoF + p(t)) /. a''(t) -> (aDDot /. rho(t) -> rhoF)
check(simplify(continuity) = 0)

"-- Equation of state p = w rho: rho as a function of the scale factor A:"
rhoA := dsolve(rhoOfA'(A) + 3 (1 + w) rhoOfA(A)/A, rhoOfA(A))
rhoA
"Dust (w = 0) dilutes as A^-3, radiation (w = 1/3) as A^-4, vacuum energy (w = -1) stays constant."
check(rhoA /. w -> 0 = C1/A^3)
check(rhoA /. w -> 1/3 = C1/A^4)
check(rhoA /. w -> -1 = C1)

"-- Flat, matter-dominated universe: a'^2 = K/a (K = 8 pi rho0/3), solved by separation:"
amatter := dsolve(a'(t) - sqrt(K/a(t)), a(t))
amatter
"The big bang at t = -C1; with C1 = 0, a grows as t^(2/3):"
check(powerExpand(amatter /. C1 -> 0) = (9 K/4)^(1/3) t^(2/3))
"Radiation domination, a'^2 = K/a^2, gives a ~ t^(1/2); de Sitter (rho = 0, k = 0) exponential expansion:"
dsolve(a'(t) - sqrt(K)/a(t), a(t))
adS := dsolve(a'(t) - a(t) sqrt(Lam/3), a(t))
adS
check(F1 /. list(k -> 0, rho(t) -> 0, a(t) -> adS) = 0)

"-- Closed dust universe (k = 1): the cycloid a = Am (1 - cos(eta)), t = Am (eta - sin(eta))"
"solves a'^2 = 2 Am/a - 1 (da/dt = (da/deta)/(dt/deta)) and recollapses at t = 2 pi Am:"
aE := Am (1 - cos(eta))
tE := Am (eta - sin(eta))
check((diff[eta](aE)/diff[eta](tE))^2 = 2 Am/aE - 1)
check(tE /. eta -> 2 pi = 2 pi Am)

"-- Deceleration parameter q = -a a''/a'^2 for a flat universe with p = w rho and Lam = 0:"
q := simplify(-(a(t) aDDot/a'(t)^2) /. list(p(t) -> w rho(t), Lam -> 0, k -> 0) /. rho(t) -> (rhoF /. list(Lam -> 0, k -> 0)))
q
check(q = (1 + 3 w)/2)
