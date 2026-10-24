# Angular momentum: the su(2) algebra, spherical harmonics and Legendre polynomials (hbar = 1).
# Run: wolfsymb run examples/physics/09_angular_momentum.ws

"== Angular momentum and spherical harmonics =="
"-- 1. L = r x p with p = -i grad, acting on an arbitrary F(x, y, z):"
X := list(x, y, z)
eps(i, j, k) := (i - j)*(j - k)*(k - i)/2
Lop(i, f) := sum[j : 0 .. 2](sum[k : 0 .. 2](eps(i, j, k) * X[j] * (-I)*diff(f, X[k])))
F := F(x, y, z)
Lop(2, F)
"[L_i, L_j] = i eps_ijk L_k:"
check(table[i : 0 .. 2](table[j : 0 .. 2](Lop(i, Lop(j, F)) - Lop(j, Lop(i, F)) - I*sum[k : 0 .. 2](eps(i, j, k)*Lop(k, F)))) = 0)
Lsq(f) := sum[i : 0 .. 2](Lop(i, Lop(i, f)))
"L^2 commutes with every component:"
check(table[i : 0 .. 2](Lsq(Lop(i, F)) - Lop(i, Lsq(F))) = 0)
"Ladder operators L+- = Lx +- i Ly: [Lz, L+-] = +- L+-, [L+, L-] = 2 Lz, L^2 = L- L+ + Lz^2 + Lz:"
Lp(f) := Lop(0, f) + I*Lop(1, f)
Lm(f) := Lop(0, f) - I*Lop(1, f)
check(Lop(2, Lp(F)) - Lp(Lop(2, F)) = Lp(F))
check(Lop(2, Lm(F)) - Lm(Lop(2, F)) = -Lm(F))
check(Lp(Lm(F)) - Lm(Lp(F)) = 2*Lop(2, F))
check(Lsq(F) = Lm(Lp(F)) + Lop(2, Lop(2, F)) + Lop(2, F))

"-- 2. In spherical coordinates L^2 = -(Laplacian of the unit sphere) and Lz = -i d/dph:"
sphere := metric(diag(1, sin(th)^2), list(th, ph))
L2s(f) := -laplacian(sphere, f)
Lzs(f) := -I*diff[ph](f)
L2s(Y(th, ph))
"Comparison with the Cartesian operators on functions of the direction (x = r sin(th) cos(ph), ...):"
toSph := list(x -> r*sin(th)*cos(ph), y -> r*sin(th)*sin(ph), z -> r*cos(th))
check(simplify(Lsq((x^2 - y^2)/(x^2 + y^2 + z^2)) @ subst(toSph)) = L2s(sin(th)^2*cos(2*ph)))
check(simplify(Lsq(x*z/(x^2 + y^2 + z^2)) @ subst(toSph)) = L2s(sin(th)*cos(th)*cos(ph)))
check(simplify(Lop(2, x*y/(x^2 + y^2 + z^2)) @ subst(toSph)) = Lzs(sin(th)^2*cos(ph)*sin(ph)))

"-- 3. Separation Y = Th(th) exp(i m ph) in L^2 Y = l(l+1) Y, then x = cos(th):"
eqTh := simplify((L2s(Th(th)*exp(I*m*ph)) - l*(l + 1)*Th(th)*exp(I*m*ph)) / exp(I*m*ph))
eqTh
legendreEq := simplify(eqTh @ subst(Th(th) -> P(cos(th))) @ subst(cos(th) -> x, sin(th) -> sqrt(1 - x^2)))
legendreEq
"the associated Legendre equation (1 - x^2) P'' - 2 x P' + (l(l+1) - m^2/(1 - x^2)) P = 0:"
check(legendreEq = -((1 - x^2)*diff[x, x](P(x)) - 2*x*diff[x](P(x)) + (l*(l + 1) - m^2/(1 - x^2))*P(x)))

"-- 4. m = 0: power series P = sum c_k x^k"
rec := powerRecurrence(legendreEq @ subst(m -> 0), P(x))
rec
ratio := simplify(-(get(rec, 0) @ subst(m -> k)) / (get(rec, -2) @ subst(m -> k + 2)))
ratio
"c_(k+2)/c_k -> 1: the series diverges at x = +-1 (the poles) unless it stops, at k = l:"
solve(numerator(ratio) = 0, k)
"so l is a non-negative integer. The terminating series are the Legendre polynomials (Rodrigues' formula):"
Leg(n) := diff((x^2 - 1)^n, x, n) / (2^n * factorial(n))
table[n : 0 .. 4](expand(Leg(n)))
check(table[n : 0 .. 6]((legendreEq @ subst(m -> 0, l -> n, P(x) -> Leg(n)))) = 0)
check(table[n : 0 .. 6](Leg(n) @ subst(x -> 1)) = table[n : 0 .. 6](1))
"Orthogonality on [-1, 1]:"
check(table[i : 0 .. 4](table[j : 0 .. 4](integrate[x : -1 .. 1](Leg(i)*Leg(j)))) = table[i : 0 .. 4](table[j : 0 .. 4](if(i = j, 2/(2*i + 1), 0))))

"-- 5. Spherical harmonics Y_lm ~ sin(th)^m (d^m Leg_l/dx^m)(cos th) exp(i m ph) for m >= 0:"
Ylm(ll, mm) := sin(th)^mm * (diff(Leg(ll), x, mm) @ subst(x -> cos(th))) * exp(I*mm*ph)
Ylm(2, 1)
check(table[ll : 0 .. 4](table[mm : 0 .. ll](L2s(Ylm(ll, mm)) - ll*(ll + 1)*Ylm(ll, mm))) = 0)
check(table[ll : 0 .. 4](table[mm : 0 .. ll](Lzs(Ylm(ll, mm)) - mm*Ylm(ll, mm))) = 0)
"Normalisation over the sphere (area element sin(th)), e.g. Y_10 = sqrt(3/(4 pi)) cos(th):"
check(integrate[ph : 0 .. 2*pi](integrate[th : 0 .. pi](3/(4*pi)*cos(th)^2*sin(th))) = 1)
"Orthogonality of different l at m = 1:"
check(integrate[th : 0 .. pi](Ylm(2, 1)*(Ylm(3, 1) @ subst(ph -> -ph))*sin(th)) = 0)
"The raising operator L+ = exp(i ph)(d/dth + i cot(th) d/dph) maps Y_l,m to a multiple of Y_l,m+1:"
Lps(f) := exp(I*ph)*(diff[th](f) + I*cos(th)/sin(th)*diff[ph](f))
check(diff[th](simplify(Lps(Ylm(3, 1)) / Ylm(3, 2))) = 0)
check(Lps(Ylm(2, 2)) = 0)

"-- 6. Abstract su(2): [Jz, J+] = J+, [Jz, J-] = -J-, [J+, J-] = 2 Jz"
su2 := algebra(list(Jp, Jm, Jz), list(comm(Jz, Jp) = Jp, comm(Jz, Jm) = -Jm, comm(Jp, Jm) = 2*Jz))
Cas := Jz^2 + (Jp*Jm + Jm*Jp)/2
check(list(comm(Cas, Jp), comm(Cas, Jm), comm(Cas, Jz)) = 0)
"C = J- J+ + Jz^2 + Jz: on a highest-weight state (J+ v = 0, Jz v = j v) C = j(j+1);"
check(Cas = Jm*Jp + Jz^2 + Jz)
"and J- lowers Jz by one: Jz J-^k = J-^k (Jz - k), so the weights j, j-1, ..., -j give 2j + 1 states."
check(table[k : 1 .. 4](Jz*Jm^k - Jm^k*(Jz - k)) = 0)
