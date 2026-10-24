# Angular momentum: the su(2) algebra, spherical harmonics and Legendre polynomials (hbar = 1).
# Run: wolfsymb run examples/physics/09_angular_momentum.ws

"== Angular momentum and spherical harmonics =="
"-- 1. L = r x p with p = -i grad, as differential operators:"
X := list(x, y, z)
L(i) := op(f |-> sum[j : 0 .. 2](sum[k : 0 .. 2](epsilon(i, j, k) X[j] (-I) diff(f, X[k]))))
F := F(x, y, z)
apply(L(2), F)
check(table[i : 0 .. 2](table[j : 0 .. 2](apply(comm(L(i), L(j)) - I sum[k : 0 .. 2](epsilon(i, j, k) L(k)), F))) = 0)
Lsq := L(0)^2 + L(1)^2 + L(2)^2
"L^2 commutes with every component:"
check(table[i : 0 .. 2](apply(comm(Lsq, L(i)), F)) = 0)
"Ladder operators L+- = Lx +- i Ly: [Lz, L+-] = +- L+-, [L+, L-] = 2 Lz, L^2 = L- L+ + Lz^2 + Lz:"
Lp := L(0) + I L(1)
Lm := L(0) - I L(1)
check(apply(comm(L(2), Lp) - Lp, F) = 0)
check(apply(comm(L(2), Lm) + Lm, F) = 0)
check(apply(comm(Lp, Lm) - 2 L(2), F) = 0)
check(apply(Lsq - Lm Lp - L(2)^2 - L(2), F) = 0)

"-- 2. On the sphere L^2 = -(Laplacian of the unit sphere) and Lz = -i d/dph:"
sphere := metric(diag(1, sin(th)^2), list(th, ph))
L2s := op(f |-> -laplacian(sphere, f))
Lzs := op(f |-> -I diff[ph](f))
L2s(Y(th, ph))
"Comparison with the Cartesian operators on functions of the direction (x = r sin(th) cos(ph), ...):"
toSph := list(x -> r sin(th) cos(ph), y -> r sin(th) sin(ph), z -> r cos(th))
check(apply(Lsq, (x^2 - y^2)/(x^2 + y^2 + z^2)) /. toSph = L2s(sin(th)^2 cos(2 ph)))
check(apply(Lsq, x z/(x^2 + y^2 + z^2)) /. toSph = L2s(sin(th) cos(th) cos(ph)))
check(apply(L(2), x y/(x^2 + y^2 + z^2)) /. toSph = Lzs(sin(th)^2 cos(ph) sin(ph)))

"-- 3. Separation Y = Th(th) exp(i m ph) in L^2 Y = l(l+1) Y, then x = cos(th):"
eqTh := simplify((L2s(Th(th) exp(I m ph)) - l (l + 1) Th(th) exp(I m ph))/exp(I m ph))
legendreEq := simplify(eqTh /. Th(th) -> P(cos(th)) /. list(cos(th) -> x, sin(th) -> sqrt(1 - x^2)))
"the associated Legendre equation (1 - x^2) P'' - 2 x P' + (l(l+1) - m^2/(1 - x^2)) P = 0:"
check(legendreEq = -((1 - x^2) P''(x) - 2 x P'(x) + (l (l + 1) - m^2/(1 - x^2)) P(x)))

"-- 4. m = 0: power series P = sum c_k x^k"
rec := powerRecurrence(legendreEq /. m -> 0, P(x))
ratio := simplify(-(get(rec, 0) /. m -> k)/(get(rec, -2) /. m -> k + 2))
ratio
"c_(k+2)/c_k -> 1: the series diverges at the poles x = +-1 unless it stops, at k = l:"
solve(numerator(ratio) = 0, k)
"so l is a non-negative integer. The terminating series are the Legendre polynomials (Rodrigues):"
Leg(n) := diff((x^2 - 1)^n, x, n)/(2^n factorial(n))
table[n : 0 .. 4](expand(Leg(n)))
check(table[n : 0 .. 6](legendreEq /. list(m -> 0, l -> n, P(x) -> Leg(n))) = 0)
check(table[n : 0 .. 6](Leg(n) /. x -> 1) = table[n : 0 .. 6](1))
"Orthogonality on [-1, 1]:"
check(table[i : 0 .. 4](table[j : 0 .. 4](integrate[x : -1 .. 1](Leg(i) Leg(j)) - if(i = j, 2/(2 i + 1), 0))) = 0)

"-- 5. Spherical harmonics Y_lm ~ sin(th)^m (d^m Leg_l/dx^m)(cos th) exp(i m ph), m >= 0:"
Ylm(ll, mm) := sin(th)^mm (diff(Leg(ll), x, mm) /. x -> cos(th)) exp(I mm ph)
Ylm(2, 1)
check(table[ll : 0 .. 4](table[mm : 0 .. ll](L2s(Ylm(ll, mm)) - ll (ll + 1) Ylm(ll, mm))) = 0)
check(table[ll : 0 .. 4](table[mm : 0 .. ll](Lzs(Ylm(ll, mm)) - mm Ylm(ll, mm))) = 0)
"Normalisation over the sphere (area element sin(th)), e.g. Y_10 = sqrt(3/(4 pi)) cos(th), and orthogonality:"
check(integrate[ph : 0 .. 2 pi](integrate[th : 0 .. pi](3/(4 pi) cos(th)^2 sin(th))) = 1)
check(integrate[th : 0 .. pi](Ylm(2, 1) (Ylm(3, 1) /. ph -> -ph) sin(th)) = 0)
"The raising operator L+ = exp(i ph)(d/dth + i cot(th) d/dph) maps Y_l,m to a multiple of Y_l,m+1:"
Lps := op(f |-> exp(I ph) (diff[th](f) + I cos(th)/sin(th) diff[ph](f)))
check(diff[th](simplify(Lps(Ylm(3, 1))/Ylm(3, 2))) = 0)
check(Lps(Ylm(2, 2)) = 0)

"-- 6. Abstract su(2): [Jz, J+] = J+, [Jz, J-] = -J-, [J+, J-] = 2 Jz"
su2 := algebra(list(Jp, Jm, Jz), list(comm(Jz, Jp) = Jp, comm(Jz, Jm) = -Jm, comm(Jp, Jm) = 2 Jz))
Cas := Jz^2 + (Jp Jm + Jm Jp)/2
check(list(comm(Cas, Jp), comm(Cas, Jm), comm(Cas, Jz)) = 0)
"C = J- J+ + Jz^2 + Jz: on a highest-weight state (J+ v = 0, Jz v = j v) C = j(j+1);"
check(Cas = Jm Jp + Jz^2 + Jz)
"J- lowers Jz by one, Jz J-^k = J-^k (Jz - k), so the weights j, j-1, ..., -j give 2j + 1 states."
check(table[k : 1 .. 4](Jz Jm^k - Jm^k (Jz - k)) = 0)
