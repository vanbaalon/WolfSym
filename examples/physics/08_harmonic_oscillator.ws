# The quantum harmonic oscillator, H = p^2/2 + x^2/2 (hbar = m = omega = 1), three ways:
# ladder-operator algebra, the position representation, and the power-series (Hermite) method.
# Run: wolfsymb run examples/physics/08_harmonic_oscillator.ws

"== Quantum harmonic oscillator =="
"-- 1. Algebra: [a, ad] = 1 and H = ad a + 1/2"
osc := algebra(list(ad, a), list(comm(a, ad) = 1))
Hh := ad a + 1/2
check(comm(Hh, a) = -a)
check(comm(Hh, ad) = ad)
"a lowers and ad raises the energy by one quantum: [N, ad^n] = n ad^n with N = ad a, so ad^n |0> has energy n + 1/2:"
check(table[n : 1 .. 6](comm(ad a, ad^n) - n ad^n) = 0)
check(table[n : 1 .. 6](comm(a, ad^n) - n ad^(n - 1)) = 0)
"Normal ordering: a^2 ad^2 = ad^2 a^2 + 4 ad a + 2"
check(a^2 ad^2 = ad^2 a^2 + 4 ad a + 2)

"-- 2. Position representation: a = (x + d/dx)/sqrt(2), ad = (x - d/dx)/sqrt(2)"
aop := op(f |-> (x f + diff[x](f))/sqrt(2))
adop := op(f |-> (x f - diff[x](f))/sqrt(2))
H := op(f |-> -diff[x, x](f)/2 + x^2 f/2)
check(apply(comm(aop, adop), g(x)) = g(x))
check(H(g(x)) = apply(adop aop, g(x)) + g(x)/2)
"The ground state satisfies the first-order equation a psi0 = 0; normalised with the Gaussian integral:"
psi0gen := dsolve(aop(psi(x)) = 0, psi(x))
psi0 := psi0gen /. first(solve(integrate[x : -inf .. inf](psi0gen^2) = 1, C1))
psi0
check(H(psi0) = psi0/2)
"Excited states psi_n = ad psi_(n-1)/sqrt(n):"
psin(n) := if(n = 0, psi0, simplify(adop(psin(n - 1))/sqrt(n)))
psin(3)
check(table[n : 0 .. 6](H(psin(n)) - (n + 1/2) psin(n)) = 0)
"Orthonormal, with <x^2> = n + 1/2 (virial theorem):"
check(table[m : 0 .. 4](table[n : 0 .. 4](integrate[x : -inf .. inf](psin(m) psin(n)) - if(m = n, 1, 0))) = 0)
check(table[n : 0 .. 5](integrate[x : -inf .. inf](x^2 psin(n)^2) - (n + 1/2)) = 0)

"-- 3. Series method: psi = h(x) exp(-x^2/2) turns H psi = En psi into Hermite's equation"
hEq := simplify((H(h(x) exp(-(x^2)/2)) - En h(x) exp(-(x^2)/2)) exp(x^2/2))
hEq
rec := powerRecurrence(hEq, h(x))
"For h = sum c_k x^k: c_(k+2)/c_k = -B(k)/A(k+2) with A, B the coefficients of x^(m-2), x^m:"
ratio := simplify(-(get(rec, 0) /. m -> k)/(get(rec, -2) /. m -> k + 2))
ratio
"c_(k+2)/c_k -> 2/k: h grows like exp(x^2) unless the series stops, which needs"
check(solveFor(get(rec, 0) /. m -> n = 0, En) = n + 1/2)
"The terminating series are the Hermite polynomials (Rodrigues' formula), psi_n = c H_n exp(-x^2/2):"
Herm(n) := simplify((-1)^n exp(x^2) diff(exp(-(x^2)), x, n))
Herm(4)
check(table[n : 1 .. 6](diff[x](simplify(psin(n)/(Herm(n) exp(-(x^2)/2))))) = 0)
check(table[n : 0 .. 6](hEq /. list(h(x) -> Herm(n), En -> n + 1/2)) = 0)
