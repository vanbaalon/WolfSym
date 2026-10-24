# The quantum harmonic oscillator, H = p^2/2 + x^2/2 (hbar = m = omega = 1), three ways:
# ladder-operator algebra, the position representation, and the power-series (Hermite) method.
# Run: wolfsymb run examples/physics/08_harmonic_oscillator.ws
# (FacetIR: unary minus binds to a primary, so the Gaussian is written exp(-(x^2)/2).)

"== Quantum harmonic oscillator =="
"-- 1. Algebra: [a, ad] = 1 and H = ad a + 1/2"
osc := algebra(list(ad, a), list(comm(a, ad) = 1))
Hh := ad*a + 1/2
check(comm(Hh, a) = -a)
check(comm(Hh, ad) = ad)
"a lowers and ad raises the energy by one quantum. With N = ad a, [N, ad^n] = n ad^n, so ad^n |0> has energy n + 1/2:"
check(table[n : 1 .. 6](comm(ad*a, ad^n) - n*ad^n) = 0)
check(table[n : 1 .. 6](comm(a, ad^n) - n*ad^(n - 1)) = 0)
"Normal ordering: a^2 ad^2 = ad^2 a^2 + 4 ad a + 2"
a^2*ad^2
check(a^2*ad^2 = ad^2*a^2 + 4*ad*a + 2)

"-- 2. Position representation: a = (x + d/dx)/sqrt(2), ad = (x - d/dx)/sqrt(2)"
aop(f) := (x*f + diff[x](f))/sqrt(2)
adop(f) := (x*f - diff[x](f))/sqrt(2)
H(f) := -diff[x, x](f)/2 + x^2*f/2
check(aop(adop(g(x))) - adop(aop(g(x))) = g(x))
check(H(g(x)) = adop(aop(g(x))) + g(x)/2)
"The ground state satisfies the first-order equation a psi0 = 0:"
psi0gen := dsolve(aop(psi(x)) = 0, psi(x))
psi0gen
"Normalisation with the Gaussian integral:"
integrate[x : -inf .. inf](psi0gen^2)
cnorm := solve(integrate[x : -inf .. inf](psi0gen^2) = 1, C1)
psi0 := psi0gen @ subst(first(cnorm))
psi0
check(H(psi0) = psi0/2)
"Excited states psi_n = ad psi_(n-1) / sqrt(n):"
psin(n) := if(n = 0, psi0, simplify(adop(psin(n - 1))/sqrt(n)))
psin(3)
check(table[n : 0 .. 6](H(psin(n)) - (n + 1/2)*psin(n)) = 0)
"They are orthonormal:"
check(table[m : 0 .. 4](table[n : 0 .. 4](integrate[x : -inf .. inf](psin(m)*psin(n)))) = table[m : 0 .. 4](table[n : 0 .. 4](if(m = n, 1, 0))))
"<x^2> = n + 1/2: potential and kinetic energy share the energy equally (virial theorem):"
check(table[n : 0 .. 5](integrate[x : -inf .. inf](x^2*psin(n)^2) - (n + 1/2)) = 0)

"-- 3. Series method: psi = h(x) exp(-x^2/2) turns H psi = En psi into Hermite's equation"
hEq := simplify((H(h(x)*exp(-(x^2)/2)) - En*h(x)*exp(-(x^2)/2)) * exp(x^2/2))
hEq
rec := powerRecurrence(hEq, h(x))
rec
"For h = sum c_k x^k: c_(k+2) A(k+2) + c_k B(k) = 0 with A the coefficient of x^(m-2) and B of x^m:"
ratio := simplify(-(get(rec, 0) @ subst(m -> k)) / (get(rec, -2) @ subst(m -> k + 2)))
ratio
"For large k, c_(k+2)/c_k -> 2/k: h grows like exp(x^2) unless the series stops, which needs"
quant := solve((get(rec, 0) @ subst(m -> n)) = 0, En)
quant
check(rhs(first(first(quant))) = n + 1/2)
"The terminating series are the Hermite polynomials (Rodrigues' formula), so psi_n = c H_n exp(-x^2/2):"
Herm(n) := simplify((-1)^n * exp(x^2) * diff(exp(-(x^2)), x, n))
Herm(4)
check(table[n : 1 .. 6](diff[x](simplify(psin(n) / (Herm(n)*exp(-(x^2)/2))))) = 0)
check(table[n : 0 .. 6](hEq @ subst(h(x) -> Herm(n), En -> n + 1/2)) = 0)
