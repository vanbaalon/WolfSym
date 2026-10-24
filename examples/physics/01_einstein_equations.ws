# Einstein's field equations from the Einstein-Hilbert action, in abstract indices.
# Run: wolfsymb run examples/physics/01_einstein_equations.ws

"== Varying the Einstein-Hilbert action S = integral sqrt(-g) R d^D x =="

"-- 1. Jacobi's formula: d det(g) = det(g) g^ab d g_ab (checked for a general symmetric 3x3 matrix)"
m := matrix(list(g11, g12, g13), list(g12, g22, g23), list(g13, g23, g33))
mi := inverse(m)
check(diff[g11](det(m)) = det(m) * mi[0, 0])
check(diff[g12](det(m)) = 2 * det(m) * mi[0, 1])
check(diff[g23](det(m)) = 2 * det(m) * mi[1, 2])
"so d sqrt(-g) = (1/2) sqrt(-g) g^ab d g_ab."
"-- 2. The inverse metric varies as d g^ab = -g^ac g^bd d g_cd:"
E12 := matrix(list(0, 1, 0), list(1, 0, 0), list(0, 0, 0))
check(diff[g12](mi) = -dot(dot(mi, E12), mi))
"hence d sqrt(-g) = -(1/2) sqrt(-g) g_ab d g^ab."

"-- 3. The Palatini identity d R_ab = nabla_c dG^c_ab - nabla_b dG^c_ac, proved in components for a"
"two-dimensional background diag(P, S) and an arbitrary symmetric perturbation h (all functions of x, y):"
X := list(x, y)
gEps := metric(matrix(list(P(x, y) + ep*h11(x, y), ep*h12(x, y)), list(ep*h12(x, y), S(x, y) + ep*h22(x, y))), X)
g0 := metric(diag(P(x, y), S(x, y)), X)
Gam := christoffel(g0)
dR := (diff[ep](ricci(gEps))) @ subst(ep -> 0)
dGam := (diff[ep](christoffel(gEps))) @ subst(ep -> 0)
"covariant derivative of the tensor dG^c_ab: nabla_d dG^c_ab = d_d dG^c_ab + G^c_de dG^e_ab - G^e_da dG^c_eb - G^e_db dG^c_ae"
covdG(dd, cc, aa, bb) := diff(dGam[cc, aa, bb], X[dd]) + sum[ee : 0 .. 1](Gam[cc, dd, ee]*dGam[ee, aa, bb] - Gam[ee, dd, aa]*dGam[cc, ee, bb] - Gam[ee, dd, bb]*dGam[cc, aa, ee])
palatini := table[aa : 0 .. 1](table[bb : 0 .. 1](sum[cc : 0 .. 1](covdG(cc, cc, aa, bb) - covdG(bb, cc, aa, cc))))
check(dR = palatini)

"-- 4. Abstract indices: dimension D, metric g, Riemann tensor with both Bianchi identities"
L := indexSpace("L", D)
indices(L, a, b, c, d, e, f, p, q)
g := metricTensor(L)
R := riemannTensor(L)
Ric(i, j, k) := R(k, i, -k, j)
"h^ab = d g^ab (symmetric) and the variation of the connection dG^c_ab (symmetric in a, b):"
h := tensorHead("h", list(L, L), symmetric(2))
dG := tensorHead("dG", list(L, L, L), symmetric(3, list(1, 2)))

"With the Palatini identity (section 3), g^ab d R_ab is a total divergence nabla_c V^c,"
"Contracted with g^ab it is a total divergence nabla_c V^c, V^c = g^ab dG^c_ab - g^cb dG^a_ab,"
"because the metric is covariantly constant:"
gdR := g(a, b) * (nabla(dG(c, -a, -b), -c) - nabla(dG(c, -a, -c), -b))
V := g(a, b) * dG(c, -a, -b) - g(c, b) * dG(a, -a, -b)
check(gdR = nabla(V, -c))

"d(sqrt(-g) g^ab R_ab) = sqrt(-g) [R_ab h^ab - (1/2) g_ab R h^ab + g^ab d R_ab]:"
Rs := Ric(e, f, q) * g(-e, -f)
variation := Ric(-a, -b, q) * h(a, b) - Rs * g(-a, -b) * h(a, b) / 2
"Dropping the divergence, the integrand is G_ab h^ab with the Einstein tensor"
G(i, j) := Ric(i, j, p) - g(i, j) * Ric(e, f, q) * g(-e, -f) / 2
check(variation = G(-a, -b) * h(a, b))
"so the field equations are G_ab = 8 pi G T_ab with T_ab = -(2/sqrt(-g)) dS_matter/dg^ab."

"-- 5. Consequences"
"Trace: g^ab G_ab = (1 - D/2) R; in vacuum (D != 2) R = 0 and therefore R_ab = 0."
check(G(a, b) * g(-a, -b) = (1 - D/2) * Ric(e, f, q) * g(-e, -f))
"Contracted Bianchi identity: nabla^a G_ab = 0, from the second Bianchi identity (tensorReduce):"
divG := nabla(Ric(-a, -b, p), a) - nabla(Ric(e, f, q) * g(-e, -f), -b) / 2
check(tensorReduce(divG) = 0)
"so the field equations imply nabla^a T_ab = 0 (local energy-momentum conservation)."

"-- 6. In four dimensions the Gauss-Bonnet term adds nothing to the field equations:"
"its variation, the Lanczos tensor, vanishes identically by the dimension-dependent identities."
L4 := indexSpace("L4", 4)
indices(L4, a4, b4, c4, d4, e4, f4, p4, q4, r4, s4)
R4 := riemannTensor(L4, "R4")
g4 := metricTensor(L4)
Ric4(i, j, k) := R4(k, i, -k, j)
H := R4(r4, s4, -r4, -s4) * Ric4(-a4, -b4, c4) - 2 * Ric4(-a4, -c4, d4) * Ric4(c4, -b4, e4) - 2 * R4(-a4, -c4, -b4, -d4) * Ric4(c4, d4, e4) + R4(-a4, -c4, -d4, -e4) * R4(-b4, c4, d4, e4) - g4(-a4, -b4) * (R4(p4, q4, -p4, -q4) * R4(r4, s4, -r4, -s4) - 4 * Ric4(-c4, -d4, e4) * Ric4(c4, d4, f4) + R4(c4, d4, e4, f4) * R4(-c4, -d4, -e4, -f4)) / 4
check(tensorReduce(H) = 0)
