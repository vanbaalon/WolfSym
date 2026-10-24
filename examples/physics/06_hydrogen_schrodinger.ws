# The hydrogen atom from the Schrodinger equation (atomic units hbar = m = e = 1).
# Run: wolfsymb run examples/physics/06_hydrogen_schrodinger.ws
# (FacetIR: unary minus binds to a primary, so -kap^2 means (-kap)^2; write -(kap^2).)

"== Hydrogen atom: separation of variables and the power-series solution =="
X := list(r, th, ph)
flat := metric(diag(1, r^2, r^2*sin(th)^2), X)
"Laplacian in spherical coordinates, from the flat metric:"
laplacian(flat, psi(r, th, ph))
H(f) := -laplacian(flat, f)/2 - f/r

"-- Separation psi = R(r) Y(th, ph): r^2 (H - En) psi / psi splits into a radial and an angular part:"
sep := simplify(r^2*(H(R(r)*Y(th, ph)) - En*R(r)*Y(th, ph)) / (R(r)*Y(th, ph)))
check(diff[r](diff[th](sep)) = 0)
check(diff[r](diff[ph](sep)) = 0)
"The angular part is L^2 Y / (2 Y) with L^2 Y = l(l+1) Y (spherical harmonics, see 09_angular_momentum.ws)."
radialPart := sep @ subst(Y(th, ph) -> 1)
radialEq := simplify((radialPart + l*(l + 1)/2) * R(r) / r^2)
radialEq
"With u = r R the radial equation is a one-dimensional problem with the effective potential l(l+1)/(2r^2) - 1/r:"
uEq := simplify(radialEq @ subst(R(r) -> u(r)/r) * r)
uEq
check(uEq = -diff[r, r](u(r))/2 + (l*(l + 1)/(2*r^2) - 1/r - En)*u(r))

"-- Behaviour at large r (bound state En = -kap^2/2): u'' = kap^2 u"
dsolve(diff[r, r](u(r)) - kap^2*u(r), u(r))
"so the normalisable solution decays as exp(-kap r)."
"-- Behaviour at small r: substituting u = r^m, the lowest power gives the indicial equation"
rec := powerRecurrence(uEq, u(r))
rec
indicial := get(rec, -2)
solve(indicial = 0, m)
"The regular solution starts as r^(l+1)."

"-- Factor out both behaviours: u = r^(l+1) exp(-kap r) v(r)"
vEq := simplify(uEq @ subst(u(r) -> r^(l + 1)*exp(-kap*r)*v(r), En -> -(kap^2)/2) * r^(-l)*exp(kap*r))
vEq
vrec := powerRecurrence(vEq, v(r))
vrec
"For v = sum a_k r^k: a_(k+1) c(k+1) + a_k d(k) = 0 with c = coefficient of r^(m-1), d of r^m:"
c(mm) := get(vrec, -1) @ subst(m -> mm)
d(mm) := get(vrec, 0) @ subst(m -> mm)
ratio := simplify(-d(k)/c(k + 1))
ratio
"For large k, a_(k+1)/a_k -> 2 kap/k: the series grows like exp(2 kap r) unless it terminates."
check(lim[k -> inf](k*ratio) = 2*kap)
"It terminates after k = nr exactly when d(nr) = 0:"
quant := solve(d(nr) = 0, kap)
quant
"so kap = 1/n with the principal quantum number n = nr + l + 1, and the energies are"
EnLevel := -(kap^2)/2 @ subst(kap -> 1/n)
check(EnLevel = -1/(2*n^2))

"-- Radial functions R_nl = r^l exp(-r/n) v(r), v the terminating series with a_0 = 1:"
vpoly(nn, ll) := sum[kk : 0 .. nn - ll - 1](product[j : 0 .. kk - 1](ratio @ subst(k -> j, kap -> 1/nn, l -> ll)) * r^kk)
Rnl(nn, ll) := r^ll * exp(-r/nn) * vpoly(nn, ll)
Rnl(1, 0)
Rnl(2, 0)
Rnl(2, 1)
Rnl(3, 0)
"Each solves the radial equation with En = -1/(2 n^2):"
check(table[nn : 1 .. 4](table[ll : 0 .. nn - 1](radialEq @ subst(R(r) -> Rnl(nn, ll), En -> -1/(2*nn^2), l -> ll))) = 0)
"and v is the associated Laguerre polynomial L^(2l+1)_(n-l-1)(2r/n) (Rodrigues' formula), up to a constant:"
Lag(nn, al, x) := x^(-al) * exp(x) / factorial(nn) * diff(exp(-x)*x^(nn + al), x, nn)
check(diff[r](simplify(vpoly(4, 1) / (Lag(2, 3, z) @ subst(z -> 2*r/4)))) = 0)
check(diff[r](simplify(vpoly(5, 2) / (Lag(2, 5, z) @ subst(z -> 2*r/5)))) = 0)

"-- Full wavefunctions: psi_210 = r exp(-r/2) cos(th) is an eigenfunction of H with En = -1/8:"
check(H(r*exp(-r/2)*cos(th)) = -1/8 * r*exp(-r/2)*cos(th))
check(H(r^2*exp(-r/3)*sin(th)^2*exp(2*I*ph)) = -1/18 * r^2*exp(-r/3)*sin(th)^2*exp(2*I*ph))

"-- Normalisation and expectation values, <r> = (3 n^2 - l(l+1))/2:"
norm(nn, ll) := integrate[r : 0 .. inf](r^2 * Rnl(nn, ll)^2)
rmean(nn, ll) := integrate[r : 0 .. inf](r^3 * Rnl(nn, ll)^2) / norm(nn, ll)
norm(1, 0)
check(rmean(1, 0) = 3/2)
check(table[nn : 1 .. 4](table[ll : 0 .. nn - 1](rmean(nn, ll) - (3*nn^2 - ll*(ll + 1))/2)) = 0)
"<1/r> = 1/n^2, so <V> = -1/n^2 = 2 En (virial theorem):"
check(table[nn : 1 .. 4](table[ll : 0 .. nn - 1](integrate[r : 0 .. inf](r * Rnl(nn, ll)^2) / norm(nn, ll) - 1/nn^2)) = 0)

"-- Degeneracy: for each n, l = 0 .. n-1 and m = -l .. l give n^2 states:"
check(table[nn : 1 .. 6](sum[ll : 0 .. nn - 1](2*ll + 1)) = table[nn : 1 .. 6](nn^2))
