# The hydrogen atom from the Schrodinger equation (atomic units hbar = m = e = 1).
# Run: wolfsymb run examples/physics/06_hydrogen_schrodinger.ws

"== Hydrogen atom: separation of variables and the power-series solution =="
flat := metric(diag(1, r^2, r^2 sin(th)^2), list(r, th, ph))
"Laplacian in spherical coordinates, from the flat metric:"
laplacian(flat, psi(r, th, ph))
H := op(f |-> -laplacian(flat, f)/2 - f/r)

"-- Separation psi = R(r) Y(th, ph): r^2 (H - En) psi / psi splits into a radial and an angular part:"
sep := simplify(r^2 (H(R(r) Y(th, ph)) - En R(r) Y(th, ph)) / (R(r) Y(th, ph)))
check(diff[r, th](sep) = 0)
check(diff[r, ph](sep) = 0)
"The angular part is L^2 Y/(2 Y) with L^2 Y = l(l+1) Y (spherical harmonics, see 09_angular_momentum.ws)."
radialEq := simplify((sep /. Y(th, ph) -> 1) + l (l + 1)/2) R(r)/r^2
"With u = r R, a one-dimensional problem with the effective potential l(l+1)/(2 r^2) - 1/r:"
uEq := simplify(r radialEq /. R(r) -> u(r)/r)
check(uEq = -u''(r)/2 + (l (l + 1)/(2 r^2) - 1/r - En) u(r))

"-- Large r (bound state En = -kap^2/2): u'' = kap^2 u, so the normalisable solution decays as exp(-kap r):"
dsolve(u''(r) - kap^2 u(r), u(r))
"-- Small r: substituting u = r^m, the lowest power gives the indicial equation; the regular root is l + 1:"
rec := powerRecurrence(uEq, u(r))
solve(get(rec, -2) = 0, m)

"-- Factor out both behaviours, u = r^(l+1) exp(-kap r) v(r):"
vEq := simplify((uEq /. list(u(r) -> r^(l + 1) exp(-kap r) v(r), En -> -(kap^2)/2)) r^(-l) exp(kap r))
vEq
vrec := powerRecurrence(vEq, v(r))
"For v = sum a_k r^k: a_(k+1) c(k+1) + a_k d(k) = 0 with c, d the coefficients of r^(m-1), r^m:"
c(mm) := get(vrec, -1) /. m -> mm
d(mm) := get(vrec, 0) /. m -> mm
ratio := simplify(-d(k)/c(k + 1))
ratio
"a_(k+1)/a_k -> 2 kap/k: the series grows like exp(2 kap r) unless it terminates;"
check(lim[k -> inf](k ratio) = 2 kap)
"it terminates after k = nr exactly when d(nr) = 0:"
kapn := solveFor(d(nr) = 0, kap)
kapn
"so kap = 1/n with n = nr + l + 1, and En = -1/(2 n^2):"
check(-(kap^2)/2 /. kap -> 1/n = -1/(2 n^2))

"-- Radial functions R_nl = r^l exp(-r/n) v(r), v the terminating series with a_0 = 1:"
vpoly(nn, ll) := sum[kk : 0 .. nn - ll - 1](product[j : 0 .. kk - 1](ratio /. list(k -> j, kap -> 1/nn, l -> ll)) r^kk)
Rnl(nn, ll) := r^ll exp(-r/nn) vpoly(nn, ll)
table[nn : 1 .. 3](Rnl(nn, 0))
"Each solves the radial equation with En = -1/(2 n^2):"
check(table[nn : 1 .. 4](table[ll : 0 .. nn - 1](radialEq /. list(R(r) -> Rnl(nn, ll), En -> -1/(2 nn^2), l -> ll))) = 0)
"and v is the associated Laguerre polynomial L^(2l+1)_(n-l-1)(2r/n) (Rodrigues' formula), up to a constant:"
Lag(nn, al, x) := x^(-al) exp(x)/factorial(nn) diff(exp(-x) x^(nn + al), x, nn)
check(diff[r](simplify(vpoly(4, 1)/(Lag(2, 3, z) /. z -> 2r/4))) = 0)
check(diff[r](simplify(vpoly(5, 2)/(Lag(2, 5, z) /. z -> 2r/5))) = 0)

"-- Full wavefunctions are eigenfunctions of H: psi_210 (En = -1/8) and psi_322 (En = -1/18):"
check(H(r exp(-r/2) cos(th)) = -1/8 r exp(-r/2) cos(th))
check(H(r^2 exp(-r/3) sin(th)^2 exp(2 I ph)) = -1/18 r^2 exp(-r/3) sin(th)^2 exp(2 I ph))

"-- Normalisation and expectation values <r> = (3 n^2 - l(l+1))/2, <1/r> = 1/n^2 (virial theorem):"
mean(w, nn, ll) := integrate[r : 0 .. inf](w r^2 Rnl(nn, ll)^2) / integrate[r : 0 .. inf](r^2 Rnl(nn, ll)^2)
check(mean(r, 1, 0) = 3/2)
check(table[nn : 1 .. 4](table[ll : 0 .. nn - 1](mean(r, nn, ll) - (3 nn^2 - ll (ll + 1))/2)) = 0)
check(table[nn : 1 .. 4](table[ll : 0 .. nn - 1](mean(1/r, nn, ll) - 1/nn^2)) = 0)

"-- Degeneracy: l = 0 .. n-1 and m = -l .. l give n^2 states:"
check(table[nn : 1 .. 6](sum[ll : 0 .. nn - 1](2 ll + 1)) = table[nn : 1 .. 6](nn^2))
