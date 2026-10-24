"""Curvature of a metric given in components (coordinates and a matrix of expressions).

>>> t, r, th, ph, M = symbols("t r th ph M")
>>> f = 1 - 2*M/r
>>> g = Metric(diag(-f, 1/f, r**2, r**2*sin(th)**2), [t, r, th, ph])
>>> g.ricci_scalar()
0

Conventions (Misner, Thorne and Wheeler): Gamma^a_bc = 1/2 g^ad (d_b g_dc + d_c g_db - d_d g_bc),
R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb,
R_bd = R^a_bad, G_ab = R_ab - R g_ab / 2; a sphere of radius a has R = 2/a^2. Every component
is simplified (together, plus the trigonometric simplifier when sin or cos occur).
"""

from __future__ import annotations

from itertools import product

from ._core import Expr
from .api import _as_expr, diff, factor, number, sqrt, together
from .calculus import canonical as _canonical


def _trig_args(e):
    """The arguments u of sin(u), cos(u) and tan(u) in e."""
    out, seen, stack = [], set(), [e]
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call" and n.name in ("sin", "cos", "tan") and n.args[0] not in out:
            out.append(n.args[0])
        stack.extend(n.args)
    return out


def _reduce(p, gens, rels):
    """p with every generator power g^k reduced by g^2 = rel: g^(2j + i) -> rel^j g^i."""
    from .api import coefficients, expand
    p = expand(p)
    for g, rel in zip(gens, rels):
        cs = coefficients(p, g)
        p = expand(sum((c * rel ** (int(k) // 2) * g ** (int(k) % 2) for k, c in cs.items()), number(0)))
    return p


def simplify_full(e):
    """The canonical form of metric quantities: sin(u) and cos(u) of each argument are generators with
    sin^2 + cos^2 = 1 (reduced both ways, the smaller kept: r^2 sin(th)^2 stays as it is, Kerr's
    Kretschmann scalar becomes 62 leaves instead of 28279), then the rational canonical form."""
    from .api import cos, denominator, leaf_count, numerator, replace, sin, substitute, symbol, tan
    e = _as_expr(e)
    us = _trig_args(e)
    if not us:
        return _canonical(e)
    try:
        ss = [symbol(f"wsSin{k}") for k in range(len(us))]
        cc = [symbol(f"wsCos{k}") for k in range(len(us))]
        lifted = e
        for u, sv, cv in zip(us, ss, cc):
            lifted = replace(replace(replace(lifted, tan(u), sv / cv), sin(u), sv), cos(u), cv)
        if any(n in str(lifted) for n in ("sin(", "cos(", "tan(")):
            return _canonical(e)              # trigonometric functions of other forms: leave to canonical
        q = together(lifted)
        num, den = numerator(q), denominator(q)
        back = {**{sv: sin(u) for u, sv in zip(us, ss)}, **{cv: cos(u) for u, cv in zip(us, cc)}}
        best = None
        for gens, rels in ((ss, [1 - c ** 2 for c in cc]), (cc, [1 - s_ ** 2 for s_ in ss])):
            r = together(_reduce(num, gens, rels) / _reduce(den, gens, rels))
            cand = substitute(r, back)
            if best is None or leaf_count(cand) < leaf_count(best):
                best = cand
        return best
    except UnsupportedDomainError:
        return _canonical(e)
from .errors import UnsupportedDomainError

__all__ = ["Metric", "diag", "matrix", "inverse"]


def diag(*entries):
    """The diagonal matrix (a list of rows) with the given entries."""
    n = len(entries)
    return [[_as_expr(entries[i]) if i == j else number(0) for j in range(n)] for i in range(n)]


def matrix(*rows):
    """A matrix from rows (lists of expressions)."""
    return [[_as_expr(x) for x in row] for row in rows]


def inverse(m):
    """The inverse of a square matrix of expressions (Gauss-Jordan elimination, entries brought
    to canonical rational form)."""
    n = len(m)
    if all(m[i][j] == 0 for i in range(n) for j in range(n) if i != j):
        return [[together(1 / m[i][i]) if i == j else number(0) for j in range(n)] for i in range(n)]
    from .calculus import lift_radicals, symbol_radicals
    entries = [m[i][j] for i in range(n) for j in range(n)]
    if symbol_radicals(entries):
        flat, lower = lift_radicals(entries)
        # radicals of symbols (c^(1/3)): eliminate in the rational lift, map the result back
        lifted = inverse([flat[i * n:(i + 1) * n] for i in range(n)])
        return [[simplify_full(lower(x)) for x in row] for row in lifted]
    a = [[_as_expr(m[i][j]) for j in range(n)] + [number(int(i == j)) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if simplify_full(a[r][col]) != 0), None)
        if piv is None:
            raise UnsupportedDomainError("inverse: the matrix is singular")
        a[col], a[piv] = a[piv], a[col]
        inv = 1 / a[col][col]
        a[col] = [together(x * inv) for x in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [together(x - f * y) for x, y in zip(a[r], a[col])]
    return [[simplify_full(x) for x in row[n:]] for row in a]


def _det(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    total = number(0)
    for j in range(n):
        if m[0][j] == 0:
            continue
        minor = [row[:j] + row[j + 1:] for row in m[1:]]
        total = total + (-1) ** j * m[0][j] * _det(minor)
    return together(total)


def _rank(T):
    r = 0
    while isinstance(T, list):
        r += 1
        T = T[0] if T else None
    return r


def _map_leaves(T, f):
    return [_map_leaves(x, f) for x in T] if isinstance(T, list) else f(T)


def _contract(T, slot, M, n):
    """Contract index `slot` of the nested list T with the n x n matrix M."""
    if slot == 0:
        return [_sum_scaled([(M[i][k], T[k]) for k in range(n) if M[i][k] != 0]) for i in range(n)]
    return [_contract(sub, slot - 1, M, n) for sub in T]


def _sum_scaled(pairs):
    """sum of c * T over (c, T) pairs, T nested lists or expressions of equal shape."""
    if not pairs:
        return number(0)
    first = pairs[0][1]
    if isinstance(first, list):
        return [_sum_scaled([(c, t[i]) for c, t in pairs]) for i in range(len(first))]
    total = number(0)
    for c, t in pairs:
        total = total + _as_expr(c) * _as_expr(t)
    return total


class Metric:
    """A metric g_ab(x) in the coordinates ``coords``; curvature tensors are computed on demand
    and cached. Components are nested lists indexed 0..n-1 in coordinate order."""

    def __init__(self, g, coords):
        self.g = [[_as_expr(x) for x in row] for row in g]
        self.coords = [_as_expr(c) for c in coords]
        self.n = len(self.coords)
        if len(self.g) != self.n or any(len(row) != self.n for row in self.g):
            raise UnsupportedDomainError("Metric: the matrix size must equal the number of coordinates")
        for i, j in product(range(self.n), repeat=2):
            if together(self.g[i][j] - self.g[j][i]) != 0:
                raise UnsupportedDomainError("Metric: the matrix is not symmetric")
        self._cache = {}

    def _cached(self, key, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    def __repr__(self):
        return f"Metric({self.g}, {self.coords})"

    # ------------------------------------------------------------ basic objects

    def inverse(self):
        return self._cached("inv", lambda: inverse(self.g))

    def det(self):
        return self._cached("det", lambda: simplify_full(_det(self.g)))

    def sqrt_det(self):
        """sqrt(|det g|), the positive square root taken factor by factor (squared factors
        come out; a factor sin(th)^2 gives sin(th), which assumes the factors are positive)."""
        def compute():
            d = factor(self.det())
            out, inside = number(1), number(1)
            for fac in (d.args if d.kind == "mul" else [d]):
                if fac.is_number():
                    out = out * sqrt(-fac if str(fac).startswith("-") else fac)
                elif fac.kind == "pow" and fac.args[1].is_number() and str(fac.args[1]).lstrip("-").isdigit():
                    k = int(str(fac.args[1]))
                    out = out * fac.args[0] ** (k // 2)
                    if k % 2:
                        inside = inside * fac.args[0]
                else:
                    inside = inside * fac
            # the overall sign of det for Lorentzian signature was absorbed in the numeric factor
            return simplify_full(out * sqrt(inside)) if inside != 1 else simplify_full(out)
        return self._cached("sqrtdet", compute)

    def christoffel(self):
        """Gamma[a][b][c] = Gamma^a_bc."""
        def compute():
            n, g, gi, x = self.n, self.g, self.inverse(), self.coords
            dg = [[[diff(g[i][j], x[k]) for k in range(n)] for j in range(n)] for i in range(n)]
            out = [[[number(0)] * n for _ in range(n)] for _ in range(n)]
            for a, b, c in product(range(n), repeat=3):
                if c < b:
                    out[a][b][c] = out[a][c][b]
                    continue
                s = number(0)
                for d in range(n):
                    if gi[a][d] != 0:
                        s = s + gi[a][d] * (dg[d][c][b] + dg[d][b][c] - dg[b][c][d])
                out[a][b][c] = simplify_full(s / 2)
            return out
        return self._cached("gamma", compute)

    def riemann(self):
        """R[a][b][c][d] = R^a_bcd."""
        def compute():
            n, G, x = self.n, self.christoffel(), self.coords
            out = [[[[number(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
            for a, b, c, d in product(range(n), repeat=4):
                if d <= c:
                    if d < c:
                        out[a][b][c][d] = -out[a][b][d][c]
                    continue
                s = diff(G[a][d][b], x[c]) - diff(G[a][c][b], x[d])
                for e in range(n):
                    s = s + G[a][c][e] * G[e][d][b] - G[a][d][e] * G[e][c][b]
                out[a][b][c][d] = simplify_full(s)
            return out
        return self._cached("riemann", compute)

    def ricci(self):
        """Ric[b][d] = R^a_bad."""
        def compute():
            n, R = self.n, self.riemann()
            out = [[number(0)] * n for _ in range(n)]
            for b, d in product(range(n), repeat=2):
                if d < b:
                    out[b][d] = out[d][b]
                    continue
                out[b][d] = simplify_full(sum((R[a][b][a][d] for a in range(n)), number(0)))
            return out
        return self._cached("ricci", compute)

    def ricci_scalar(self):
        def compute():
            n, Ric, gi = self.n, self.ricci(), self.inverse()
            return simplify_full(sum((gi[a][b] * Ric[a][b] for a, b in product(range(n), repeat=2) if gi[a][b] != 0),
                                     number(0)))
        return self._cached("scalar", compute)

    def einstein(self):
        """G[a][b] = R_ab - R g_ab / 2."""
        def compute():
            n, Ric, R, g = self.n, self.ricci(), self.ricci_scalar(), self.g
            return [[simplify_full(Ric[a][b] - R * g[a][b] / 2) for b in range(n)] for a in range(n)]
        return self._cached("einstein", compute)

    def riemann_lower(self):
        """R[a][b][c][d] = R_abcd = g_ae R^e_bcd."""
        def compute():
            n, R, g = self.n, self.riemann(), self.g
            return [[[[simplify_full(sum((g[a][e] * R[e][b][c][d] for e in range(n) if g[a][e] != 0), number(0)))
                       for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
        return self._cached("riemann_lower", compute)

    def kretschmann(self):
        """R_abcd R^abcd."""
        def compute():
            n, Rl, gi = self.n, self.riemann_lower(), self.inverse()
            diagonal = all(gi[i][j] == 0 for i in range(n) for j in range(n) if i != j)
            total = number(0)
            for a, b, c, d in product(range(n), repeat=4):
                if Rl[a][b][c][d] == 0:
                    continue
                if diagonal:
                    total = total + Rl[a][b][c][d] ** 2 * gi[a][a] * gi[b][b] * gi[c][c] * gi[d][d]
                    continue
                up = number(0)
                for p, q, r, s in product(range(n), repeat=4):
                    w = gi[a][p] * gi[b][q] * gi[c][r] * gi[d][s]
                    if w != 0:
                        up = up + w * Rl[p][q][r][s]
                total = total + Rl[a][b][c][d] * up
            return simplify_full(total)
        return self._cached("kretschmann", compute)

    # ------------------------------------------------------------ operators

    def laplacian(self, f):
        """The Laplace-Beltrami operator g^ab (d_a d_b f - Gamma^c_ab d_c f)."""
        f = _as_expr(f)
        n, gi, G, x = self.n, self.inverse(), self.christoffel(), self.coords
        total = number(0)
        for a, b in product(range(n), repeat=2):
            if gi[a][b] == 0:
                continue
            t = diff(diff(f, x[a]), x[b])
            for c in range(n):
                if G[c][a][b] != 0:
                    t = t - G[c][a][b] * diff(f, x[c])
            total = total + gi[a][b] * t
        return simplify_full(total)

    # ------------------------------------------------------------ components

    def _contract_slots(self, T, slots, M):
        """T with each index slot in `slots` contracted with the matrix M: T'[..i..] = M[i][k] T[..k..]."""
        rank = _rank(T)
        slots = list(range(rank)) if slots is None else [int(k) for k in slots]
        for k in slots:
            if not 0 <= k < rank:
                raise UnsupportedDomainError(f"index slot {k} out of range for a rank-{rank} array")
            T = _contract(T, k, M, self.n)
        return _map_leaves(T, simplify_full)

    def lower_index(self, T, slots=None):
        """T with the given index slots (0-based; all by default) lowered by g_ab."""
        return self._contract_slots(T, slots, self.g)

    def raise_index(self, T, slots=None):
        """T with the given index slots raised by g^ab."""
        return self._contract_slots(T, slots, self.inverse())

    def mixed(self, T):
        """T^a_b from T_ab: the first index raised."""
        return self.raise_index(T, [0])

    def change_coordinates(self, rules, new_coords):
        """The metric in new coordinates y: rules give the old coordinates x^a as functions of y,
        g'_mn = (dx^a/dy^m)(dx^b/dy^n) g_ab(x(y))."""
        old = {}
        for lhs, rhs in rules:
            old[_as_expr(lhs)] = _as_expr(rhs)
        missing = [c for c in self.coords if c not in old]
        if missing:
            raise UnsupportedDomainError(f"change_coordinates: no rule for {', '.join(map(str, missing))}")
        y = [_as_expr(c) for c in new_coords]
        from .api import substitute
        J = [[diff(old[xa], ym) for ym in y] for xa in self.coords]
        g = [[substitute(self.g[a][b], old) for b in range(self.n)] for a in range(self.n)]
        m = len(y)
        out = [[simplify_full(sum((J[a][i] * J[b][j] * g[a][b] for a in range(self.n) for b in range(self.n)
                                   if g[a][b] != 0), number(0)))
                for j in range(m)] for i in range(m)]
        return Metric(out, y)

    def geodesic_equations(self, curve):
        """The geodesic equations x''^a + Gamma^a_bc x'^b x'^c for the coordinate functions
        ``curve`` (applied functions of the parameter, e.g. [t(s), r(s), ...])."""
        from .calculus import substitute_function  # noqa: F401  (curve given as calls)
        from .api import substitute
        n, G = self.n, self.christoffel()
        s = curve[0].args[0]
        sub = dict(zip(self.coords, curve))
        vel = [diff(c, s) for c in curve]
        out = []
        for a in range(n):
            e = diff(curve[a], s, 2)
            for b, c in product(range(n), repeat=2):
                if G[a][b][c] != 0:
                    e = e + substitute(G[a][b][c], sub) * vel[b] * vel[c]
            out.append(e)
        return out
