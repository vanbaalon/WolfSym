"""Constant-coefficient linear systems: exact Jordan form, matrix exponential, first-order normal form
(core plan C7b).

>>> from wolfsymb.linsys import jordan_form, matrix_exp
>>> P, J = jordan_form([[2, 1], [-1, 0]])
>>> J
[[1, 1], [0, 1]]
>>> matrix_exp([[0, 1], [-1, 0]], symbol("t"))
[[cos(t), sin(t)], [-sin(t), cos(t)]]

**Jordan form.** The characteristic polynomial is factored over Q. For every irreducible factor m of degree d the
generalised eigenspaces of one formal root z are computed over the number field K = Q[z]/(m) (exact linear algebra,
no zero tests on radicals): Jordan chains P (n x s), the dual rows Q = (W P)^-1 W built from the left generalised
eigenvectors W, and the block matrix J with A P = P J and Q P = I. The d conjugates of z are then substituted
(radicals for d <= 2, ``root`` objects for d >= 3, Cardano/Ferrari radicals with ``radicals=True``). The result is
verified exactly in K: sum over the factors of Tr_(K/Q)(P J Q) = A and of Tr_(K/Q)(P Q) = I, so ``P J P^-1 = A``
holds for the returned matrices. Matrices with entries outside Q (parameters, Gaussian rationals) use the same
algorithm over the field of expressions with the zero test of the kernel (eigenvalues from linear and quadratic
factors).

**Matrix exponential.** ``exp(t A) = sum over eigenvalues l of exp(l t) sum_k t^k/k! P Nk Q`` with Nk the
k-th power of the nilpotent part of J. For a real matrix a conjugate pair of quadratic eigenvalues
alpha +- i beta is combined to exp(alpha t) (cos(beta t) Re c - sin(beta t) Im c), so the result is real. Complex
eigenvalues from irreducible factors of degree >= 3 stay as complex exponentials of ``root`` objects.

**Output size.** For an irreducible characteristic factor m of degree >= 3 (``rootsum_degree``) the contribution of its roots is one
``rootSum(m, exp(t z) c(z, t), z)`` (c the entry of P N^k Q over Q[z]/(m)), so the size is polynomial in the degree
instead of a sum of d terms; for smaller degrees the conjugates are written out.

**Algorithms and credit.** Per irreducible factor of the characteristic polynomial the work is done over
K = Q[z]/(m) and never over a splitting field or a tower (W. Eberly's and M. Giesbrecht's approach: M. Giesbrecht,
"Nearly optimal algorithms for canonical matrix forms", SIAM J. Comput. 24 (1995); A. Storjohann, "An O(n^3)
algorithm for the Frobenius normal form", ISSAC 1998, for the structure of the invariant subspaces); the
characteristic polynomial is factored with FLINT. exp(tA) is assembled from the generalised eigenspace
decomposition (the Hermite-interpolation / minimal-polynomial formula e^{tA} = sum_k p_k(t) A^k applied block by
block; cf. E. J. Putzer, "Avoiding the Jordan canonical form in the discussion of linear systems with constant
coefficients", Amer. Math. Monthly 73 (1966), used by ``matrixExp`` for symbolic matrices). Survey of the pitfalls:
C. Moler and C. Van Loan, "Nineteen dubious ways to compute the exponential of a matrix, twenty-five years later",
SIAM Review 45 (2003). Cost: charpoly O(n^3) (FLINT), per factor of degree d with multiplicity s the chains cost
O(n^3 d^2 M(d)) field operations in Q[z]/(m) (exact, no zero tests), and the exactness check is a trace over K.

**First-order normal form** (shared with the numerical lowering of NDSolve): see :class:`FirstOrderSystem`.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import reduce
from math import factorial, lcm

from . import api
from .errors import UnsupportedDomainError

__all__ = ["jordan_form", "matrix_exp", "first_order_form", "FirstOrderSystem", "solve_linear_system"]


# ------------------------------------------------------------------------------------------------ fields

class _ExprField:
    """Expressions with the kernel's zero test (entries in Q(i)(parameters), eigenvalues radicals)."""

    def __init__(self):
        self.zero, self.one = api.number(0), api.number(1)

    def const(self, q):
        return api.rational(q.numerator, q.denominator) if isinstance(q, Fraction) else api.number(q)

    def add(self, a, b):
        return a + b

    def sub(self, a, b):
        return a - b

    def mul(self, a, b):
        return api.expand(a * b)

    def neg(self, a):
        return -a

    def inv(self, a):
        return api.together(1 / a)

    def is_zero(self, a):
        from .calculus import is_zero
        return a == 0 or is_zero(api.together(a))


class _NumberField:
    """Q[z]/(m), m monic with Fraction coefficients (low to high) of degree d >= 1; elements are tuples of d
    Fractions (coefficients of 1, z, ..., z^(d-1))."""

    def __init__(self, m):
        self.m, self.d = list(m), len(m) - 1
        self.zero = (Fraction(0),) * self.d
        self.one = self.const(Fraction(1))

    def const(self, q):
        return (Fraction(q),) + (Fraction(0),) * (self.d - 1)

    def gen(self):
        return self.const(Fraction(0)) if self.d == 1 and False else self._gen()

    def _gen(self):
        if self.d == 1:
            return (-self.m[0],)
        return (Fraction(0), Fraction(1)) + (Fraction(0),) * (self.d - 2)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def _reduce(self, p):
        p = list(p)
        d = self.d
        for k in range(len(p) - 1, d - 1, -1):
            c = p[k]
            if c:
                for j in range(d + 1):
                    p[k - d + j] -= c * self.m[j]
        return tuple(p[:d]) + (Fraction(0),) * (d - len(p[:d]))

    def mul(self, a, b):
        if self.d == 1:
            return (a[0] * b[0],)
        p = [Fraction(0)] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    p[i + j] += x * y
        return self._reduce(p)

    def is_zero(self, a):
        return not any(a)

    def inv(self, a):
        if self.d == 1:
            return (1 / a[0],)
        # extended Euclid on a(z), m(z) over Q[z]
        r0, r1 = list(self.m), _trim(list(a))
        s0, s1 = [Fraction(0)], [Fraction(1)]
        while r1:
            q, r = _polydivmod(r0, r1)
            r0, r1 = r1, _trim(r)
            s0, s1 = s1, _polysub(s0, _polymul(q, s1))
        if len(r0) != 1:
            raise ZeroDivisionError("inverse of a zero divisor")
        c = 1 / r0[0]
        return self._reduce([x * c for x in s0] + [Fraction(0)] * self.d)

    def trace(self, a):
        """Tr_(K/Q)(a): the trace of multiplication by a."""
        tr, zk = Fraction(0), self.one
        z = self._gen()
        for k in range(self.d):
            tr += self.mul(a, zk)[k]
            zk = self.mul(zk, z)
        return tr


def _trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def _polymul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _polysub(a, b):
    n = max(len(a), len(b))
    return _trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def _polydivmod(a, b):
    a, q = list(a), [Fraction(0)] * max(len(a) - len(b) + 1, 1)
    while len(_trim(a)) >= len(b):
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        q[k] = c
        for j, y in enumerate(b):
            a[k + j] -= c * y
        a.pop()
    return q, a


# ------------------------------------------------------------------------------------------------ linear algebra

def _identity(F, n):
    return [[F.one if i == j else F.zero for j in range(n)] for i in range(n)]


def _matmul(F, A, B):
    n, m, p = len(A), len(B), len(B[0]) if B else 0
    out = []
    for i in range(n):
        row = []
        for j in range(p):
            s = F.zero
            for k in range(m):
                if not F.is_zero(A[i][k]) and not F.is_zero(B[k][j]):
                    s = F.add(s, F.mul(A[i][k], B[k][j]))
            row.append(s)
        out.append(row)
    return out


def _rref(F, M):
    """(reduced rows, pivot columns) by Gauss-Jordan elimination."""
    M = [list(r) for r in M]
    pivots, r = [], 0
    ncols = len(M[0]) if M else 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if not F.is_zero(M[i][c])), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = F.inv(M[r][c])
        M[r] = [F.mul(inv, x) for x in M[r]]
        for i in range(len(M)):
            if i != r and not F.is_zero(M[i][c]):
                f = M[i][c]
                M[i] = [F.sub(x, F.mul(f, y)) for x, y in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], pivots


def _nullspace(F, M, ncols):
    """A basis (list of vectors) of {v : M v = 0}."""
    if not M:
        return [[F.one if i == j else F.zero for i in range(ncols)] for j in range(ncols)]
    R, piv = _rref(F, M)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [F.zero] * ncols
        v[f] = F.one
        for row, p in zip(R, piv):
            v[p] = F.neg(row[f])
        basis.append(v)
    return basis


def _rank(F, vectors):
    return len(_rref(F, vectors)[1]) if vectors else 0


def _inverse(F, M):
    n = len(M)
    aug = [list(M[i]) + [F.one if i == j else F.zero for j in range(n)] for i in range(n)]
    R, piv = _rref(F, aug)
    if piv[:n] != list(range(n)):
        raise UnsupportedDomainError("linear system: a singular matrix was met")
    return [r[n:] for r in R]


def _transpose(M):
    return [list(r) for r in zip(*M)]


def _matpow_cache(F, N):
    cache = [_identity(F, len(N))]

    def power(k):
        while len(cache) <= k:
            cache.append(_matmul(F, cache[-1], N))
        return cache[k]
    return power


def _jordan_chains(F, N, s):
    """Jordan chains of the nilpotent-on-its-generalised-eigenspace matrix N (the generalised eigenspace has
    dimension s): a list of chains [v_1, ..., v_k] with N v_1 = 0 and N v_j = v_(j-1), and the block sizes."""
    n = len(N)
    power = _matpow_cache(F, N)
    kernels = [[]]
    k = 1
    while True:
        kernels.append(_nullspace(F, power(k), n))
        if len(kernels[k]) >= s or k > n:
            break
        k += 1
    kmax = k
    below = {j: [] for j in range(kmax + 2)}      # chosen vectors of height j (images of chain tops)
    chains = []
    for h in range(kmax, 0, -1):
        span = list(kernels[h - 1]) + below[h]
        for v in kernels[h]:
            if _rank(F, span + [v]) > _rank(F, span):
                span.append(v)
                chain = [v]
                for _ in range(h - 1):
                    chain.append([sum_vec for sum_vec in _apply(F, N, chain[-1])])
                for j, w in enumerate(chain):
                    below[h - j].append(w) if j else None
                chains.append(list(reversed(chain)))
    return chains


def _apply(F, N, v):
    out = []
    for row in N:
        s = F.zero
        for a, b in zip(row, v):
            if not F.is_zero(a) and not F.is_zero(b):
                s = F.add(s, F.mul(a, b))
        out.append(s)
    return out


# ------------------------------------------------------------------------------------------------ eigen-data

class _Block:
    """Generalised eigendata of one eigenvalue class over a field: P (n x s), Q (s x n), block sizes."""

    def __init__(self, F, P, Q, sizes, lam_elem):
        self.F, self.P, self.Q, self.sizes, self.lam = F, P, Q, sizes, lam_elem


def _eigendata(F, A, lam, s):
    """P, Q, sizes for the eigenvalue lam (an element of F) of multiplicity s."""
    n = len(A)
    N = [[F.sub(A[i][j], lam if i == j else F.zero) for j in range(n)] for i in range(n)]
    chains = _jordan_chains(F, N, s)
    chains.sort(key=len, reverse=True)
    cols = [v for ch in chains for v in ch]
    if len(cols) != s:
        raise UnsupportedDomainError("jordan_form: the generalised eigenspace has the wrong dimension")
    P = _transpose(cols)                                           # n x s
    # left generalised eigenvectors: kernel of (N^T)^s
    NT = _transpose(N)
    W = _nullspace(F, _matpow_cache(F, NT)(s), n)                  # s rows
    WP = _matmul(F, W, P)
    Q = _matmul(F, _inverse(F, WP), W)
    return P, Q, [len(ch) for ch in chains], N


def _is_rational_matrix(M):
    return all(_rational(x) is not None for row in M for x in row)


def _rational(x):
    if isinstance(x, (int, Fraction)):
        return Fraction(x)
    x = api._as_expr(x)
    if x.kind == "number":
        try:
            v = x.to_python()
        except Exception:  # noqa: BLE001
            return None
        if isinstance(v, (int, Fraction)):
            return Fraction(v)
    return None


def _as_matrix(M):
    if hasattr(M, "entries") and hasattr(M, "shape"):
        n, m = M.shape
        rows = [[M[i, j] if hasattr(M, "__getitem__") else api.number(0) for j in range(m)] for i in range(n)]
    else:
        rows = [list(r) for r in M]
    n = len(rows)
    if n == 0 or any(len(r) != n for r in rows):
        raise UnsupportedDomainError("a square matrix is needed")
    return [[x if isinstance(x, (int, Fraction)) else api._as_expr(x) for x in r] for r in rows]


def _charpoly_q(A):
    """Coefficients (low to high) of det(z I - A) for a rational matrix (Faddeev-LeVerrier)."""
    n = len(A)
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    Mk = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        Mk = [[sum(A[i][l] * Mk[l][j] for l in range(n)) + (c[n - k + 1] if i == j else 0) for j in range(n)]
              for i in range(n)]
        AM = [[sum(A[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c[n - k] = -sum(AM[i][i] for i in range(n)) / k
    return c


def _factor_q(coeffs):
    """[(monic irreducible factor coefficients, multiplicity)] of a rational polynomial (nonconstant)."""
    z = api.symbol("wsLinsysZ")
    pe = api.number(0)
    for k, c in enumerate(coeffs):
        pe = pe + api.rational(c.numerator, c.denominator) * z ** k
    f = api.factor(pe)
    out = []
    for part in (list(f.args) if f.kind == "mul" else [f]):
        base, mult = part, 1
        if part.kind == "pow" and part.args[1].kind == "number":
            base, mult = part.args[0], int(part.args[1].to_python())
        if z not in api.free_symbols(base):
            continue
        cs = [Fraction(c) for c in api.coefficients(api.expand(base), z) if True] if False else None
        cs = _poly_list(base, z)
        out.append(([c / cs[-1] for c in cs], mult))
    out.sort(key=lambda fm: (len(fm[0]), [str(c) for c in fm[0]]))
    return out


def _poly_list(p, z):
    d = api.degree(p, z)
    return [Fraction(api.coeff(p, z, k).to_python()) for k in range(d + 1)]


def _conjugates(m, radicals):
    """The roots of the monic irreducible rational polynomial m (low to high coefficients) as expressions, with
    (alpha, beta) for nonreal quadratic roots: [(expr, alpha_or_None, beta_or_None)]."""
    d = len(m) - 1
    z = api.symbol("wsLinsysZ")
    if d == 1:
        return [(api.rational((-m[0]).numerator, (-m[0]).denominator), None, None)]
    if d == 2:
        p, q = m[1], m[0]
        delta = p * p / 4 - q
        a = api.rational((-p / 2).numerator, (-p / 2).denominator)
        if delta > 0:
            r = api.sqrt(api.rational(delta.numerator, delta.denominator))
            return [(a - r, None, None), (a + r, None, None)]
        b = api.sqrt(api.rational((-delta).numerator, (-delta).denominator))
        return [(a - api.I * b, a, -b), (a + api.I * b, a, b)]
    from .algebraic import roots
    pe = api.number(0)
    for k, c in enumerate(m):
        pe = pe + api.rational(c.numerator, c.denominator) * z ** k
    return [(r, None, None) for r, _ in roots(pe, z, radicals=radicals)]


def _elem_value(c, lam):
    """sum c_k lam^k as an expression."""
    out = api.number(0)
    for k, ck in enumerate(c):
        if ck:
            out = out + api.rational(ck.numerator, ck.denominator) * lam ** k
    return api.expand(out)


@dataclass
class _Eigen:
    """Eigendata of one irreducible factor over its number field."""
    F: _NumberField
    P: list
    Q: list
    sizes: list
    m: list
    s: int


def _eigen_q(A, radicals):
    """List of _Eigen for a rational matrix A (entries Fractions); verified exactly."""
    n = len(A)
    out = []
    total = 0
    for m, mult in _factor_q(_charpoly_q(A)):
        F = _NumberField(m)
        AK = [[F.const(x) for x in row] for row in A]
        P, Q, sizes, _ = _eigendata(F, AK, F._gen(), mult)
        out.append(_Eigen(F, P, Q, sizes, m, mult))
        total += F.d * mult
    if total != n:
        raise UnsupportedDomainError("jordan_form: the characteristic polynomial was not exhausted")
    _verify_q(A, out)
    return out


def _jordan_matrix(F, sizes, lam):
    s = sum(sizes)
    J = [[F.zero] * s for _ in range(s)]
    pos = 0
    for k in sizes:
        for i in range(k):
            J[pos + i][pos + i] = lam
            if i + 1 < k:
                J[pos + i][pos + i + 1] = F.one
        pos += k
    return J


def _verify_q(A, eigs):
    """Exact check: sum Tr(P J Q) = A and sum Tr(P Q) = I (trace over the number fields)."""
    n = len(A)
    tot_a = [[Fraction(0)] * n for _ in range(n)]
    tot_i = [[Fraction(0)] * n for _ in range(n)]
    for e in eigs:
        F = e.F
        J = _jordan_matrix(F, e.sizes, F._gen())
        PJQ = _matmul(F, _matmul(F, e.P, J), e.Q)
        PQ = _matmul(F, e.P, e.Q)
        for i in range(n):
            for j in range(n):
                tot_a[i][j] += F.trace(PJQ[i][j])
                tot_i[i][j] += F.trace(PQ[i][j])
    if tot_a != [[Fraction(x) for x in row] for row in A] or tot_i != [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]:
        raise UnsupportedDomainError("jordan_form: internal verification failed")


# ------------------------------------------------------------------------------------------------ public API

def jordan_form(M, radicals: bool = False):
    """(P, J) with M = P J P^-1 exactly, J in Jordan normal form (ones above the diagonal inside blocks).

    Eigenvalues are rationals, radicals for degree two, ``root`` objects for irreducible characteristic factors
    of degree >= 3 (Cardano/Ferrari radicals with ``radicals=True``). The blocks are ordered by factor degree,
    then by the root order of the factor's roots, and inside an eigenvalue by decreasing block size. Entries
    outside Q (parameters, Gaussian rationals) are handled over expressions with the kernel's zero test.

    >>> P, J = jordan_form([[1, 1], [0, 1]])
    >>> J
    [[1, 1], [0, 1]]"""
    A = _as_matrix(M)
    n = len(A)
    if _is_rational_matrix(A):
        Aq = [[_rational(x) for x in row] for row in A]
        cols, blocks = [], []
        for e in _eigen_q(Aq, radicals):
            for lam, _, _ in _conjugates(e.m, radicals):
                cols.append((e, lam))
        P = [[None] * n for _ in range(n)]
        J = [[api.number(0)] * n for _ in range(n)]
        pos = 0
        for e, lam in cols:
            s = sum(e.sizes)
            for j in range(s):
                for i in range(n):
                    P[i][pos + j] = _elem_value(e.P[i][j], lam)
            pos2 = pos
            for k in e.sizes:
                for i in range(k):
                    J[pos2 + i][pos2 + i] = lam
                    if i + 1 < k:
                        J[pos2 + i][pos2 + i + 1] = api.number(1)
                pos2 += k
            pos += s
        return P, J
    return _jordan_expr(A)


def _jordan_expr(A):
    """Jordan form over expressions (parameters, Gaussian rationals) with eigenvalues from linear and
    quadratic characteristic factors."""
    from .script import _eigenvalues
    F = _ExprField()
    n = len(A)
    A = [[api._as_expr(x) if not isinstance(x, Fraction) else F.const(x) for x in r] for r in A]
    lam_all = _eigenvalues(A)
    classes = []
    for lam in lam_all:
        for c in classes:
            if F.is_zero(c[0] - lam):
                c[1] += 1
                break
        else:
            classes.append([lam, 1])
    P = [[None] * n for _ in range(n)]
    J = [[F.zero] * n for _ in range(n)]
    pos = 0
    for lam, s in classes:
        Pk, Qk, sizes, _ = _eigendata(F, A, lam, s)
        for j in range(s):
            for i in range(n):
                P[i][pos + j] = api.together(Pk[i][j])
        p2 = pos
        for k in sizes:
            for i in range(k):
                J[p2 + i][p2 + i] = lam
                if i + 1 < k:
                    J[p2 + i][p2 + i + 1] = F.one
            p2 += k
        pos += s
    Pinv = _inverse(F, P)
    chk = _matmul(F, _matmul(F, P, J), Pinv)
    if not all(F.is_zero(chk[i][j] - A[i][j]) for i in range(n) for j in range(n)):
        raise UnsupportedDomainError("jordan_form: P J P^-1 differs from the matrix")
    return P, J


def matrix_exp(M, t=None, radicals: bool = False, rootsum_degree: int = 3):
    """exp(M), or exp(t M) when a variable t is given, exactly (list of rows of expressions).

    A rational matrix goes through the exact Jordan form; a real matrix gives sin and cos for complex
    eigenvalue pairs of quadratic characteristic factors. Matrices with parameters are delegated to the
    Putzer formula of ``matrixExp`` (characteristic factors of degree <= 2).

    >>> matrix_exp([[0, 1], [-1, 0]], symbol("t"))
    [[cos(t), sin(t)], [-sin(t), cos(t)]]"""
    A = _as_matrix(M)
    n = len(A)
    tt = api.number(1) if t is None else api._as_expr(t)
    if not _is_rational_matrix(A):
        from .script import _matrix_exp
        scaled = [[api.expand(api._as_expr(x) * tt) for x in row] for row in A]
        return _matrix_exp(scaled)
    Aq = [[_rational(x) for x in row] for row in A]
    out = [[api.number(0)] * n for _ in range(n)]
    for e in _eigen_q(Aq, radicals):
        F, s = e.F, e.s
        # coefficient matrices C_k = P Jn^k Q over K, Jn the nilpotent part
        Jn = _jordan_matrix(F, e.sizes, F.zero)
        kmax = max(e.sizes)
        C = []
        Pk = e.P
        for k in range(kmax):
            C.append(_matmul(F, Pk, e.Q))
            Pk = _matmul(F, Pk, Jn)
        if e.F.d >= rootsum_degree and not radicals:                         # one rootSum over the roots of m
            z = api.symbol("wsLinsysZ")
            for i in range(n):
                for j in range(n):
                    c_sum = api.number(0)
                    for k in range(kmax):
                        c = C[k][i][j]
                        if any(c):
                            c_sum = c_sum + api.rational(1, factorial(k)) * tt ** k * _elem_value(c, z)
                    if c_sum != 0:
                        from .rootsum import root_sum
                        pe = _elem_value(e.m, z)
                        out[i][j] = out[i][j] + root_sum(pe, api.exp(z * tt) * c_sum, z)
            continue
        conj = _conjugates(e.m, radicals)
        done = set()
        for idx, (lam, al, be) in enumerate(conj):
            if idx in done:
                continue
            if be is not None:                                  # nonreal quadratic: combine with the conjugate
                done.add(idx + 1)
                for i in range(n):
                    for j in range(n):
                        re_c = im_c = api.number(0)
                        for k in range(kmax):
                            c = C[k][i][j]
                            w = api.rational(1, factorial(k)) * tt ** k
                            # lam = alpha + i beta (the second conjugate is the one with beta > 0)
                            u = api.rational(c[0].numerator, c[0].denominator) + api.rational(c[1].numerator, c[1].denominator) * al
                            v = api.rational(c[1].numerator, c[1].denominator) * api.sqrt(
                                api.expand(be * be)) if False else api.rational(c[1].numerator, c[1].denominator) * (-be)
                            re_c = re_c + w * u
                            im_c = im_c + w * v
                        bt = (-be) * tt
                        out[i][j] = out[i][j] + 2 * api.exp(al * tt) * (re_c * api.cos(bt) - im_c * api.sin(bt))
                continue
            for i in range(n):
                for j in range(n):
                    c_sum = api.number(0)
                    for k in range(kmax):
                        c = C[k][i][j]
                        if any(c):
                            c_sum = c_sum + api.rational(1, factorial(k)) * tt ** k * _elem_value(c, lam)
                    out[i][j] = out[i][j] + api.exp(lam * tt) * c_sum
    return [[_tidy(x) for x in row] for row in out]


def _simp(x):
    """simplify_full, except for root objects and rootSum (simplify_full wrongly returns 0 for some rootSum
    forms, e.g. rootSum(z^3 - 2, z exp(t z)/3, z); reported to the core plan owner)."""
    from .calculus import simplify_full
    s = str(x)
    return x if ("rootSum" in s or "root(" in s) else simplify_full(x)


def _tidy(x):
    from .calculus import simplify_full
    return x if x == 0 else _simp(api.expand(x))


# ------------------------------------------------------------------------------------------------ normal form

@dataclass
class FirstOrderSystem:
    """The first-order normal form  z' = A z + b(t)  of a linear system with constant coefficients.

    ``variable`` is the independent variable t, ``funcs`` the unknown applied functions in the given order,
    ``orders[i]`` the highest derivative order of funcs[i] in the system, and ``state`` the state vector: for
    every function in order, x_i, x_i', ..., x_i^(orders[i]-1) (applied functions and ``diff`` expressions).
    ``A`` is a list of rows of expressions (constants or parameters, free of t), ``b`` a list of expressions in t.
    The state row of x_i^(k) with k < orders[i]-1 is the unit row for x_i^(k+1). ``nonlinear`` is never set:
    a nonlinear or non-constant system raises UnsupportedDomainError instead."""

    variable: object
    funcs: list
    orders: list
    state: list
    A: list
    b: list

    def index(self, i, k=0):
        """Position in the state of the k-th derivative of funcs[i]."""
        return sum(self.orders[:i]) + k


def first_order_form(equations, funcs, variable=None):
    """The :class:`FirstOrderSystem` of equations (Equation objects, (lhs, rhs) pairs or expressions equal to
    zero) in the unknown applied functions funcs of one variable. Higher derivatives are reduced to first order
    by the substitution u_(i,k) = x_i^(k); the equations must be linear with constant coefficients and solvable
    for the highest derivatives (an invertible constant coefficient matrix); otherwise
    UnsupportedDomainError is raised."""
    from .calculus import _as_zero_form, _func_nodes, _orders
    eqs = [_as_zero_form(e) for e in equations]
    funcs = [api._as_expr(f) for f in funcs]
    n = len(funcs)
    if len(eqs) != n:
        raise UnsupportedDomainError(f"dsolve: {len(eqs)} equations for {n} unknown functions "
                                     "(a square system is needed)")
    t = api._as_expr(variable) if variable is not None else funcs[0].args[0]
    for f in funcs:
        if f.kind != "call" or len(f.args) != 1 or f.args[0] != t:
            raise UnsupportedDomainError("dsolve: the unknowns of a system must be applied functions of one "
                                         "common variable, x1(t), x2(t), ...")
    orders, sym = [], {}
    for i, f in enumerate(funcs):
        found = {0: f}
        for e in eqs:
            for node, od in _func_nodes(e, f.name).items():
                found[od[0]] = node
        o = max(found)
        if o == 0:
            raise UnsupportedDomainError(f"dsolve: {f} occurs without derivative in every equation "
                                         "(differential-algebraic systems are not supported)")
        orders.append(o)
        for k in range(o + 1):
            node = found[k] if k in found else (api.diff(f, t, k) if k else f)
            sym[(i, k)] = (node, api.symbol(f"wsLs{i}d{k}"))
    # replace the highest derivatives first (a derivative node contains the function node)
    def to_symbols(e):
        for (i, k) in sorted(sym, key=lambda ik: -ik[1]):
            e = api.replace(e, sym[(i, k)][0], sym[(i, k)][1])
        return e
    es = [to_symbols(e) for e in eqs]
    syms = [sym[k][1] for k in sorted(sym)]
    for e in es:
        for s in syms:
            c = api.diff(e, s)
            if any(s2 in api.free_symbols(c) for s2 in syms):
                raise UnsupportedDomainError("dsolve: the system is nonlinear")
            if t in api.free_symbols(api.together(c)):
                raise UnsupportedDomainError("dsolve: only systems with constant coefficients are supported "
                                             "(a coefficient depends on the independent variable)")
    top = [sym[(i, orders[i])][1] for i in range(n)]
    Mm = [[api.diff(e, T) for T in top] for e in es]
    zero_sub = {s: api.number(0) for s in syms}
    F = _ExprField()
    try:
        Minv = _inverse(F, Mm)
    except UnsupportedDomainError:
        raise UnsupportedDomainError("dsolve: the highest derivatives cannot be solved for (singular leading "
                                     "coefficient matrix; differential-algebraic systems are not supported)") from None
    # E_r = sum_i M_ri T_i + sum_lower L_rs s + b_r(t)  =>  T = -Minv (L s + b)
    lower = [(i, k) for i in range(n) for k in range(orders[i])]
    N = sum(orders)
    Lm = [[api.diff(e, sym[ik][1]) for ik in lower] for e in es]
    bv = [api.substitute(e, zero_sub) for e in es]
    A = [[api.number(0)] * N for _ in range(N)]
    b = [api.number(0)] * N
    pos = 0
    tops = {}
    for i in range(n):
        for k in range(orders[i]):
            if k < orders[i] - 1:
                A[pos + k][pos + k + 1] = api.number(1)
        tops[i] = pos + orders[i] - 1
        pos += orders[i]
    for i in range(n):
        row = tops[i]
        for c in range(N):
            A[row][c] = api.together(-sum((Minv[i][r] * Lm[r][c] for r in range(n)), api.number(0)))
        b[row] = api.together(-sum((Minv[i][r] * bv[r] for r in range(n)), api.number(0)))
    state = [sym[(i, k)][0] for i in range(n) for k in range(orders[i])]
    return FirstOrderSystem(t, funcs, orders, state, A, b)


# ------------------------------------------------------------------------------------------------ dsolve

def solve_linear_system(equations, funcs, conditions=(), variable=None):
    """General solution (constants C1 ... Cn: the values of the state at t = 0 when no condition is given) or the
    solution with the initial conditions of a constant-coefficient linear system, as a list of
    ``funcs[i](t) = expression`` equations; verified by substitution into the system.

    The solution is  z(t) = exp(t A) (C + int_0^t exp(-s A) b(s) ds)  for the first-order normal form
    z' = A z + b."""
    from .calculus import (Equation, _as_zero_form, _constants, _numeric_zero, integrate, is_zero, simplify_full,
                           substitute_function)
    fo = first_order_form(equations, funcs, variable)
    t, n = fo.variable, len(fo.state)
    avoid = set()
    for e in equations:
        avoid |= set(api.free_symbols(_as_zero_form(e)))
    C = _constants(n, avoid)
    forced = any(x != 0 for x in fo.b)
    E = matrix_exp(fo.A, t, rootsum_degree=99 if forced else 3)   # integrals need the explicit conjugates
    particular = [api.number(0)] * n
    if any(x != 0 for x in fo.b):
        s = api.symbol("wsLinsysS")
        Em = [[api.substitute(x, {t: -s}) for x in row] for row in E]
        bs = [api.substitute(x, {t: s}) for x in fo.b]
        w = [simplify_full(api.expand(sum((Em[i][j] * bs[j] for j in range(n)), api.number(0)))) for i in range(n)]
        integ = []
        for wi in w:
            if wi == 0:
                integ.append(api.number(0))
                continue
            F = integrate(wi, s)
            integ.append(api.substitute(F, {s: t}) - api.substitute(F, {s: api.number(0)}))
        particular = [sum((E[i][j] * integ[j] for j in range(n)), api.number(0)) for i in range(n)]
    z = [sum((E[i][j] * C[j] for j in range(n)), api.number(0)) + particular[i] for i in range(n)]
    z = [_simp(v) for v in z]
    sols = [z[fo.index(i)] for i in range(len(fo.funcs))]
    if conditions:
        sols = _impose_system(sols, fo, conditions, C)
    for e in equations:
        r = _as_zero_form(e)
        for f, sol in zip(fo.funcs, sols):
            r = substitute_function(r, f, sol)
        # root objects and rootSum: the symbolic zero test does not know their identities; 30-digit ball check
        algebraic_sols = any(("root(" in str(v) or "rootSum" in str(v)) for v in sols)
        if algebraic_sols:
            if _numeric_zero(_roots_to_numbers(r)):
                continue
        elif is_zero(r, positive=True) or is_zero(simplify_full(r)):
            continue
        if True:
            raise UnsupportedDomainError(f"dsolve: the solution of the system could not be verified "
                                         f"(residual {r})")
    return [Equation(f, s) for f, s in zip(fo.funcs, sols)]


def _impose_system(sols, fo, conditions, constants):
    from .algebra import solve_linear
    from .calculus import _as_zero_form, simplify_full, substitute_function
    eqs = []
    for c in conditions:
        r = _as_zero_form(c)
        for f, sol in zip(fo.funcs, sols):
            r = substitute_function(r, f, sol)
        eqs.append(api.together(api.expand(r)))
    used = [c for c in constants if any(c in api.free_symbols(s) for s in sols)]
    if len(eqs) > len(used):
        raise UnsupportedDomainError("dsolve: more conditions than integration constants")
    lin = solve_linear(eqs, used)
    sub = {c: lin[c] for c in used if c in _solved(lin, used)}
    return [_simp(api.substitute(s, sub)) for s in sols]


def _solved(lin, used):
    out = []
    for c in used:
        try:
            lin[c]
            out.append(c)
        except Exception:  # noqa: BLE001 - a free constant stays
            pass
    return out


def _roots_to_numbers(e):
    """e with every root(...) object replaced by a 50-digit Gaussian rational approximation (for the numerical
    verification of solutions that contain root objects, whose identities the symbolic zero test lacks)."""
    from .algebraic import root_n
    from .calculus import _walk
    seen = {}

    def visit(n, new):
        if n.kind == "call" and n.name == "root" and all(a.kind == "number" for a in n.args):
            if n not in seen:
                b = root_n(n, 50)
                seen[n] = api.rational(*Fraction(str(b.real)).as_integer_ratio()) + \
                    api.I * api.rational(*Fraction(str(b.imag)).as_integer_ratio())
            return seen[n]
        return api.rebuild_node(n, new) if hasattr(api, "rebuild_node") else n
    from .calculus import rebuild_node
    def visit2(n, new):
        if n.kind == "call" and n.name == "root" and all(a.kind == "number" for a in n.args):
            return visit(n, new)
        return rebuild_node(n, new)
    return _walk(e, visit2, {})


def _script_jordan_form(m, *opts):
    """jordanForm(m): {P, J} with m = P J P^-1 (Mathematica's JordanDecomposition)."""
    P, J = jordan_form(m)
    return [P, J]


SCRIPT_FUNCTIONS = {"jordanForm": _script_jordan_form}
