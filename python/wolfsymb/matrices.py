"""Exact matrix adapters over the existing Q(i)(parameters) linear engine.

Determinants and inverses over Q(symbols) use native fraction-free elimination (cpp/linear/symbolic_matrix.hpp:
E. H. Bareiss, Math. Comp. 22 (1968); the Gauss-Jordan form after P. Nakos, P. Turner, R. Williams, SIGSAM Bull. 31
(1997)). Exact eigensystems (``exact_eigensystem``) work over the number field of each irreducible characteristic
factor (as linsys.jordan_form; M. Giesbrecht, SIAM J. Comput. 24 (1995)) with Mathematica's order and normalization.

SparseArray uses zero-based tuple indices in Python, first entry wins. Script
and Mathematica rules are one-based. Generic pivot conditions are sufficient,
not an exhaustive stratification of parameter space.
"""
from __future__ import annotations

import math
import os
from fractions import Fraction
from types import MappingProxyType

from . import api
from .algebra import solve_linear
from .assumptions import Assumptions, current_assumptions, assuming, _SOURCE_DOMAIN
from .errors import UnsupportedDomainError

__all__ = ["PackedMatrix", "packed_matrix", "normal", "SparseArray", "linear_solve", "LinearSolveFunction", "row_reduce", "matrix_rank",
           "null_space", "coefficient_arrays", "matrix_power", "matrix_dot", "matrix_transpose",
           "matrix_det", "matrix_inverse", "lattice_reduce", "exact_eigensystem", "exact_eigenvectors",
           "independent_rows", "CooMatrix", "hermite_decomposition", "hermite_normal_form", "howell_form",
           "congruence_kernel", "saturate", "integer_kernel", "short_vectors", "closest_vector",
           "affine_integer_points"]

MAX_DENSE = 100000
MAX_AXIS = 100000
MAX_NNZ = 200000                 # fill of the generic symbolic eliminations (Dot, Det)
# Defaults of the max_nnz / max_entries keywords. Entry counts are not memory: an entry is 1 bit or thousands. A
# bootstrap kernel of 322 x 1552 has 3e5 nonzeros (35 MB of digits); its input system had 8.7e6 entries.
MAX_RESULT_NNZ = 10_000_000      # nonzeros of a NullSpace / RowReduce / LinearSolve result
MAX_SPARSE_ENTRIES = 50_000_000  # explicit SparseArray input
MAX_NATIVE_SLOTS = 25_000_000    # dense working matrix (rows x (cols + rhs)) of the native sparse rational path
CHECK_PRIME = 2305843009213693951   # 2^61 - 1: modular rank and row selection


def _physical_memory():
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return 8 << 30


# Default of max_bytes=: estimated working copy and result of the native exact routines.
MAX_BYTES = _physical_memory() // 4
# Timing crossover is smaller; retain explicit, readable outputs below 16x16.
COMPACT_MATRIX_ENTRIES = 256


def _integer(x):
    if isinstance(x, bool):
        raise UnsupportedDomainError("expected an exact integer")
    if isinstance(x, int):
        return x
    if isinstance(x, Fraction) and x.denominator == 1:
        return int(x)
    if isinstance(x, api.Expr) and x.kind == "number":
        q = x.to_python()
        if hasattr(q, "denominator") and q.denominator == 1:
            return int(q)
    raise UnsupportedDomainError("expected an exact integer")


def _scalar(x):
    if isinstance(x, (float, complex, bool, api.Ball)):
        raise UnsupportedDomainError("exact arrays require exact scalar entries")
    e = api._as_expr(x)
    if e.context.characteristic:
        raise UnsupportedDomainError("matrix adapters currently require characteristic zero")
    return e


def _field(e):
    if e.kind in ("number", "symbol") or e == api.I:
        return True
    if e.kind in ("add", "mul"):
        return all(_field(a) for a in e.args)
    if e.kind == "pow":
        try:
            _integer(e.args[1])
            return _field(e.args[0])
        except UnsupportedDomainError:
            pass
    return False


class PackedMatrix:
    """Immutable resident exact rational matrix for repeated dense products.

    Packing copies the input. Products of packed matrices stay packed; ``normal``
    explicitly materializes Expr lists. Bounded integer products use exact GEMM
    when available; all other rational products use FLINT.
    """
    __slots__ = ("_native",)

    def __init__(self, rows):
        object.__setattr__(self, "_native", api._core.packed_matrix(rows))

    def __setattr__(self, name, value):
        raise AttributeError("PackedMatrix is immutable")

    @property
    def shape(self):
        return self._native.shape

    @property
    def backend(self):
        return self._native.backend

    def normal(self, max_elements=1100000):
        return self._native.normal(_integer(max_elements))

    def __matmul__(self, other):
        other = other if isinstance(other, PackedMatrix) else PackedMatrix(other)
        result = object.__new__(PackedMatrix)
        object.__setattr__(result, "_native", self._native.dot(other._native))
        return result

    def __getitem__(self, key):
        if isinstance(key, tuple):
            if len(key) != 2:
                raise IndexError("packed matrix requires two indices")
            return self._native.item(_integer(key[0]), _integer(key[1]))
        if isinstance(key, slice):
            return [self[i] for i in range(*key.indices(len(self)))]
        i = _integer(key)
        if i < -len(self) or i >= len(self):
            raise IndexError("packed index outside shape")
        return [self._native.item(i,j) for j in range(self.shape[1])]

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def __eq__(self, other):
        if isinstance(other, PackedMatrix):
            return self._native.equal(other._native)
        if isinstance(other, (list, tuple)):
            return self.normal() == list(other)
        return NotImplemented

    def __len__(self):
        return self.shape[0]

    def __repr__(self):
        return f"PackedMatrix(shape={self.shape}, backend={self.backend!r})"


def packed_matrix(rows):
    """Copy an exact rational matrix into reusable native storage."""
    return rows if isinstance(rows, PackedMatrix) else PackedMatrix(rows)


def normal(value):
    """Materialize compact matrices/sparse arrays/series; recurse through lists."""
    if isinstance(value, list):
        return [normal(v) for v in value]
    return value.normal() if hasattr(value, "normal") else value


class SparseArray:
    """Immutable zero-default exact array with explicit shape and sparse entries.

    ``SparseArray(entries, shape)`` accepts a mapping or ordered (index, value)
    pairs, using zero-based index tuples. First duplicate wins, including zeros.
    ``normal(max_elements=100000)`` explicitly bounds dense allocation. ``max_entries`` (default
    MAX_SPARSE_ENTRIES) bounds the number of input entries.
    """
    __slots__ = ("shape", "entries")

    def __setattr__(self, key, value):
        if hasattr(self, key):
            raise AttributeError("SparseArray is immutable")
        object.__setattr__(self, key, value)

    def __init__(self, entries, shape, *, max_entries=None):
        limit = MAX_SPARSE_ENTRIES if max_entries is None else _integer(max_entries)
        self.shape = tuple(_integer(n) for n in shape)
        if not self.shape or len(self.shape) > 32 or any(n < 0 or n > MAX_AXIS for n in self.shape):
            raise UnsupportedDomainError("sparse shape requires 1..32 axes, each 0..100000")
        data, seen = {}, set()
        for k, v in (entries.items() if hasattr(entries, "items") else entries):
            k = tuple(_integer(i) for i in k)
            if len(k) != len(self.shape) or any(i < 0 or i >= n for i, n in zip(k, self.shape)):
                raise UnsupportedDomainError("sparse index is outside its shape")
            if k in seen:
                continue
            seen.add(k)
            if len(seen) > limit:
                raise UnsupportedDomainError(f"sparse entry budget exceeded ({limit} entries; pass max_entries=)")
            e = _scalar(v)
            if e != 0:
                data[k] = e
        contexts = {e.context.id for e in data.values()}
        if len(contexts) > 1:
            raise UnsupportedDomainError("array entries must share one context")
        self.entries = MappingProxyType(data)

    def __getitem__(self, key):
        key = (key,) if isinstance(key, int) else tuple(key)
        if len(key) > len(self.shape) or any(i < 0 or i >= n for i, n in zip(key, self.shape)):
            raise IndexError("sparse index outside shape")
        if len(key) == len(self.shape):
            return self.entries.get(key, api.number(0))
        return SparseArray(((k[len(key):], v) for k, v in self.entries.items() if k[:len(key)] == key),
                           self.shape[len(key):])

    def __len__(self):
        return self.shape[0]

    def normal(self, max_elements=MAX_DENSE):
        """Convert explicitly to nested lists, refusing allocations over the limit."""
        size = 0
        prefix_size = 1
        for n in self.shape:
            prefix_size *= n
            size += prefix_size
        if size > _integer(max_elements):
            raise UnsupportedDomainError("dense array exceeds max_elements; keep it sparse")
        def build(prefix):
            return self[prefix] if len(prefix) == len(self.shape) else [build(prefix + (i,)) for i in range(self.shape[len(prefix)])]
        return build(())

    def to_json(self):
        """Versioned JSON-compatible shape and serialized exact entries; no densification."""
        return {"schema": "wolfsymb-sparse/1", "shape": list(self.shape), "entries":
                [[list(k), api.serialize(v).hex()] for k, v in sorted(self.entries.items())]}

    @classmethod
    def from_json(cls, data):
        """Restore the versioned sparse description, validating dimensions and entries."""
        if data.get("schema") != "wolfsymb-sparse/1":
            raise UnsupportedDomainError("unknown sparse serialization schema")
        return cls(((k, api.deserialize(bytes.fromhex(v))) for k, v in data["entries"]), data["shape"])

    def __neg__(self):
        return SparseArray(((k, -v) for k, v in self.entries.items()), self.shape)

    def __mul__(self, scalar):
        scalar = _scalar(scalar)
        return SparseArray(((k, v * scalar) for k, v in self.entries.items()), self.shape)

    __rmul__ = __mul__

    def __add__(self, other):
        other = _array(other)
        if self.shape != other.shape:
            raise UnsupportedDomainError("array addition requires equal shapes")
        d = dict(self.entries)
        for k, v in other.entries.items():
            d[k] = d.get(k, 0) + v
        return SparseArray(d, self.shape)

    def __sub__(self, other):
        return self + (-_array(other))

    def __repr__(self):
        return f"SparseArray(shape={self.shape}, nnz={len(self.entries)})"


def _array(value):
    if isinstance(value, PackedMatrix):
        value = value.normal()
    if isinstance(value, SparseArray):
        return value
    entries = {}
    def visit(v, prefix):
        if not isinstance(v, (list, tuple)):
            e = _scalar(v)
            if e != 0:
                entries[prefix] = e
            return ()
        shapes = [visit(x, prefix + (i,)) for i, x in enumerate(v)]
        if shapes and any(s != shapes[0] for s in shapes):
            raise UnsupportedDomainError("ragged arrays are not matrices")
        return (len(v),) + (shapes[0] if shapes else ())
    shape = visit(value, ())
    return SparseArray(entries, shape)


def _matrix(value):
    a = _array(value)
    if len(a.shape) != 2:
        raise UnsupportedDomainError("expected a rank-two matrix (use SparseArray for empty shapes)")
    if any(not _field(v) for v in a.entries.values()):
        raise UnsupportedDomainError("exact matrices support Q(i)(parameters); specialize other coefficient domains")
    return a


def _prepare(value, assumptions):
    a = _matrix(value)
    facts = Assumptions(current_assumptions(), assumptions)
    substitutions = {s: api.number(f.lo, s.context) for s, f in facts.facts.items()
                     if f.lo == f.hi and f.lo_closed and f.hi_closed}
    conditions = list(_SOURCE_DOMAIN.get())
    from .domain import domain_info
    for v in a.entries.values():
        if v.kind != "number":
            conditions.extend(domain_info(v).conditions())
    # Check source restrictions before replacing parameters or cancelling entries.
    for p in conditions:
        if facts.ask(p) is False:
            raise UnsupportedDomainError("matrix is undefined under the assumptions", data={"condition": str(p)})
    if any(v.kind != "number" for v in a.entries.values()):
        a = SparseArray(((k, v if v.kind == "number" else api.together(api.substitute(v, substitutions) if substitutions else v))
                         for k, v in a.entries.items()), a.shape)
    return a, facts, conditions


def _finish(value, facts, conditions, report, *, _unknown_conditions=(), **metadata):
    conditions = list(dict.fromkeys(conditions))
    answers = [(p, None if p in _unknown_conditions else facts.ask(p)) for p in conditions]
    if any(answer is False for _, answer in answers):
        raise UnsupportedDomainError("generic matrix pivot domain excludes these assumptions; specialize the matrix")
    required = [p for p, answer in answers if answer is not True]
    result = {"value": value, "conditions": required, "assumptions": list(facts.predicates),
              "domain": "Q(i)(parameters)", **metadata}
    if not report and required:
        from .messages import message
        message("W_REGION", "generic matrix result requires " + " && ".join(map(str, required)),
                conditions=[str(p) for p in required])
    return result if report else value


def _rational(op, matrix, rhs=None, exponent=0, *, assumptions=None, report=False, compact_threshold=0):
    """Pack dense rational inputs once, preserving assumption/source contracts."""
    if isinstance(matrix, PackedMatrix):
        matrix = matrix.normal()
    if isinstance(rhs, PackedMatrix):
        rhs = rhs.normal()
    if not isinstance(matrix, (list, tuple)):
        return None
    native = api._core.rational_matrix(op, matrix, rhs, exponent, compact_threshold)
    if native is None:
        return None
    value = native.pop("value")
    if isinstance(value, api._core.PackedRationalMatrix):
        packed = object.__new__(PackedMatrix)
        object.__setattr__(packed, "_native", value)
        value = packed
    if op == "dot":
        return {"result": value}
    facts = Assumptions(current_assumptions(), assumptions)
    conditions = list(_SOURCE_DOMAIN.get())
    if op == "solve":
        native["methods"] = [native.pop("method")] * (1 if not rhs or not isinstance(rhs[0], (list, tuple)) else len(rhs[0]))
    return {"result": _finish(value, facts, conditions, report, **native)}


def _unknowns(a, extra=()):
    symbols = {s for v in list(a.entries.values()) + list(extra) for s in api.free_symbols(v)}
    names = {s.name for s in symbols}
    ctx = next(iter(a.entries.values()), api.number(0)).context
    result = []
    for j in range(a.shape[1]):
        name = f"matrixUnknown{j}"
        while name in names:
            name += "X"
        names.add(name)
        result.append(api.symbol(name, ctx))
    return result


def _equations(a, unknowns):
    rows = [[] for _ in range(a.shape[0])]
    for (i, j), v in a.entries.items():
        rows[i].append(v * unknowns[j])
    return [api.add(*r) for r in rows]


def _homogeneous(a, method, conditions):
    xs = _unknowns(a)
    if not xs:
        return xs, {}, [], 0, "empty"
    eqs = _equations(a, xs)
    sol = solve_linear(eqs, xs, method=method)
    if any(api.free_symbols(v) for v in a.entries.values()):
        pivots = sol.nonzero_pivots if sol.method == "elimination" else api._core.linear_pivot_conditions(eqs, xs)
        conditions.extend(api.ne(p, 0) for p in pivots)
    return xs, sol, sol.free, sol.rank, sol.method


def _from_entries(entries, shape):
    """A SparseArray from native nonzero exact values, without re-validating them."""
    value = object.__new__(SparseArray)
    object.__setattr__(value, "shape", tuple(shape))
    object.__setattr__(value, "entries", MappingProxyType(entries))
    return value


def _from_triplets(triplets, shape):
    rows, cols, values = triplets
    return _from_entries(dict(zip(zip(rows, cols), values)), shape)


def _triplets(a):
    items = list(a.entries.items())
    return [k[0] for k, _ in items], [k[1] for k, _ in items], [v for _, v in items]


def _result_budget(max_nnz):
    return MAX_RESULT_NNZ if max_nnz is None else _integer(max_nnz)


def _byte_budget(max_bytes):
    return MAX_BYTES if max_bytes is None else _integer(max_bytes)


def _rational_entries(a):
    return all(v.kind == "number" and api.im(v) == 0 for v in a.entries.values())


class CooMatrix:
    """An exact rational matrix as zero-based triplets (row, column, value); repeated positions add up.

    The lists are packed straight into FLINT by matrix_rank, row_reduce, null_space, linear_solve and
    independent_rows, with no per-entry WolfSymb objects (an 8.7e6-entry bootstrap system is then three lists of
    Python ints). Values are Python ints of any size, fractions.Fraction or exact rational WolfSymb numbers; numpy
    arrays are converted with tolist(). Results are SparseArrays. ``to_sparse()`` gives the SparseArray.
    """
    __slots__ = ("rows", "cols", "values", "shape")

    def __init__(self, rows, cols, values, shape):
        def plain(x):
            return x.tolist() if hasattr(x, "tolist") else list(x)
        rows, cols, values = plain(rows), plain(cols), plain(values)
        shape = tuple(_integer(k) for k in shape)
        if len(shape) != 2 or min(shape) < 0:
            raise UnsupportedDomainError("CooMatrix: the shape must be two non-negative integers")
        if not len(rows) == len(cols) == len(values):
            raise UnsupportedDomainError("CooMatrix: rows, cols and values must have the same length")
        if rows and (min(rows) < 0 or max(rows) >= shape[0] or min(cols) < 0 or max(cols) >= shape[1]):
            raise UnsupportedDomainError("CooMatrix: an index is outside the shape")
        for name, value in zip(self.__slots__, (rows, cols, values, shape)):
            object.__setattr__(self, name, value)

    def __setattr__(self, key, value):
        raise AttributeError("CooMatrix is immutable")

    def __repr__(self):
        return f"CooMatrix(shape={self.shape}, entries={len(self.values)})"

    def to_sparse(self, max_entries=None):
        """The SparseArray (repeated positions summed, zeros dropped)."""
        acc = {}
        for k in zip(self.rows, self.cols, self.values):
            acc[k[:2]] = acc.get(k[:2], 0) + k[2]
        return SparseArray({k: v for k, v in acc.items() if v != 0}, self.shape, max_entries=max_entries)


def _source(a):
    """(m, n, rows, cols, values) for the native routines, or None for entries outside Q."""
    if isinstance(a, CooMatrix):
        return (*a.shape, a.rows, a.cols, a.values)
    if len(a.shape) != 2 or not _rational_entries(a):
        return None
    return (*a.shape, *_triplets(a))


def _native_sparse(op, a, budget, max_bytes, rhs=None):
    """Exact FLINT rank/rref/null/solve of a rational SparseArray or CooMatrix (any shape); None outside Q."""
    src = _source(a)
    if src is None or not src[0] or not src[1]:
        return None
    packed_rhs = None
    if rhs is not None:
        if not _rational_entries(rhs):
            return None
        packed_rhs = (rhs.shape[1], *_triplets(rhs))
    return api._core.rational_matrix_sparse(op, *src, packed_rhs, MAX_NATIVE_SLOTS, budget, _byte_budget(max_bytes))


def _check_result_budget(op, a, budget):
    """Refuse before eliminating when the result cannot fit: rank modulo 2^61-1 bounds the nullity from above.

    A kernel basis has nullity rows of at most rank+1 nonzeros; an RREF has rank rows of at most cols-rank+1."""
    m, n = a.shape
    small = min(m, n)
    if (n if op == "null" else small) * (small + 1) <= budget:
        return
    src = _source(a)
    if src is None:
        return
    try:
        r = api._core.mod_matrix("rank", tuple(src[2:]), m, n, str(CHECK_PRIME))
    except UnsupportedDomainError:   # a denominator divisible by the prime
        return
    bound = (n - r) * (small + 1) if op == "null" else small * (n - r + 1)
    if bound > budget:
        raise UnsupportedDomainError(
            f"{'NullSpace' if op == 'null' else 'RowReduce'}: the result can have up to {bound} nonzeros (rank "
            f"{r} modulo a prime), over max_nnz = {budget}; pass a larger max_nnz= to compute it")


def _coo_call(op, coo, rhs, assumptions, report, method, max_nnz, max_bytes):
    """A CooMatrix through the native path; None when it must fall back to the generic engine."""
    if method != "auto":
        return None
    budget = _result_budget(max_nnz)
    if op in ("null", "rref"):
        _check_result_budget(op, coo, budget)
    b = None
    if rhs is not None:
        b = _array(rhs)
        if len(b.shape) not in (1, 2) or b.shape[0] != coo.shape[0]:
            raise UnsupportedDomainError("LinearSolve RHS shape does not match matrix rows")
        b2 = b if len(b.shape) == 2 else _from_entries({(i, 0): v for (i,), v in b.entries.items()}, (b.shape[0], 1))
        if not b2.shape[1]:
            return None
    native = _native_sparse(op, coo, budget, max_bytes, b2 if rhs is not None else None)
    if native is None:
        return None
    facts = Assumptions(current_assumptions(), assumptions)
    conditions = list(_SOURCE_DOMAIN.get())
    m, n = coo.shape
    if op == "rank":
        return _finish(native["value"], facts, conditions, report, method=native["method"])
    if op == "rref":
        return _finish(_from_triplets(native["value"], coo.shape), facts, conditions, report, rank=native["rank"],
                       pivots=native["pivots"], method=native["method"])
    if op == "null":
        return _finish(_from_triplets(native["value"], (native["nullity"], n)), facts, conditions, report,
                       rank=native["rank"], nullity=native["nullity"], method=native["method"])
    if native["value"] is None:
        raise UnsupportedDomainError("LinearSolve: inconsistent system on the generic coefficient domain")
    rows, cols, values = native["value"]
    value = (_from_entries(dict(zip(((i,) for i in rows), values)), (n,)) if len(b.shape) == 1
             else _from_triplets((rows, cols, values), (n, b.shape[1])))
    return _finish(value, facts, conditions, report, rank=native["rank"], methods=[native["method"]] * b2.shape[1])


def independent_rows(matrix, *, modulus=None):
    """Zero-based indices of the first maximal set of linearly independent rows, by elimination modulo a prime.

    ``matrix`` is a list of rows, a SparseArray, a CooMatrix or zero-based triplets ``(rows, cols, values,
    (m, n))`` with Python ints or exact rationals as values. Rows independent modulo p are independent over Q, so
    the selected rows are always independent; they span all rows unless p divides a minor of the rank (for the
    default p = 2^61-1 this is very unlikely; pass another prime to check). Use it to cut an overdetermined system
    to a square-ish one before exact elimination.
    """
    p = str(CHECK_PRIME if modulus is None else _integer(modulus))
    if isinstance(matrix, CooMatrix):
        return api._core.mod_matrix("rows", (matrix.rows, matrix.cols, matrix.values), *matrix.shape, p)
    if isinstance(matrix, tuple) and len(matrix) == 4:
        rows, cols, values, shape = matrix
        m, n = (_integer(k) for k in shape)
        return api._core.mod_matrix("rows", (rows, cols, values), m, n, p)
    if isinstance(matrix, PackedMatrix):
        matrix = matrix.normal()
    if isinstance(matrix, SparseArray):
        if len(matrix.shape) != 2:
            raise UnsupportedDomainError("independent_rows: expected a matrix")
        return api._core.mod_matrix("rows", _triplets(matrix), *matrix.shape, p)
    if not isinstance(matrix, (list, tuple)) or not matrix or not all(isinstance(r, (list, tuple)) for r in matrix):
        raise UnsupportedDomainError("independent_rows: expected a list of rows, a SparseArray or triplets")
    n = len(matrix[0])
    if any(len(r) != n for r in matrix):
        raise UnsupportedDomainError("independent_rows: ragged matrix")
    return api._core.mod_matrix("rows", [list(r) for r in matrix], len(matrix), n, p)


def row_reduce(matrix, *, assumptions=None, report=False, method="auto", max_nnz=None, max_bytes=None):
    """Exact RREF over Q(i)(parameters), preserving sparse output for sparse input."""
    if isinstance(matrix, CooMatrix):
        done = _coo_call("rref", matrix, None, assumptions, report, method, max_nnz, max_bytes)
        if done is not None:
            return done
        matrix = matrix.to_sparse()
    fast = _rational("rref", matrix, assumptions=assumptions, report=report) if method == "auto" else None
    if fast is not None:
        return fast["result"]
    a, facts, conditions = _prepare(matrix, assumptions)
    budget = _result_budget(max_nnz)
    _check_result_budget("rref", a, budget)
    native = _native_sparse("rref", a, budget, max_bytes) if method == "auto" else None
    if native is not None:
        value = _from_triplets(native["value"], a.shape)
        return _finish(value if isinstance(matrix, SparseArray) else value.normal(max_elements=a.shape[0]*(a.shape[1]+1)),
                       facts, conditions, report, rank=native["rank"], pivots=native["pivots"], method=native["method"])
    xs, sol, free, rank, used = _homogeneous(a, method, conditions)
    entries = {}
    pivots = [j for j, x in enumerate(xs) if x not in free]
    columns = {x: j for j, x in enumerate(xs)}
    free_set = set(free)
    for i, j in enumerate(pivots):
        entries[i, j] = api.number(1)
        for x in set(api.free_symbols(sol[xs[j]])) & free_set:
            entries[i, columns[x]] = -api.coeff(sol[xs[j]], x, 1)
        if len(entries) > budget:
            raise UnsupportedDomainError(f"RowReduce: the result exceeds max_nnz = {budget} nonzeros")
    value = SparseArray(entries, a.shape)
    return _finish(value if isinstance(matrix, SparseArray) else value.normal(max_elements=a.shape[0]*(a.shape[1]+1)),
                   facts, conditions, report, rank=rank, pivots=pivots, method=used)


def matrix_rank(matrix, *, assumptions=None, report=False, method="auto", max_bytes=None):
    """Exact generic rank with optional sufficient pivot and input-domain conditions."""
    if isinstance(matrix, CooMatrix):
        done = _coo_call("rank", matrix, None, assumptions, report, method, None, max_bytes)
        if done is not None:
            return done
        matrix = matrix.to_sparse()
    fast = _rational("rank", matrix, assumptions=assumptions, report=report) if method == "auto" else None
    if fast is not None:
        return fast["result"]
    a, facts, conditions = _prepare(matrix, assumptions)
    native = _native_sparse("rank", a, MAX_RESULT_NNZ, max_bytes) if method == "auto" else None
    if native is not None:
        return _finish(native["value"], facts, conditions, report, method=native["method"])
    _, _, _, rank, used = _homogeneous(a, method, conditions)
    return _finish(rank, facts, conditions, report, method=used)


def null_space(matrix, *, assumptions=None, report=False, method="auto", max_nnz=None, max_bytes=None):
    """Rows forming a deterministic right-nullspace basis; A times each row vector is zero.

    ``max_nnz`` (default MAX_RESULT_NNZ) bounds the nonzeros of the result; for rational input a bound from the
    rank modulo a prime is checked before eliminating. ``max_bytes`` (default MAX_BYTES, a quarter of physical
    memory) bounds the estimated working copy and result of the native rational path.
    """
    if isinstance(matrix, CooMatrix):
        done = _coo_call("null", matrix, None, assumptions, report, method, max_nnz, max_bytes)
        if done is not None:
            return done
        matrix = matrix.to_sparse()
    fast = _rational("null", matrix, assumptions=assumptions, report=report) if method == "auto" else None
    if fast is not None:
        return fast["result"]
    a, facts, conditions = _prepare(matrix, assumptions)
    budget = _result_budget(max_nnz)
    _check_result_budget("null", a, budget)
    native = _native_sparse("null", a, budget, max_bytes) if method == "auto" else None
    if native is not None:
        value = _from_triplets(native["value"], (native["nullity"], a.shape[1]))
        return _finish(value if isinstance(matrix, SparseArray) else value.normal(max_elements=(native["nullity"]+1)*a.shape[1]),
                       facts, conditions, report, rank=native["rank"], nullity=native["nullity"], method=native["method"])
    xs, sol, free, rank, used = _homogeneous(a, method, conditions)
    columns, free_rows = {x: j for j, x in enumerate(xs)}, {f: i for i, f in enumerate(free)}
    entries = {(i, columns[f]): api.number(1) for f, i in free_rows.items()}
    for x, value in sol.items():
        for f in set(api.free_symbols(value)) & set(free_rows):
            entries[free_rows[f], columns[x]] = api.coeff(value, f, 1)
        if len(entries) > budget:
            raise UnsupportedDomainError(f"NullSpace: the result exceeds max_nnz = {budget} nonzeros")
    value = SparseArray(entries, (len(free), a.shape[1]))
    return _finish(value if isinstance(matrix, SparseArray) else value.normal(max_elements=(len(free)+1)*a.shape[1]), facts, conditions, report,
                   rank=rank, nullity=len(free), method=used)


def linear_solve(matrix, rhs=None, *, assumptions=None, report=False, method="auto", max_nnz=None, max_bytes=None):
    """Solve A X=B exactly, choosing zero free coordinates; vector or multiple RHS.

    Inconsistent systems raise E_UNSUPPORTED_DOMAIN. With no RHS, build a bounded
    reusable exact inverse operator for a nonsingular square matrix.
    """
    if isinstance(matrix, CooMatrix) and rhs is not None:
        done = _coo_call("solve", matrix, rhs, assumptions, report, method, max_nnz, max_bytes)
        if done is not None:
            return done
        matrix = matrix.to_sparse()
    if rhs is None:
        return LinearSolveFunction(matrix if not isinstance(matrix, CooMatrix) else matrix.to_sparse(),
                                   assumptions=assumptions, method=method)
    fast = _rational("solve", matrix, rhs, assumptions=assumptions, report=report) if method == "auto" else None
    if fast is not None:
        return fast["result"]
    # Polynomial source entries have no denominator restrictions. Active user
    # assumptions retain the generic specialization path, including singular strata.
    active = current_assumptions()
    if method == "auto" and assumptions is None and not active.predicates:
        native = api._core.polynomial_matrix_solve(matrix, rhs)
        if native is not None:
            value = native["value"]
            condition = api.ne(native["determinant"], 0)
            conditions = list(_SOURCE_DOMAIN.get()) + [condition]
            count = 1 if not isinstance(rhs[0], (list, tuple)) else len(rhs[0])
            return _finish(value, active, conditions, report, rank=native["rank"],
                           methods=["polynomial_fflu"] * count,
                           _unknown_conditions=(condition,) if native["unconstrained_polynomial"] else ())
    a, facts, conditions = _prepare(matrix, assumptions)
    b = _array(rhs)
    if len(b.shape) not in (1, 2) or b.shape[0] != a.shape[0]:
        raise UnsupportedDomainError("LinearSolve RHS shape does not match matrix rows")
    if any(not _field(v) for v in b.entries.values()):
        raise UnsupportedDomainError("LinearSolve RHS must be in Q(i)(parameters)")
    # Apply the same domain checks and parameter specialization to the RHS.
    bm = b if len(b.shape) == 2 else SparseArray((((i, 0), v) for (i,), v in b.entries.items()), (b.shape[0], 1))
    bm, _, bc = _prepare(bm, assumptions)
    conditions.extend(bc)
    native = _native_sparse("solve", a, _result_budget(max_nnz), max_bytes, bm) if method == "auto" and bm.shape[1] else None
    if native is not None:
        if native["value"] is None:
            raise UnsupportedDomainError("LinearSolve: inconsistent system on the generic coefficient domain")
        rows, cols, values = native["value"]
        if len(b.shape) == 1:
            value = _from_entries(dict(zip(((i,) for i in rows), values)), (a.shape[1],))
        else:
            value = _from_triplets((rows, cols, values), (a.shape[1], bm.shape[1]))
        return _finish(value if isinstance(rhs, SparseArray) else value.normal(max_elements=(a.shape[1]+1)*bm.shape[1]),
                       facts, conditions, report, rank=native["rank"], methods=[native["method"]] * bm.shape[1])
    xs = _unknowns(a, bm.entries.values())
    eqs = _equations(a, xs)
    if not xs:
        if bm.entries:
            raise UnsupportedDomainError("inconsistent zero-column system")
        shape = (0,) if len(b.shape) == 1 else (0, bm.shape[1])
        value = SparseArray({}, shape)
        if not isinstance(rhs, SparseArray):
            value = value.normal()
        return _finish(value, facts, conditions, report, rank=0, method="empty")
    symbolic = any(api.free_symbols(v) for v in a.entries.values())
    output, used, rank = {}, [], None
    if bm.shape[1] == 0:
        empty_sol = solve_linear(eqs, xs, method=method)
        rank = empty_sol.rank
        if symbolic:
            pivots = empty_sol.nonzero_pivots if empty_sol.method == "elimination" else api._core.linear_pivot_conditions(eqs, xs)
            conditions.extend(api.ne(p, 0) for p in pivots)
    for k in range(bm.shape[1]):
        api.check_abort()
        sol = solve_linear([e - bm[i, k] for i, e in enumerate(eqs)], xs, method=method)
        if not sol.consistent:
            raise UnsupportedDomainError("LinearSolve: inconsistent system on the generic coefficient domain")
        if symbolic and k == 0:
            pivots = sol.nonzero_pivots if sol.method == "elimination" else api._core.linear_pivot_conditions(eqs, xs)
            conditions.extend(api.ne(p, 0) for p in pivots)
        rank = sol.rank
        used.append(sol.method)
        zeros = {x: api.number(0) for x in sol.free}
        for j, x in enumerate(xs):
            output[(j,) if len(b.shape) == 1 else (j, k)] = api.substitute(sol.get(x, api.number(0)), zeros)
    shape = (len(xs),) if len(b.shape) == 1 else (len(xs), bm.shape[1])
    value = SparseArray(output, shape)
    sparse = isinstance(rhs, SparseArray)
    return _finish(value if sparse else value.normal(), facts, conditions, report, rank=rank, methods=used)


class LinearSolveFunction:
    """Reusable exact inverse operator for square matrices up to 64 by 64.

    Construction solves for the inverse with the existing engine; subsequent
    calls multiply it by the RHS. This is not a numerical LU factorization.
    """
    def __init__(self, matrix, *, assumptions=None, method="auto"):
        a = _matrix(matrix)
        n, m = a.shape
        if n != m or n > 64:
            raise UnsupportedDomainError("reusable LinearSolve requires a square matrix of order <=64")
        direct = _rational("inverse", matrix, assumptions=assumptions, report=True) if method == "auto" else None
        if direct is not None:
            r = solved = direct["result"]
        else:
            with assuming(assumptions):
                r = matrix_rank(a, report=True)
                if r["value"] != n:
                    raise UnsupportedDomainError("reusable LinearSolve requires a nonsingular matrix")
                solved = linear_solve(a, _identity(n), report=True, method=method)
        self._inverse = _array(solved["value"])
        self._dense_inverse = self._inverse.normal() if isinstance(self._inverse, SparseArray) else self._inverse
        self.conditions = tuple(dict.fromkeys(r["conditions"] + solved["conditions"]))
        self.assumptions = tuple(solved["assumptions"])
        self.shape = a.shape

    def __repr__(self):
        return f"LinearSolveFunction(shape={self.shape}, conditions={self.conditions + self.assumptions})"

    def __call__(self, rhs, *, report=False):
        """Apply the cached exact inverse, checking its captured domain under current facts."""
        facts = Assumptions(current_assumptions())
        value = matrix_dot(self._inverse if isinstance(rhs, SparseArray) or self.shape[0] == 0 else self._dense_inverse, rhs)
        if not isinstance(rhs, SparseArray) and isinstance(value, SparseArray):
            value = value.normal()
        return _finish(value, facts, self.conditions + self.assumptions, report, method="cached_inverse")


def coefficient_arrays(polynomials, variables):
    """Sparse coefficient tensors in total-degree order, with sorted variable slots.

    For a polynomial list, degree d has shape (len(polys), len(vars), ... d
    times). Contract its last d slots against vars to reconstruct that part.
    A scalar input omits the polynomial axis and has a scalar constant term.
    """
    from .calculus import Equation
    vs = [_scalar(x) for x in variables]
    if any(x.kind != "symbol" for x in vs) or len(set(vs)) != len(vs):
        raise UnsupportedDomainError("CoefficientArrays variables must be distinct explicit symbols")
    multiple = isinstance(polynomials, (list, tuple))
    polys = list(polynomials) if multiple else [polynomials]
    polys = [p.lhs - p.rhs if isinstance(p, Equation) else _scalar(p) for p in polys]
    records = api._core.coefficient_tensors(polys, vs, multiple)
    result = []
    for record in records:
        if isinstance(record, api.Expr):
            result.append(record)
        else:
            # Only the native extractor creates these fresh dictionaries: it
            # checks shape, degree, index, context and entry budgets before return.
            shape, entries = record
            value = object.__new__(SparseArray)
            value.shape = tuple(shape)
            value.entries = MappingProxyType(entries)
            result.append(value)
    return result


def matrix_dot(left, right, *, compact=None):
    """Exact contraction. Large dense rational matrices stay compact by default.

    ``normal(result)`` materializes lists; ``compact=False`` forces list output.
    ``compact=True`` requests packed storage for any eligible rank-two result.
    """
    if compact not in (None, True, False):
        raise UnsupportedDomainError("compact must be None, True or False")
    if isinstance(left, PackedMatrix) or isinstance(right, PackedMatrix):
        if isinstance(right, (list, tuple)) and right and not isinstance(right[0], (list, tuple)):
            return matrix_dot(normal(left), right, compact=False)
        value = packed_matrix(left) @ packed_matrix(right)
        return value.normal() if compact is False else value
    threshold = 0 if compact is False else 1 if compact is True else COMPACT_MATRIX_ENTRIES
    fast = _rational("dot", left, right, compact_threshold=threshold)
    if fast is not None:
        return fast["result"]
    a, b = _array(left), _array(right)
    if a.shape[-1] != b.shape[0]:
        raise UnsupportedDomainError("Dot: incompatible contracted dimensions")
    groups = {}
    for k, v in b.entries.items():
        groups.setdefault(k[0], []).append((k[1:], v))
    data = {}
    operations = 0
    for k, v in a.entries.items():
        api.check_abort()
        for tail, w in groups.get(k[-1], ()):
            index = k[:-1] + tail
            data[index] = data.get(index, 0) + v*w
            operations += 1
            if len(data) > MAX_NNZ or operations > 2000000:
                raise UnsupportedDomainError("Dot sparse fill/operation budget exceeded")
    shape = a.shape[:-1] + b.shape[1:]
    data = {k: api.together(v) if _field(v) else api.expand(v) for k, v in data.items()}
    if not shape:
        return data.get((), api.number(0))
    value = SparseArray(data, shape)
    return value if isinstance(left, SparseArray) or isinstance(right, SparseArray) else value.normal()


def matrix_transpose(matrix):
    """Transpose a rank-two exact matrix, preserving sparse storage."""
    a = _matrix(matrix)
    value = SparseArray((((j, i), v) for (i, j), v in a.entries.items()), a.shape[::-1])
    return value if isinstance(matrix, SparseArray) else value.normal()


def _identity(n):
    return SparseArray({(i, i): 1 for i in range(n)}, (n, n))


def _symbolic(op, matrix, assumptions, report):
    """Native exact det/inverse over Q(symbols) (cpp/linear/symbolic_matrix.hpp: Bareiss fraction-free elimination
    on the polynomial matrix, one gcd per inverse entry) for dense input without assumptions; None otherwise."""
    if assumptions is not None or current_assumptions().predicates:
        return None
    if isinstance(matrix, SparseArray):
        if len(matrix.shape) != 2 or matrix.shape[0] != matrix.shape[1] or matrix.shape[0] > 64:
            return None
        n = matrix.shape[0]
        zero = api.number(0)
        entries = [matrix.entries.get((i, j), zero) for i in range(n) for j in range(n)]
    elif isinstance(matrix, (list, tuple)) and matrix and all(isinstance(r, (list, tuple)) for r in matrix):
        n = len(matrix)
        if n > 64 or any(len(r) != n for r in matrix):
            return None
        entries = [v for r in matrix for v in r]
        if not all(type(v) is api.Expr for v in entries):
            try:
                entries = [v if isinstance(v, api.Expr) else _scalar(v) for v in entries]
            except UnsupportedDomainError:
                return None
    else:
        return None
    native = api._core.symbolic_matrix(op, entries, n)
    if native is None:
        return None
    conditions = list(_SOURCE_DOMAIN.get())
    if not native[-1]:                      # source denominators: their domain conditions, as _prepare keeps them
        from .domain import domain_info
        for v in entries:
            if v.kind != "number":
                conditions.extend(domain_info(v).conditions())
    facts = current_assumptions()
    if op == "det":
        return native[0] if not conditions and not report else _finish(native[0], facts, conditions, report)
    values, det = native[0], native[1]
    rows = [values[i * n:(i + 1) * n] for i in range(n)]
    value = SparseArray({(i, j): v for i, r in enumerate(rows) for j, v in enumerate(r) if v != 0}, (n, n)) \
        if isinstance(matrix, SparseArray) else rows
    if not report:
        # det != 0 is carried by the entries themselves (each is a quotient by a factor of det, as Mathematica's
        # Inverse): only the source restrictions are announced
        return _finish(value, facts, conditions, report) if conditions else value
    unknown = ()
    if api.free_symbols(det):
        condition = api.ne(det, 0)
        conditions.append(condition)
        unknown = (condition,)
    return _finish(value, facts, conditions, report, _unknown_conditions=unknown, method="fraction_free")


def matrix_inverse(matrix, *, assumptions=None, report=False):
    """Exact square inverse, rejecting singular matrices and retaining generic conditions."""
    fast = _rational("inverse", matrix, assumptions=assumptions, report=report)
    if fast is not None:
        return fast["result"]
    native = _symbolic("inverse", matrix, assumptions, report)
    if native is not None:
        return native
    a, facts, conditions = _prepare(matrix, assumptions)
    if a.shape[0] != a.shape[1]:
        raise UnsupportedDomainError("Inverse requires a square matrix")
    r = matrix_rank(a, assumptions=assumptions, report=True)
    if r["value"] != a.shape[0]:
        raise UnsupportedDomainError("Inverse: singular matrix")
    r = linear_solve(a, _identity(a.shape[0]), assumptions=assumptions, report=True)
    value = r["value"] if isinstance(matrix, SparseArray) else r["value"].normal()
    return _finish(value, facts, conditions + r["conditions"], report, method="linear_solve")


def matrix_power(matrix, exponent, *, assumptions=None, report=False):
    """Exact integer matrix power by squaring; negative powers require an inverse."""
    n = _integer(exponent)
    if abs(n) > 1000000:
        raise UnsupportedDomainError("MatrixPower exponent exceeds 1000000")
    fast = _rational("power", matrix, exponent=n, assumptions=assumptions, report=report)
    if fast is not None:
        return fast["result"]
    a, facts, conditions = _prepare(matrix, assumptions)
    if a.shape[0] != a.shape[1]:
        raise UnsupportedDomainError("MatrixPower requires a square matrix")
    if n < 0:
        r = matrix_inverse(a, assumptions=assumptions, report=True)
        a, n = r["value"], -n
        conditions.extend(r["conditions"])
    result = _identity(a.shape[0])
    while n:
        if n & 1:
            result = matrix_dot(result, a)
        n //= 2
        if n:
            a = matrix_dot(a, a)
    return _finish(result if isinstance(matrix, SparseArray) else result.normal(), facts, conditions, report)


def matrix_det(matrix, *, assumptions=None, report=False):
    """Exact determinant by fraction-free elimination, including the empty determinant 1."""
    fast = _rational("det", matrix, assumptions=assumptions, report=report)
    if fast is not None:
        return fast["result"]
    native = _symbolic("det", matrix, assumptions, report)
    if native is not None:
        return native
    a, facts, conditions = _prepare(matrix, assumptions)
    n, m = a.shape
    if n != m:
        raise UnsupportedDomainError("Det requires a square matrix")
    # Sparse Bareiss; unlike cofactor expansion this does not grow factorially.
    rows = [dict() for _ in range(n)]
    for (i, j), v in a.entries.items():
        rows[i][j] = api.together(v)
    previous, sign = api.number(1), 1
    for k in range(n - 1):
        api.check_abort()
        pivot = next((i for i in range(k, n) if rows[i].get(k, 0) != 0), None)
        if pivot is None:
            return _finish(api.number(0), facts, conditions, report)
        if pivot != k:
            rows[k], rows[pivot] = rows[pivot], rows[k]
            sign = -sign
        p = rows[k][k]
        for i in range(k + 1, n):
            q = rows[i].get(k, 0)
            cols = set(rows[i]) | (set(rows[k]) if q != 0 else set())
            rows[i] = {j: api.together((p*rows[i].get(j, 0) - q*rows[k].get(j, 0))/previous)
                       for j in cols if j > k}
        previous = p
        if sum(map(len, rows)) > MAX_NNZ:
            raise UnsupportedDomainError("Det sparse fill budget exceeded")
    value = api.together(sign * rows[-1].get(n-1, 0)) if n else api.number(1)
    return _finish(value, facts, conditions, report)


def lattice_reduce(matrix, *, transformation=False, method="flint", delta=None, eta=None, column_weights=None,
                   removal_bound=None, bkz=None, bkz_tours=None, bkz_max_nodes=10**6, bkz_pruning="auto"):
    """FLINT LLL of an integer row lattice; optionally return (basis, U), basis=U*A.

    method="textbook": exact LLL with delta 3/4 (Cohen 2.6.3), the basis Mathematica's LatticeReduce gives in most
    cases; the default "flint" is FLINT's fmpz_lll (delta 0.99, a stronger reduction).

    With delta, eta (FLINT defaults 0.99, 0.51), column_weights (positive rationals w_j: coordinate j is multiplied by
    w_j while reducing, and the returned vectors are unscaled, i.e. U.A) or removal_bound (FLINT
    fmpz_lll_with_removal: only the leading vectors whose Gram-Schmidt norm, in weighted coordinates, is at most the
    bound are returned, with the matching rows of U), FLINT's LLL runs with those parameters.

    bkz=beta (block size, at least 2) runs BKZ after LLL: tours over blocks of beta consecutive vectors, each
    replacing the block's first Gram-Schmidt vector by a shortest vector of the projected block (Schnorr-Euchner
    enumeration) when that is shorter by the factor sqrt(delta) (default 0.99), until a tour changes nothing or after
    bkz_tours tours. A block search past bkz_max_nodes nodes keeps its best vector so far. Larger beta gives shorter
    vectors at exponential cost: 10-20 is quick, 30-40 slow in high dimension. column_weights apply as for LLL;
    removal_bound does not combine with bkz. bkz_pruning: "auto" (linear pruning from block size 30 on, none
    below), "none", "linear" or a list of pruning coefficients (see short_vectors); pruned block searches, as in
    BKZ 2.0, find a short vector most of the time at a fraction of the cost.

    At most 1024 rows, 4096 columns and 65536 bits per entry. Exact verification checks
    U*A and det(U)=+-1. A foreign FLINT call is not cooperatively interruptible.
    """
    if any(v is not None for v in (delta, eta, column_weights, removal_bound, bkz)):
        if method != "flint":
            raise UnsupportedDomainError(
                "lattice_reduce: delta, eta, column_weights, removal_bound and bkz use method='flint'")
        bkz_options = None
        if bkz is not None:
            if removal_bound is not None or eta is not None:
                raise UnsupportedDomainError("lattice_reduce: bkz does not combine with removal_bound or eta")
            if isinstance(bkz, bool) or not isinstance(bkz, int) or bkz < 2:
                raise UnsupportedDomainError("lattice_reduce: bkz is a block size, an integer >= 2")
            tours = 0 if bkz_tours is None else int(bkz_tours)
            if tours < 1 and bkz_tours is not None:
                raise UnsupportedDomainError("lattice_reduce: bkz_tours must be positive")
            if isinstance(bkz_pruning, str) and bkz_pruning == "auto":
                bkz_pruning = "linear" if bkz >= 30 else None
            bkz_options = (int(bkz), tours, int(bkz_max_nodes), _pruning(bkz_pruning, "bkz_pruning"))
        return _lattice_reduce_params(matrix, transformation, delta, eta, column_weights, removal_bound, bkz_options)
    # Native LLL already validates shape, integer domain, bit limits and its
    # exact lattice certificate. Dense inputs need no sparse round trip.
    if isinstance(matrix, (list, tuple)) and all(isinstance(row, (list, tuple)) for row in matrix):
        rows = [[v if isinstance(v, api.Expr) else _scalar(v) for v in row] for row in matrix]
        if len({v.context.id for row in rows for v in row if v != 0}) > 1:
            raise UnsupportedDomainError("array entries must share one context")
        basis, u = api._core.lattice_reduce(rows, _lll_textbook(method))
        return (basis, u) if transformation else basis
    a = _matrix(matrix)
    if not 0 < a.shape[0] <= 1024 or not 0 < a.shape[1] <= 4096:
        raise UnsupportedDomainError("LatticeReduce supports 1..1024 rows and 1..4096 columns")
    for x in a.entries.values():
        if abs(_integer(x)).bit_length() > 65536:
            raise UnsupportedDomainError("LatticeReduce entry exceeds 65536 bits")
    basis, u = api._core.lattice_reduce(a.normal(), _lll_textbook(method))
    return (basis, u) if transformation else basis


def _exact_rational(x, what):
    if isinstance(x, api.Expr):
        q = x.to_python() if x.kind == "number" else None
    elif isinstance(x, bool) or isinstance(x, float):
        q = None
    else:
        q = Fraction(x) if isinstance(x, (int, Fraction)) else None
    if q is None or not isinstance(q, (int, Fraction)):
        raise UnsupportedDomainError(f"{what} must be an exact rational number")
    return Fraction(q)


def _lattice_reduce_params(matrix, transformation, delta, eta, column_weights, removal_bound, bkz_options=None):
    rows = _integer_rows(matrix, "LatticeReduce")
    n = len(rows[0])
    scale = [1] * n
    lcm = 1
    if column_weights is not None:
        weights = [_exact_rational(v, "a column weight") for v in column_weights]
        if len(weights) != n or any(v <= 0 for v in weights):
            raise UnsupportedDomainError("lattice_reduce: column_weights needs one positive weight per column")
        for v in weights:
            lcm = lcm * v.denominator // math.gcd(lcm, v.denominator)
        scale = [int(v * lcm) for v in weights]
    scaled = rows if all(c == 1 for c in scale) else [[x * c for x, c in zip(r, scale)] for r in rows]
    bound_sq = api.number(0)
    if removal_bound is not None:
        b = _exact_rational(removal_bound, "removal_bound")
        if b <= 0:
            raise UnsupportedDomainError("lattice_reduce: removal_bound must be positive")
        bound_sq = api.number(b * b * lcm * lcm)
    if bkz_options is not None:
        beta, tours, nodes, prune = bkz_options
        basis, u = api._core.bkz_reduce(scaled, beta, 0.99 if delta is None else float(delta), tours, nodes, prune)
    else:
        basis, u = api._core.lattice_reduce_params(scaled, 0.99 if delta is None else float(delta),
                                                   0.51 if eta is None else float(eta), bound_sq)
    if scaled is not rows:
        basis = matrix_dot(u, rows) if u else []
    return (basis, u) if transformation else basis


def howell_form(matrix, modulus):
    """The Howell form of an integer matrix over Z/m: its nonzero rows (entries in [0, m)).

    The row span over Z/m is that of the matrix, and for every j the rows that vanish in the first j columns span
    everything in the row span that vanishes there (FLINT fmpz_mat_howell_form_mod; m of any size).
    """
    return api._core.howell_form(_integer_rows(matrix, "HowellForm"), api.number(_integer(modulus)))


def congruence_kernel(matrix, modulus):
    """A Z-basis (Hermite normal form) of { z in Z^r : z.A = 0 mod m } for an r x c integer matrix A.

    From the Howell form of [A | I] over Z/m, with m Z^r added; no factorisation of m. The rows of a basis of the
    integer kernel modulo m, e.g. the integer combinations u with u.G integral for a rational G = A/m.
    """
    return api._core.congruence_kernel(_integer_rows(matrix, "CongruenceKernel"), api.number(_integer(modulus)))


def saturate(matrix):
    """A Z-basis, in Hermite normal form, of span_Q(rows) intersected with Z^n, for a rational matrix (any rank).

    RREF R over Q; with D the common denominator of R's non-pivot columns, the integer points are u.R with u in
    Z^rank and u.(D R) = 0 mod D, a congruence kernel solved by a Howell form modulo D. No LLL and no factorisation of
    the index: the A3 bootstrap system (79 x 389, D of 1340 bits) saturates in about 5 s.
    """
    return api._core.saturate(_integer_rows(matrix, "Saturate"))


def integer_kernel(matrix, *, reduce=False):
    """A Z-basis of { z in Z^r : z.A = 0 } (rows), from the unimodular transform of A's Hermite decomposition.

    reduce=True LLL-reduces the basis (FLINT), for short relations; it costs an LLL of the kernel's dimension.
    """
    kernel = api._core.integer_kernel(_integer_rows(matrix, "IntegerKernel"))
    return lattice_reduce(kernel) if reduce and kernel else kernel


def _enumeration_basis(lattice):
    return _integer_rows(lattice, "lattice enumeration")


LINEAR_PRUNING_STEPS = 64


def _pruning(pruning, what="pruning"):
    """Pruning coefficients for the native enumeration: [] for none, a step approximation of the line for
    "linear" (rounded up, so at least as permissive), or the given list."""
    if pruning is None or (isinstance(pruning, str) and pruning == "none"):
        return []
    if isinstance(pruning, str):
        if pruning != "linear":
            raise UnsupportedDomainError(f'{what} must be None, "none", "linear" or a list of coefficients')
        return [(j + 1) / LINEAR_PRUNING_STEPS for j in range(LINEAR_PRUNING_STEPS)]
    try:
        p = [float(_exact_rational(x, "a pruning coefficient")) if not isinstance(x, float) else x for x in pruning]
    except TypeError:
        raise UnsupportedDomainError(f'{what} must be None, "none", "linear" or a list of coefficients') from None
    if not p or any(not 0 < x <= 1 for x in p) or any(b < a for a, b in zip(p, p[1:])) or p[-1] != 1:
        raise UnsupportedDomainError(f"{what}: coefficients must be nondecreasing in (0, 1] and end with 1")
    return p


def _enumeration_options(pruning, trials, preprocess, seed):
    if isinstance(trials, bool) or not isinstance(trials, int) or trials < 1:
        raise UnsupportedDomainError("trials must be a positive integer")
    if preprocess is None:
        preprocess = 0
    if isinstance(preprocess, bool) or not isinstance(preprocess, int) or preprocess < 0 or preprocess == 1:
        raise UnsupportedDomainError("preprocess is None or a BKZ block size >= 2")
    return _pruning(pruning), int(trials), int(preprocess), int(seed)


def short_vectors(lattice, radius, *, max_count=1000, max_nodes=10**8, coefficients=False, pruning=None, trials=1,
                  preprocess=None, seed=0):
    """The nonzero vectors v of the row lattice with |v| <= radius, one of each pair +-v, shortest first.

    Schnorr-Euchner enumeration after LLL, with exact norms; at most max_count vectors (the shortest ones: the
    radius shrinks once more are found). Raises past max_nodes search nodes (all trials together). coefficients=True
    also returns the integer coefficients c with v = c.lattice.

    Pruning (Gama-Nguyen-Regev): pruning="linear" bounds the projected squared norm of the top d of k levels by
    d/k times the radius squared; a list p_0..p_{L-1} (nondecreasing, last 1) uses p[ceil(d L / k) - 1]. A pruned
    search is far cheaper but may miss vectors; trials=N repeats it on N re-randomized bases (random unimodular
    transforms, then reduction; seed fixes them) and merges the results, which is extreme pruning. preprocess=beta
    BKZ-reduces each basis with block size beta first (LLL otherwise). Without pruning the result is complete.
    """
    r = _exact_rational(radius, "radius")
    if r < 0:
        raise UnsupportedDomainError("short_vectors: the radius must be non-negative")
    options = _enumeration_options(pruning, trials, preprocess, seed)
    vs, cs = api._core.enumerate_lattice(_enumeration_basis(lattice), None, api.number(r * r), int(max_count),
                                         int(max_nodes), *options)
    return (vs, cs) if coefficients else vs


def closest_vector(lattice, target, *, radius=None, max_nodes=10**8, coefficients=False, pruning=None, trials=1,
                   preprocess=None, seed=0):
    """(v, |v - target|^2): a lattice vector closest to the rational target, by Schnorr-Euchner enumeration.

    Without a radius the search starts from Babai's nearest-plane point, so the closest vector is always found (at
    exponential cost in the dimension in the worst case; max_nodes bounds it). With a radius, None is returned when
    no lattice vector lies within it. coefficients=True adds c with v = c.lattice. pruning, trials, preprocess and
    seed as for short_vectors: with pruning the result is the closest vector found (at least as close as Babai's
    point when there is no radius), not necessarily the closest one.
    """
    t = [api.number(_exact_rational(x, "a target entry")) for x in target]
    r_sq = api.number(-1) if radius is None else api.number(_exact_rational(radius, "radius") ** 2)
    options = _enumeration_options(pruning, trials, preprocess, seed)
    vs, cs = api._core.enumerate_lattice(_enumeration_basis(lattice), t, r_sq, 1, int(max_nodes), *options)
    if not vs:
        return None
    v = vs[0]
    d = sum(((x - y) ** 2 for x, y in zip(v, t)), api.number(0))
    return (v, d, cs[0]) if coefficients else (v, d)


def affine_integer_points(generators, x0, *, weights=None, t_weight=1, method="flint", delta=None, eta=None,
                          bkz=None):
    """The integer points x = t x0 + sum_k z_k B_k (t, z_k integers) of an affine family, reduced.

    generators: the rows B_k (rational); x0: the rational particular point. Returns a dict:
    - "basis": a Z-basis (Hermite form) of the lattice of (x, t) with x integral, x in span(B, x0) and t an
      integer (saturate of [B | 0; x0 | 1]);
    - "reduced": its LLL-reduced basis, with coordinates multiplied by weights (one per coordinate of x) and t by
      t_weight while reducing, returned unscaled; the last entry of each row is t (bkz=beta: BKZ with that block
      size instead of LLL, see lattice_reduce);
    - "coefficients": for each reduced vector, its rational coefficients (z_1, ..., z_r, t) on the generators;
    - "candidates": the reduced vectors with t != 0, as (x, t, factor_integer(|t|)).
    This is the two-stage LLL of the A3 bootstrap (saturation, then reduction) without the large embedding.
    """
    from .numbertheory import factor_integer
    b = [list(r) for r in generators]
    n = len(x0)
    if any(len(r) != n for r in b):
        raise UnsupportedDomainError("affine_integer_points: generators and x0 need the same length")
    rows = [list(r) + [0] for r in b] + [list(x0) + [1]]
    basis = saturate(rows)
    w = None
    if weights is not None or t_weight != 1:
        w = list(weights) if weights is not None else [1] * n
        if len(w) != n:
            raise UnsupportedDomainError("affine_integer_points: one weight per coordinate of x0")
        w = w + [t_weight]
    if w is None and delta is None and eta is None and bkz is None:
        reduced = lattice_reduce(basis, method=method)
    else:
        reduced = lattice_reduce(basis, column_weights=w, delta=delta, eta=eta, bkz=bkz)
    # coefficients: solve against the generators on independent columns of [B | 0; x0 | 1]
    cols = independent_rows(matrix_transpose(rows))
    square = [[r[j] for j in cols] for r in rows]
    inv = matrix_inverse(square)
    coeffs = matrix_dot([[v[j] for j in cols] for v in reduced], inv) if reduced else []
    candidates = []
    for v in reduced:
        t = v[-1]
        if t != 0:
            candidates.append((v[:-1], t, factor_integer(abs(int(t)))))
    return {"basis": basis, "reduced": reduced, "coefficients": coeffs, "candidates": candidates}


def _lll_textbook(method) -> bool:
    if method not in ("flint", "textbook"):
        raise UnsupportedDomainError('lattice_reduce: method must be "flint" or "textbook"')
    return method == "textbook"


def script_sparse(entries, shape, default=0):
    """One-based explicit rules, with a zero default only."""
    from .script import Rule
    if _scalar(default) != 0:
        raise UnsupportedDomainError("SparseArray currently requires default zero")
    if not isinstance(entries, list) or any(not isinstance(r, Rule) or not isinstance(r[0], list) for r in entries):
        raise UnsupportedDomainError("SparseArray requires explicit index-list rules and dimensions")
    return SparseArray(((tuple(_integer(i)-1 for i in r[0]), r[1]) for r in entries), shape)


# ------------------------------------------------------------------------------------------------ exact eigensystems

def _ordered_values(values):
    """Indices of exact numeric eigenvalues in Mathematica's Eigenvalues order: decreasing absolute value, ties by
    increasing real part, then decreasing imaginary part (I before -I, -1 before 1, a conjugate pair with the positive
    imaginary part first). None when a value has free symbols (then the factor order is kept, as Mathematica keeps
    its symbolic order)."""
    if any(api.free_symbols(v) for v in values):
        return None
    keys = []
    for v in values:
        z = complex(api.evaluate(v, backend="arb", digits=30))
        keys.append((-round(abs(z), 12), round(z.real, 12), -round(z.imag, 12)))
    return sorted(range(len(values)), key=lambda i: keys[i])


def _null_rows(F, M, ncols, simplest=False):
    """Mathematica's NullSpace basis of {v : M v = 0}: from the reduced row echelon form, one vector per free
    column with that coordinate 1 and the other free ones 0, the free columns in decreasing order. ``simplest``
    chooses the pivot with the fewest leaves (expressions; the echelon form is the same, only its writing changes)."""
    M = [list(r) for r in M]
    pivots, r = [], 0
    for c in range(ncols):
        cand = [i for i in range(r, len(M)) if not F.is_zero(M[i][c])]
        if not cand:
            continue
        p = min(cand, key=lambda i: api.leaf_count(M[i][c])) if simplest else cand[0]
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
    basis = []
    for f in reversed([c for c in range(ncols) if c not in pivots]):
        v = [F.zero] * ncols
        v[f] = F.one
        for row, p in zip(M[:r], pivots):
            v[p] = F.neg(row[f])
        basis.append(v)
    return basis


def _integral_vector(v):
    """A vector of rationals times the lcm of its denominators (Mathematica's NullSpace over Q); others unchanged."""
    from math import lcm
    qs = [linsys_rational(x) for x in v]
    if any(q is None for q in qs):
        return v
    m = lcm(*[q.denominator for q in qs]) if qs else 1
    return [api.number(int(q * m)) for q in qs] if m != 1 else v


def linsys_rational(x):
    from .linsys import _rational as rational
    return rational(x)


def _eigen_rational(A):
    """[(value, [vectors], multiplicity)] of a rational matrix: per irreducible factor m of the characteristic
    polynomial, the eigenvectors of one formal root z are a nullspace over K = Q[z]/(m) (exact, no zero tests), then
    each conjugate is substituted (rationals, radicals, root objects reduced to single roots as Mathematica does)."""
    from . import linsys
    from .algebraic import root_reduce
    n = len(A)
    out = []
    for m, mult in linsys._factor_q(linsys._charpoly_q(A)):
        F = linsys._NumberField(m)
        z = F._gen()
        N = [[F.sub(F.const(A[i][j]), z if i == j else F.zero) for j in range(n)] for i in range(n)]
        basis = _null_rows(F, N, n)
        for lam, _, _ in linsys._conjugates(m, False):
            vecs = []
            for v in basis:
                vec = [linsys._elem_value(c, lam) for c in v]
                if F.d >= 3:
                    vec = [x if x.kind == "number" else root_reduce(x) for x in vec]
                vecs.append(_integral_vector(vec) if F.d == 1 else vec)
            out.append((lam, vecs, mult))
    return out


def _eigen_expr(A):
    """The same over Q(i)(parameters) with eigenvalues from linear and quadratic characteristic factors (the
    kernel's zero test decides the echelon form)."""
    from . import linsys
    from .script import _eigenvalues
    F = linsys._ExprField()
    n = len(A)
    A = [[api._as_expr(x) for x in r] for r in A]
    out = []
    for lam in _eigenvalues(A):
        for k, (mu, vecs, s) in enumerate(out):
            if F.is_zero(mu - lam):
                out[k] = (mu, vecs, s + 1)
                break
        else:
            N = [[F.sub(A[i][j], lam if i == j else F.zero) for j in range(n)] for i in range(n)]
            basis = _null_rows(F, N, n, simplest=True)
            vecs = [[api.together(x) for x in v] for v in basis]
            if not any(api.free_symbols(x) for v in vecs for x in v):
                vecs = [_integral_vector(v) for v in vecs]
            out.append((lam, vecs, 1))
    return out


def exact_eigensystem(matrix):
    """``(values, vectors)`` of a square exact matrix as Mathematica's ``Eigensystem``: every eigenvalue repeated by
    its algebraic multiplicity, each with its eigenvectors (a NullSpace basis of A - lambda I, the free coordinate 1,
    rational vectors cleared of denominators) and zero vectors where the geometric multiplicity is smaller.
    Numeric eigenvalues are ordered by decreasing absolute value (ties: decreasing argument).

    Rational matrices work over the number field of each irreducible characteristic factor (``root`` objects for
    degree >= 3); matrices with parameters or Gaussian entries need linear and quadratic characteristic factors.

    >>> exact_eigensystem([[2, 1], [1, 2]])
    ([3, 1], [[1, 1], [-1, 1]])"""
    from . import linsys
    a = _matrix(matrix)
    n, m = a.shape
    if n != m:
        raise UnsupportedDomainError("Eigensystem requires a square matrix")
    if n == 0:
        return [], []
    rows = a.normal()
    if all(linsys._rational(x) is not None for r in rows for x in r):
        groups = _eigen_rational([[linsys._rational(x) for x in r] for r in rows])
    else:
        groups = _eigen_expr(rows)
    order = _ordered_values([g[0] for g in groups])
    if order is not None:
        groups = [groups[i] for i in order]
    zero = [api.number(0)] * n
    values, vectors = [], []
    for lam, vecs, s in groups:
        values += [lam] * s
        vectors += vecs[:s] + [list(zero) for _ in range(s - len(vecs))]
    return values, vectors


def exact_eigenvectors(matrix):
    """The eigenvectors of ``exact_eigensystem`` (a list of vectors, as Mathematica's ``Eigenvectors``)."""
    return exact_eigensystem(matrix)[1]


def _integer_rows(matrix, where):
    """Dense rows of exact integer Exprs from lists, SparseArray, PackedMatrix or CooMatrix."""
    if isinstance(matrix, CooMatrix):
        matrix = matrix.to_sparse()
    if isinstance(matrix, PackedMatrix):
        matrix = matrix.normal()
    if isinstance(matrix, SparseArray):
        if len(matrix.shape) != 2:
            raise UnsupportedDomainError(f"{where}: expected a matrix")
        m, n = matrix.shape
        zero = api.number(0)
        rows = [[zero] * n for _ in range(m)]
        for (i, j), v in matrix.entries.items():
            rows[i][j] = v
        return rows
    if not isinstance(matrix, (list, tuple)) or not matrix or not all(isinstance(r, (list, tuple)) for r in matrix):
        raise UnsupportedDomainError(f"{where}: expected a nonempty list of rows")
    cache = {}

    def num(v):
        if isinstance(v, api.Expr):
            return v
        if isinstance(v, int) and not isinstance(v, bool):
            e = cache.get(v)
            if e is None:
                e = cache[v] = api.number(v)
            return e
        return _scalar(v)
    return [[num(v) for v in r] for r in matrix]


def hermite_decomposition(matrix):
    """(U, H): the Hermite normal form H of an integer matrix and a unimodular U with U.A = H.

    Mathematica's HermiteDecomposition. H has its nonzero rows first, positive pivots and entries above each pivot in
    [0, pivot); it is unique. U is not unique, so it can differ from Mathematica's (U.A = H and det U = +-1 hold).
    H uses FLINT's Pernet-Stein algorithm; U is the transform of A restricted to H's pivot columns (full column rank),
    so rank-deficient inputs stay fast: a 390 x 80 matrix of rank 60 takes 0.4 s.
    """
    u, h = api._core.hermite_decomposition(_integer_rows(matrix, "HermiteDecomposition"), True)
    return u, h


def hermite_normal_form(matrix, *, modulus=None):
    """The Hermite normal form H of an integer matrix, without the transformation (see hermite_decomposition).

    modulus=D, a positive multiple of the lattice determinant (full column rank, at least as many rows as columns),
    uses FLINT's modular algorithm (Domich-Kannan-Trotter). D is the caller's guarantee: with a wrong D the result
    is the Hermite form of the larger lattice L + D Z^n (only a pivot product not dividing D is detected).
    """
    rows = _integer_rows(matrix, "HermiteNormalForm")
    if modulus is not None:
        return api._core.hnf_modular(rows, api.number(_integer(modulus)))
    return api._core.hermite_decomposition(rows, False)[0]

