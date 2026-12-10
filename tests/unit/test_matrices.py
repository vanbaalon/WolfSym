"""Stage 3 contracts: exact residuals, generic domains, sparse bounds and lattices."""
from fractions import Fraction
import math
import random

import pytest

import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.mathematica_bridge import Session, to_mathematica_text

x, y, a, b = w.symbols("x y a b")


def canonical(value):
    if isinstance(value, w.SparseArray):
        value = value.normal()
    return [canonical(v) for v in value] if isinstance(value, list) else w.together(value)


def assert_equal(left, right):
    assert canonical(left) == canonical(right)


def test_sparse_contract_serialization_and_duplicates():
    s = w.SparseArray([((0, 1), 0), ((0, 1), 7), ((1, 2), x)], (2, 3))
    assert s.normal() == [[0, 0, 0], [0, 0, x]]
    assert s[1][2] == x
    restored = w.SparseArray.from_json(s.to_json())
    assert restored.shape == s.shape and restored.entries == s.entries
    with pytest.raises(AttributeError):
        s.shape = (2, 2)
    with pytest.raises(TypeError):
        s.entries[0, 0] = 2
    huge = w.SparseArray({(99999, 99999): 1}, (100000, 100000))
    assert len(huge.entries) == 1
    with pytest.raises(UnsupportedDomainError, match="dense array"):
        huge.normal()


@pytest.mark.parametrize("entries,shape", [([((2, 0), 1)], (2, 2)), ([((0,), 1)], (2, 2)),
                                         ([], (-1, 2)), ([], (100001,)), ([], ())])
def test_invalid_sparse(entries, shape):
    with pytest.raises(UnsupportedDomainError):
        w.SparseArray(entries, shape)


@pytest.mark.parametrize("matrix", [[[1], [2, 3]], [[1.2]], [[True]], [[w.sin(x)]], [[w.sqrt(2)]]])
def test_matrix_domain_rejections(matrix):
    with pytest.raises(UnsupportedDomainError):
        w.matrix_rank(matrix)


@pytest.mark.parametrize("method", ["auto", "elimination", "modular", "dixon"])
def test_exact_multiple_rhs(method):
    A = [[3, 2, 1], [1, 4, 2], [0, 1, 3]]
    B = [[1, 0], [0, 1], [3, -2]]
    r = w.linear_solve(A, B, method=method, report=True)
    assert_equal(w.matrix_dot(A, r["value"]), B)
    assert r["rank"] == 3 and not r["conditions"]


def test_rectangular_singular_and_inconsistent():
    A = [[1, 2, 3], [2, 4, 6]]
    sol = w.linear_solve(A, [7, 14])
    assert sol == [7, 0, 0]
    with pytest.raises(UnsupportedDomainError, match="inconsistent"):
        w.linear_solve(A, [7, 15])
    assert_equal(w.matrix_dot([[1, 0], [0, 1], [1, 1]], w.linear_solve([[1, 0], [0, 1], [1, 1]], [2, 3, 5])), [2, 3, 5])
    with pytest.raises(UnsupportedDomainError):
        w.linear_solve(A, [1])
    with pytest.raises(UnsupportedDomainError, match="singular"):
        w.matrix_inverse([[1, 2], [2, 4]])


def test_reusable_inverse_and_captured_conditions():
    f = w.linear_solve([[2, 1], [1, 2]])
    for rhs in ([1, 0], [4, -3], [[1, 2], [3, 4]]):
        assert_equal(w.matrix_dot([[2, 1], [1, 2]], f(rhs)), rhs)
    assert f([1, 0], report=True)["method"] == "cached_inverse"
    with pytest.raises(UnsupportedDomainError, match="nonsingular"):
        w.linear_solve([[1, 1], [2, 2]])
    f = w.linear_solve([[a]], assumptions="a>0")
    with w.assuming("a<0"), pytest.raises(UnsupportedDomainError):
        f([1])
    assert "ConditionalExpression" in to_mathematica_text(f)


def test_rank_nullity_rref_residuals_random_rectangular():
    rng = random.Random(31)
    for m, n in [(1, 4), (4, 1), (4, 6), (6, 4), (5, 5)]:
        A = [[rng.randrange(-4, 5) for _ in range(n)] for _ in range(m)]
        A[-1] = A[0][:]
        r = w.row_reduce(A, report=True)
        N = w.null_space(A)
        assert r["rank"] == w.matrix_rank(A)
        assert len(N) + r["rank"] == n
        assert_equal(w.row_reduce(r["value"]), r["value"])
        for v in N:
            assert_equal(w.matrix_dot(A, v), [0]*m)
        for i, j in enumerate(r["pivots"]):
            assert [row[j] for row in r["value"]] == [int(k == i) for k in range(m)]


def test_symbolic_pivots_include_rank_changes_without_solution_denominators():
    r = w.matrix_rank([[a, 0], [0, 1]], report=True)
    assert r["value"] == 2 and r["conditions"] == [w.ne(a, 0)]
    assert w.matrix_rank([[a, 0], [0, 1]], assumptions="a=0") == 1
    assert w.null_space([[a, 0], [0, 1]], assumptions="a=0") == [[1, 0]]
    assert not w.matrix_rank([[a]], assumptions="a<0", report=True)["conditions"]
    r = w.row_reduce([[a, b], [0, 0]], report=True)
    assert_equal(r["value"], [[1, b/a], [0, 0]])
    assert r["conditions"]
    r = w.linear_solve([[a, 1], [1, a]], [1, 2], report=True, method="interpolation")
    assert_equal(w.matrix_dot([[a, 1], [1, a]], r["value"]), [1, 2])
    assert r["conditions"]
    with pytest.raises(UnsupportedDomainError, match="undefined"):
        w.matrix_rank([[1/a]], assumptions="a=0")


def test_unknown_symbol_capture_and_gaussian_coefficients():
    collision = w.symbol("matrixUnknown0")
    r = w.linear_solve([[1, collision], [0, 1]], [1, 2], report=True)
    assert_equal(r["value"], [1-2*collision, 2])
    A = [[1, w.I], [w.I, 1]]
    assert_equal(w.matrix_dot(A, w.linear_solve(A, [1, 0])), [1, 0])


def test_sparse_algorithms_never_call_normal_for_sparse_results(monkeypatch):
    n = 300
    A = w.SparseArray({(i, i): 2 for i in range(n)}, (n, n+1))
    B = w.SparseArray({(i,): i for i in range(n)}, (n,))
    def forbidden(*args, **kwargs):
        raise AssertionError("unexpected densification")
    monkeypatch.setattr(w.SparseArray, "normal", forbidden)
    assert w.matrix_rank(A) == n
    R, N, X = w.row_reduce(A), w.null_space(A), w.linear_solve(A, B)
    assert len(R.entries) == n and N.shape == (1, n+1) and N[0, n] == 1
    assert w.matrix_dot(A, X).entries == B.entries
    assert w.matrix_transpose(A).shape == (n+1, n)


def test_empty_explicit_shapes():
    A = w.SparseArray({}, (0, 3))
    assert w.matrix_rank(A) == 0
    assert w.null_space(A).normal() == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert w.linear_solve(A, []) == [0, 0, 0]
    A = w.SparseArray({}, (3, 0))
    assert w.matrix_rank(A) == 0 and w.linear_solve(A, [0, 0, 0]) == []
    assert w.matrix_det(w.SparseArray({}, (0, 0))) == 1
    assert w.matrix_power(w.SparseArray({}, (0, 0)), 0).shape == (0, 0)
    assert w.matrix_inverse(w.SparseArray({}, (0,0))).shape == (0,0)
    assert w.linear_solve(w.SparseArray({}, (0,0)))([]) == []
    assert w.linear_solve([[1,0],[0,1]], [[],[]], report=True)["rank"] == 2
    with pytest.raises(UnsupportedDomainError, match="dense array"):
        w.SparseArray({}, (1000,1000,0)).normal()


def test_coefficient_tensors_reconstruct_and_slots():
    polys = [a + 2*x - 3*y + 7*x*y + y**3, (x+y)**4, 0]
    arrays = w.coefficient_arrays(polys, [x, y])
    assert arrays[2][0, 0, 1] == 7 and arrays[2][0, 1, 0] == 0
    assert arrays[4].shape == (3, 2, 2, 2, 2)
    result = arrays[0]
    for d, tensor in enumerate(arrays[1:], 1):
        for _ in range(d):
            tensor = w.matrix_dot(tensor, [x, y])
        result = result + tensor
    assert_equal(result, [w.expand(p) for p in polys])
    assert w.coefficient_arrays(x*y+1, [x,y])[0] == 1
    assert w.coefficient_arrays([], [x])[0].shape == (0,)
    assert w.coefficient_arrays([a], [])[0].normal() == [a]
    assert w.coefficient_arrays([w.sin(a)*x], [x])[1][0,0] == w.sin(a)


@pytest.mark.parametrize("p,vs", [(1/x, [x]), (w.sin(x), [x]), (x, [x,x]), (x**31, [x])])
def test_coefficient_rejections(p, vs):
    with pytest.raises(UnsupportedDomainError):
        w.coefficient_arrays(p, vs)


def test_powers_determinants_and_inverse():
    A = [[1, 1], [0, 1]]
    assert w.matrix_power(A, 123) == [[1, 123], [0, 1]]
    assert w.matrix_power(A, -5) == [[1, -5], [0, 1]]
    assert w.matrix_power(A, 0) == [[1, 0], [0, 1]]
    assert w.matrix_det([[0, 2, 1], [3, 0, 4], [1, 1, 2]]) == -1
    assert_equal(w.matrix_det([[a, 1], [1, a]]), a*a-1)
    assert_equal(w.matrix_dot([[a, 1], [1, a]], w.matrix_inverse([[a, 1], [1, a]], report=True)["value"]), [[1,0],[0,1]])
    for exponent in (Fraction(1,2), 1.5, 1000001):
        with pytest.raises(UnsupportedDomainError):
            w.matrix_power(A, exponent)
    with pytest.raises(UnsupportedDomainError):
        w.matrix_dot([[1,2]], [1])
    with pytest.raises(UnsupportedDomainError):
        w.matrix_power([[1,2,3]], 2)


def test_lattice_exact_certificate_and_reduction_quality():
    A = [[1,1,1], [-1,0,2], [3,5,6]]
    B, U = w.lattice_reduce(A, transformation=True)
    assert_equal(w.matrix_dot(U, A), B)
    assert abs(int(w.matrix_det(U).to_python())) == 1
    # Independent exact Gram-Schmidt: size reduction and Lovasz (FLINT defaults).
    star, norms = [], []
    for i, row in enumerate(B):
        v = [Fraction(c.to_python()) for c in row]
        mu = []
        for j, s in enumerate(star):
            c = sum(Fraction(row[k].to_python()) * s[k] for k in range(len(row))) / norms[j]
            mu.append(c)
            assert abs(c) <= Fraction(51,100)
            v = [u - c*t for u,t in zip(v,s)]
        norm = sum(t*t for t in v)
        if i:
            assert norm >= (Fraction(99,100)-mu[-1]**2)*norms[-1]
        star.append(v); norms.append(norm)
    B, U = w.lattice_reduce([[1,2], [2,4], [0,0]], transformation=True)
    assert_equal(w.matrix_dot(U, [[1,2], [2,4], [0,0]]), B)
    assert abs(int(w.matrix_det(U).to_python())) == 1


@pytest.mark.parametrize("A", [[[Fraction(1,2)]], [[x]], [[1<<65537]], [[0]*4097], [[0]]*1025])
def test_lattice_boundaries(A):
    import sys
    old = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(0)   # the 65537-bit entry
    try:
        with pytest.raises(UnsupportedDomainError):
            w.lattice_reduce(A)
    finally:
        sys.set_int_max_str_digits(old)


@pytest.mark.parametrize("code,output", [
    ("LinearSolve[{{2,1},{1,2}},{1,0}]", "{2/3, -1/3}"),
    ("RowReduce[{{1,2},{2,4}}]", "{{1, 2}, {0, 0}}"),
    ("NullSpace[{{1,1},{2,2}}]", "{{-1, 1}}"),
    ("Assuming[a==0,MatrixRank[{{a,0},{0,1}}]]", "1"),
    ("Normal[SparseArray[{{1,2}->3,{1,2}->9},{2,3}]]", "{{0, 3, 0}, {0, 0, 0}}"),
    ("Dimensions[SparseArray[{}, {10,100}]]", "{10, 100}"),
    ("Length[NullSpace[SparseArray[{{1,1}->1},{2,3}]]]", "2"),
    ("Normal[Transpose[SparseArray[{{1,2}->3},{2,3}]]]", "{{0, 0}, {3, 0}, {0, 0}}"),
    ("Normal[CoefficientArrays[{x+2*y==1},{x,y}]]", "{{-1}, {{1, 2}}}"),
    ("ca=CoefficientArrays[x*y^2+1,{x,y}]; ca[[1]]+ca[[4]].{x,y}.{x,y}.{x,y}", "x*y^2 + 1"),
    ("f=LinearSolve[{{2,1},{1,2}}]; f[{1,0}]", "{2/3, -1/3}"),
    ("MatrixPower[{{1,1},{0,1}},-2]", "{{1, -2}, {0, 1}}"),
    ("Normal[-SparseArray[{{1}->2},{2}]]", "{-2, 0}"),
])
def test_compatibility_matrix_composition(code, output):
    r = Session().eval(code)
    assert r["ok"], r
    assert r["output"] == output


@pytest.mark.parametrize("code,error", [
    ("Eigenvalues[{{0,0,2},{1,0,0},{0,1,0}}]", "E_UNSUPPORTED_DOMAIN"),
    ("LinearSolve[{{1},{1}},{1,2}]", "E_UNSUPPORTED_DOMAIN"),
    ("Inverse[{{1,0},{0,0}}]", "E_UNSUPPORTED_DOMAIN"),
    ("SparseArray[{{i_,i_}->1},{2,2}]", "E_MMA_COMPAT"),
    ("SparseArray[{}, {2,2}, 1]", "E_UNSUPPORTED_DOMAIN"),
    ("MatrixRank[{{a}},Tolerance->0.1]", "E_MMA_COMPAT"),
    ("CoefficientArrays[{x^2},{x},\"Symmetric\"->True]", "E_MMA_COMPAT"),
    ("LinearSolve[{{1}}, {1}, Method->\"Krylov\"]", "E_MMA_COMPAT"),
])
def test_typed_compatibility_rejections(code, error):
    r = Session().eval(code)
    assert not r["ok"] and r["error"]["code"] == error, r


def test_bridge_conditions_and_raw_source_exclusion():
    r = Session().eval("MatrixRank[{{a}}]")
    assert r["ok"] and any(m["code"] == "W_REGION" and m["data"].get("conditions") for m in r["messages"])
    r = Session().eval("MatrixRank[{{(a^2-1)/(a-1)}}]")
    assert r["ok"] and r["compatibility"]["domains"]
    r = Session().eval("Assuming[a==1,MatrixRank[{{(a^2-1)/(a-1)}}]]")
    assert r["error"]["code"] == "E_UNSUPPORTED_DOMAIN"


def test_physics_ibp_coefficient_system_and_symmetry_sector():
    # Authored IBP-style relations among three integral labels, with one master.
    d, i1, i2, master = w.symbols("d i1 i2 master")
    polys = [(d-2)*i1 + i2 - master, i1 + (d-3)*i2 - 2*master]
    c, A = w.coefficient_arrays(polys, [i1, i2])
    r = w.linear_solve(A, -c, report=True)
    for p in polys:
        assert w.together(w.substitute(p, {i1:r["value"][0], i2:r["value"][1]})) == 0
    for D in (4,5,7):
        values = [w.substitute(v, {d:D, master:1}) for v in r["value"].normal()]
        det = Fraction((D-2)*(D-3)-1)
        assert values == [w.number(Fraction(D-5)/det), w.number(Fraction(2*D-5)/det)]
    swap = [[0,1,0], [1,0,0], [0,0,1]]
    sector = [[swap[i][j]-int(i==j) for j in range(3)] for i in range(3)]
    basis = w.null_space(sector)
    assert len(basis) == 2
    for v in basis:
        assert_equal(w.matrix_dot(swap, v), v)


# --- size limits and the native sparse rational path ---------------------------------------------------------

def test_sparse_native_path_matches_generic_elimination():
    import random
    from fractions import Fraction
    from wolfsymb import matrices as M
    rng = random.Random(11)
    for _ in range(25):
        m, n = rng.randint(1, 7), rng.randint(1, 7)
        ent = {(i, j): rng.choice([rng.randint(-9, 9), Fraction(rng.randint(-5, 5), rng.randint(1, 4))])
               for i in range(m) for j in rng.sample(range(n), rng.randint(1, n))}
        s = M.SparseArray(ent, (m, n))
        for f in (M.null_space, M.row_reduce):
            assert f(s).normal() == f(s, method="elimination").normal()
        assert M.matrix_rank(s) == M.matrix_rank(s, method="elimination")
        b = M.SparseArray({(i,): 1 for i in range(m)}, (m,))
        try:
            fast = M.linear_solve(s, b).normal()
        except Exception as e:
            fast = type(e)
        try:
            slow = M.linear_solve(s, b, method="elimination").normal()
        except Exception as e:
            slow = type(e)
        assert fast == slow


def test_sparse_native_path_reports_method_and_solves_wide_dense_lists():
    from wolfsymb import matrices as M
    s = M.SparseArray({(0, 0): 1, (0, 1): 2}, (1, 2))
    r = M.null_space(s, report=True)
    assert r["method"] == "flint_rational_sparse" and r["nullity"] == 1
    assert r["value"].normal() == [[-2, 1]]
    # a wide system: the dense fast path only solves square ones; free unknowns are zero
    assert M.linear_solve([[1, 2, 3], [0, 1, 1]], [1, 1]) == [-1, 1, 0]


def test_result_budget_is_a_keyword_and_checked_before_eliminating():
    from wolfsymb import matrices as M
    from wolfsymb.errors import UnsupportedDomainError
    s = M.SparseArray({(0, j): j + 1 for j in range(40)}, (1, 40))   # nullity 39
    with pytest.raises(UnsupportedDomainError, match="max_nnz"):
        M.null_space(s, max_nnz=10)
    assert M.null_space(s, max_nnz=100).shape == (39, 40)
    with pytest.raises(UnsupportedDomainError, match="max_entries"):
        M.SparseArray({(0, j): 1 for j in range(5)}, (1, 5), max_entries=3)


def test_independent_rows_from_lists_sparse_and_triplets():
    from wolfsymb import matrices as M
    rows = [[1, 2, 3], [2, 4, 6], [0, 1, 1], [1, 3, 4]]
    assert M.independent_rows(rows) == [0, 2]
    s = M.SparseArray({(i, j): v for i, r in enumerate(rows) for j, v in enumerate(r) if v}, (4, 3))
    assert M.independent_rows(s) == [0, 2]
    trip = ([0, 1, 2, 2], [0, 0, 0, 1], [10**40, 2 * 10**40, 1, 1], (3, 2))
    assert M.independent_rows(trip) == [0, 2]
    assert M.independent_rows(rows, modulus=101) == [0, 2]


def test_lattice_reduce_accepts_bootstrap_size():
    from wolfsymb import matrices as M
    import random
    rng = random.Random(2)
    m = 70
    a = [[int(i == j) for j in range(m)] + [rng.randint(0, 2**120)] for i in range(m)]
    b = M.lattice_reduce(a)
    assert len(b) == m and max(abs(int(x)).bit_length() for r in b for x in r) < 20


# --- CooMatrix input, byte budgets, memory_limit ---------------------------------------------------------------

def test_coo_matrix_goes_native_and_matches_sparse_array():
    from fractions import Fraction
    from wolfsymb import matrices as M
    big = 1 << 20000                      # past Python's 4300-digit decimal conversion limit
    c = M.CooMatrix([0, 0, 1, 1, 0], [0, 1, 0, 1, 0], [big, 1, 2, 3, 1], (2, 2))   # (0,0) repeated: summed
    r = M.matrix_rank(c, report=True)
    assert r["value"] == 2 and r["method"] == "flint_rational_sparse"
    assert M.independent_rows(c) == [0, 1]
    c2 = M.CooMatrix([0, 0, 0], [0, 1, 2], [1, 2, Fraction(3, 2)], (1, 3))
    s2 = c2.to_sparse()
    assert M.null_space(c2).normal() == M.null_space(s2).normal() == [[-2, 1, 0], [Fraction(-3, 2), 0, 1]]
    assert M.row_reduce(c2).normal() == [[1, 2, Fraction(3, 2)]]
    assert M.linear_solve(c2, [5]).normal() == [5, 0, 0]
    assert M.linear_solve(c2, [[5, 1]]).normal() == [[5, 1], [0, 0], [0, 0]]
    with pytest.raises(UnsupportedDomainError):
        M.CooMatrix([0], [3], [1], (1, 3))
    with pytest.raises(AttributeError):
        c2.shape = (2, 2)


def test_coo_matrix_outside_q_falls_back_to_the_generic_engine():
    from wolfsymb import matrices as M
    c = M.CooMatrix([0], [0], [w.I], (1, 2))
    assert M.null_space(c).normal() == [[0, 1]]


def test_byte_budget_refuses_before_eliminating():
    from wolfsymb import matrices as M
    from wolfsymb.errors import MemoryBudgetExceeded
    with pytest.raises(MemoryBudgetExceeded, match="max_bytes"):
        M.null_space(M.SparseArray({(0, 0): 1, (0, 2): 3}, (1, 3)), max_bytes=10)
    with pytest.raises(MemoryBudgetExceeded):
        M.matrix_rank(M.CooMatrix([0], [0], [1], (1, 1)), max_bytes=1)
    assert M.null_space(M.SparseArray({(0, 0): 1}, (1, 2)), max_bytes=10**6).normal() == [[0, 1]]


def test_memory_limit_stops_a_growing_calculation():
    from wolfsymb.errors import MemoryBudgetExceeded
    if w.resident_memory() < 0:
        pytest.skip("resident memory is not reported on this platform")
    hog = []
    with pytest.raises(MemoryBudgetExceeded) as info:
        with w.memory_limit(w.resident_memory() + (100 << 20)):
            for _ in range(4000):
                hog.append(bytearray(1 << 20))
                w.check_abort()
    del hog
    assert info.value.code == "E_BUDGET_MEMORY" and info.value.data["max_bytes"] > 0
    with w.memory_limit(w.resident_memory() + (1 << 30)):
        assert w.matrix_rank([[1, 2], [3, 4]]) == 2


def _cohen_263(rows):
    """Rational LLL (Cohen, Algorithm 2.6.3), delta 3/4, ties rounded to even: the reference for method='textbook'."""
    from fractions import Fraction as F
    b = [list(r) for r in rows]
    m = len(b)

    def gso():
        mu, big, star = [[F(0)] * m for _ in range(m)], [F(0)] * m, []
        for i in range(m):
            v = [F(x) for x in b[i]]
            for j in range(i):
                mu[i][j] = sum(p * q for p, q in zip(b[i], star[j])) / big[j]
                v = [p - mu[i][j] * q for p, q in zip(v, star[j])]
            star.append(v)
            big[i] = sum(p * p for p in v)
        return mu, big

    def red(k, l, mu):
        if abs(mu[k][l]) > F(1, 2):
            q = round(mu[k][l])          # Python rounds ties to even
            b[k] = [p - q * r for p, r in zip(b[k], b[l])]
            mu[k][l] -= q
            for i in range(l):
                mu[k][i] -= q * mu[l][i]

    k = 1
    while k < m:
        mu, big = gso()
        red(k, k - 1, mu)
        if big[k] < (F(3, 4) - mu[k][k - 1] ** 2) * big[k - 1]:
            b[k], b[k - 1] = b[k - 1], b[k]
            k = max(k - 1, 1)
        else:
            for l in range(k - 2, -1, -1):
                red(k, l, mu)
            k += 1
    return b


def test_textbook_lll_integral_matches_rational_cohen_263():
    import random
    rng = random.Random(7)
    for trial in range(60):
        m = rng.randint(2, 6)
        n = m + rng.randint(0, 2)
        scale = 2 if trial % 3 == 0 else 1          # even entries make rounding ties common
        while True:
            a = [[scale * rng.randint(-9, 9) for _ in range(n)] for _ in range(m)]
            if w.matrix_rank(a) == m:
                break
        got = [[int(x) for x in r] for r in w.lattice_reduce(a, method="textbook")]
        assert got == _cohen_263(a), a


# --- Hermite normal form ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("a,u,h", [   # Mathematica 15 HermiteDecomposition
    ([[2, 4, 4], [-6, 6, 12], [10, -4, -16]], [[1, 0, 0], [-1, 3, 2], [3, -4, -3]], [[2, 4, 4], [0, 6, 0], [0, 0, 12]]),
    ([[1, 2], [3, 4], [5, 6]], [[-2, 1, 0], [3, -1, 0], [1, -2, 1]], [[1, 0], [0, 2], [0, 0]]),
    ([[0, 0, 3], [0, 2, 1]], [[0, 1], [1, 0]], [[0, 2, 1], [0, 0, 3]]),
    ([[2, 4], [1, 2]], [[0, 1], [-1, 2]], [[1, 2], [0, 0]]),
])
def test_hermite_decomposition_matches_mathematica(a, u, h):
    U, H = w.hermite_decomposition(a)
    assert H == h and U == u
    assert w.hermite_normal_form(a) == h


def test_hermite_decomposition_rank_deficient_is_fast_and_valid():
    import random
    import time
    rng = random.Random(4)
    x = [[rng.randint(-8, 8) for _ in range(20)] for _ in range(120)]
    y = [[rng.randint(-8, 8) for _ in range(40)] for _ in range(20)]
    a = w.matrix_dot(x, y)                               # 120 x 40 of rank 20
    t = time.time()
    U, H = w.hermite_decomposition(a)
    assert time.time() - t < 5
    assert sum(any(v != 0 for v in r) for r in H) == 20
    assert w.matrix_dot(U, a) == H and int(w.matrix_det(U)) in (1, -1)
    s = w.SparseArray({(i, j): v for i, r in enumerate(a) for j, v in enumerate(r) if v != 0}, (120, 40))
    assert w.hermite_normal_form(s) == H


def test_hermite_decomposition_rejects_non_integers():
    from fractions import Fraction
    with pytest.raises(UnsupportedDomainError):
        w.hermite_decomposition([[Fraction(1, 2)]])
    with pytest.raises(UnsupportedDomainError):
        w.hermite_normal_form([[x]])


# --- lattices: saturation, kernels, Howell form, enumeration ---------------------------------------------------

def test_saturate_small_cases():
    from fractions import Fraction as F
    assert w.saturate([[2, 4, 6]]) == [[1, 2, 3]]
    assert w.saturate([[F(1, 2), 1, 0], [0, F(1, 3), F(2, 3)]]) == w.hermite_normal_form([[1, 2, 0], [0, 1, 2]])
    assert w.saturate([[2, 0], [0, 2], [2, 2]]) == [[1, 0], [0, 1]]          # rank 2 from 3 rows
    s = w.saturate([[1, 1, 1], [3, 5, 7]])                                  # (0, 1, 2) = ((3,5,7) - 3(1,1,1))/2
    assert s == w.hermite_normal_form([[1, 1, 1], [0, 1, 2]])


def test_congruence_and_integer_kernels_and_howell():
    k = w.congruence_kernel([[3], [5], [7]], 12)
    assert all((3 * int(z[0]) + 5 * int(z[1]) + 7 * int(z[2])) % 12 == 0 for z in k)
    assert w.matrix_det(k) == 12                                            # index 12 in Z^3: 3 is a unit-free row
    a = [[2, 4, 6], [1, 2, 3], [3, 1, 0], [5, 3, 3]]
    ker = w.integer_kernel(a)
    assert ker == [[-1, 2, 0, 0]] or ker == [[1, -2, 0, 0]]
    assert w.howell_form([[4, 6], [2, 3]], 12) == [[2, 3], [0, 6]]


def test_lattice_reduce_weights_removal_and_hnf_modulus():
    lat = [[1, 0, 0, 1000], [0, 1, 0, 1717], [0, 0, 1, 2223]]
    red = w.lattice_reduce(lat, column_weights=[1, 1, 1, 10**6])
    assert red[0][3] == 0 and red[1][3] == 0                                # the heavy column is cleared first
    assert w.lattice_reduce(lat, column_weights=[1, 1, 1, 10**6], removal_bound=100) == [red[0]]
    assert w.hermite_normal_form([[2, 4, 4], [-6, 6, 12], [10, -4, -16]], modulus=144) == \
        [[2, 4, 4], [0, 6, 0], [0, 0, 12]]
    with pytest.raises(UnsupportedDomainError):                             # not full column rank
        w.hermite_normal_form([[1, 2], [2, 4]], modulus=6)


def test_short_and_closest_vectors_against_brute_force():
    import itertools
    import random
    from fractions import Fraction
    rng = random.Random(1)

    def points(basis, box):
        for c in itertools.product(range(-box, box + 1), repeat=len(basis)):
            yield [sum(ci * basis[i][j] for i, ci in enumerate(c)) for j in range(len(basis[0]))]

    for _ in range(15):
        k = rng.randint(1, 3)
        n = rng.randint(k, 4)
        while True:
            lat = [[rng.randint(-6, 6) for _ in range(n)] for _ in range(k)]
            if w.matrix_rank(lat) == k:
                break
        red = [[int(x) for x in r] for r in w.lattice_reduce(lat)]
        radius = rng.randint(3, 10)
        canon = lambda v: max(tuple(v), tuple(-x for x in v))
        got = {canon([int(x) for x in v]) for v in w.short_vectors(lat, radius, max_count=10**6)}
        assert got == {canon(v) for v in points(red, 12) if any(v) and sum(x * x for x in v) <= radius ** 2}
        target = [Fraction(rng.randint(-20, 20), rng.randint(1, 3)) for _ in range(n)]
        _, dist = w.closest_vector(lat, target)
        assert dist == min(sum((Fraction(a) - b) ** 2 for a, b in zip(v, target)) for v in points(red, 12))


def test_bkz_reduce():
    rng = random.Random(7)
    norm = lambda v: sum(int(x) ** 2 for x in v)
    for dim in (6, 12, 24):
        lat = [[int(i == j) for j in range(dim)] + [rng.randrange(2 ** (3 * dim))] for i in range(dim)]
        lll = w.lattice_reduce(lat)
        basis, u = w.lattice_reduce(lat, bkz=dim if dim <= 12 else 10, transformation=True)
        assert w.matrix_dot(u, lat) == basis and abs(int(w.matrix_det(u))) == 1
        assert w.hermite_normal_form(basis) == w.hermite_normal_form(lat)
        assert norm(basis[0]) <= norm(lll[0])
        if dim <= 12:                     # full-dimensional block: b_1 is shortest up to the factor 1/delta
            shortest = norm(w.short_vectors(lat, math.isqrt(norm(lll[0])) + 1, max_count=1)[0])
            assert norm(basis[0]) * 0.99 <= shortest
    # dependent rows come out as zero rows first, as in LLL; weights and tours pass through
    dep = [[1, 2, 3], [2, 4, 6], [1, 0, 1]]
    out = w.lattice_reduce(dep, bkz=2)
    assert out[0] == [0, 0, 0] and w.hermite_normal_form(out[1:]) == w.hermite_normal_form(dep)[:2]
    heavy = w.lattice_reduce([[1, 0, 0, 1000], [0, 1, 0, 1717], [0, 0, 1, 2223]], bkz=3, bkz_tours=1,
                             column_weights=[1, 1, 1, 10 ** 6])
    assert heavy[0][3] == 0 and heavy[1][3] == 0
    for bad in (dict(bkz=1), dict(bkz=3, removal_bound=5), dict(bkz=3, method="textbook"), dict(bkz=3, bkz_tours=0)):
        with pytest.raises(UnsupportedDomainError):
            w.lattice_reduce(dep, **bad)


def test_enumeration_on_huge_lattices():
    # squared Gram-Schmidt norms of 4000 bits would overflow doubles without scaling
    rng = random.Random(11)
    norm = lambda v: sum(int(x) ** 2 for x in v)
    lat = [[rng.randint(-2 ** 2000, 2 ** 2000) for _ in range(6)] for _ in range(2)]
    b = w.lattice_reduce(lat, bkz=2)
    assert norm(w.short_vectors(lat, math.isqrt(norm(b[0])) + 1, max_count=1)[0]) == norm(b[0])
    target = [Fraction(int(x)) + Fraction(1, 3) for x in b[1]]
    v, d = w.closest_vector(lat, target)
    assert v == b[1] and d == Fraction(2, 3)


def test_pruned_enumeration():
    rng = random.Random(5)
    norm = lambda v: sum(int(x) ** 2 for x in v)
    key = lambda vs: sorted(tuple(int(x) for x in v) for v in vs)
    for _ in range(20):
        k = rng.randint(4, 12)
        lat = [[rng.randint(-2 ** 30, 2 ** 30) for _ in range(k + 2)] for _ in range(k)]
        lll = w.lattice_reduce(lat)
        r = math.isqrt(2 * norm(lll[0])) + 1
        full = w.short_vectors(lat, r, max_count=10 ** 5)
        # re-randomized, BKZ-preprocessed trials without pruning: the same complete list
        assert key(w.short_vectors(lat, r, max_count=10 ** 5, trials=3, preprocess=4, seed=7)) == key(full)
        # pruned: a subset; with trials the shortest is found here
        pruned = w.short_vectors(lat, r, max_count=10 ** 5, pruning="linear", trials=5)
        assert set(key(pruned)) <= set(key(full)) and norm(pruned[0]) == norm(full[0])
        custom = w.short_vectors(lat, r, max_count=1, pruning=[0.3, 0.6, 1], trials=5)
        assert norm(custom[0]) == norm(full[0])
        target = [rng.randint(-2 ** 30, 2 ** 30) for _ in range(k + 2)]
        _, exact = w.closest_vector(lat, target)
        _, approx = w.closest_vector(lat, target, pruning="linear", trials=2)
        assert int(approx) >= int(exact)
    for bad in (dict(pruning="cubic"), dict(pruning=[0.5, 0.4, 1]), dict(pruning=[0.5]), dict(trials=0),
                dict(preprocess=1)):
        with pytest.raises(UnsupportedDomainError):
            w.short_vectors([[1, 0], [0, 1]], 2, **bad)
    pruned_bkz = w.lattice_reduce([[1, 0, 0, 0, 123457], [0, 1, 0, 0, 98765], [0, 0, 1, 0, 55555],
                                   [0, 0, 0, 1, 31337]], bkz=4, bkz_pruning="linear")
    assert w.hermite_normal_form(pruned_bkz) == w.hermite_normal_form(
        [[1, 0, 0, 0, 123457], [0, 1, 0, 0, 98765], [0, 0, 1, 0, 55555], [0, 0, 0, 1, 31337]])


def test_affine_integer_points_toy():
    from fractions import Fraction as F
    # x = t (1/2, 1/2, 0) + z (0, 1/3, 1/3): integral points need t even... the pipeline reports t != 0 vectors
    res = w.affine_integer_points([[0, F(1, 3), F(1, 3)]], [F(1, 2), F(1, 2), 0])
    assert len(res["basis"]) == 2
    for x, t, _ in res["candidates"]:
        assert t != 0 and all(F(int(v)) == v for v in x)
    for v, c in zip(res["reduced"], res["coefficients"]):
        assert [c[0] * F(0) + c[1] * F(1, 2), c[0] * F(1, 3) + c[1] * F(1, 2), c[0] * F(1, 3)] == [F(int(u)) for u in v[:3]]
