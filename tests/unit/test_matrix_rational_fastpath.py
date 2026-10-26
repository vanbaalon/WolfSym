"""Direct FLINT matrix path: independent arithmetic and fallback contracts."""
from fractions import Fraction
import itertools
import random

import pytest
import wolfsymb as w
from wolfsymb.assumptions import _SOURCE_DOMAIN
from wolfsymb.errors import UnsupportedDomainError


def test_rational_products_against_fraction_arithmetic():
    rng = random.Random(9824)
    for m, k, n in [(1, 1, 1), (3, 5, 4), (7, 4, 2)]:
        A = [[Fraction(rng.randrange(-20, 21), rng.randrange(1, 9)) for _ in range(k)] for _ in range(m)]
        B = [[Fraction(rng.randrange(-20, 21), rng.randrange(1, 9)) for _ in range(n)] for _ in range(k)]
        expected = [[w.number(sum(A[i][t]*B[t][j] for t in range(k))) for j in range(n)] for i in range(m)]
        assert w.matrix_dot(A, B) == expected
        assert w.matrix_dot(A, [row[0] for row in B]) == [row[0] for row in expected]


def test_rational_det_against_leibniz_and_inverse_residual():
    A = [[Fraction(i+2*j+1, i+j+2) for j in range(4)] for i in range(4)]
    expected = Fraction(0)
    for p in itertools.permutations(range(4)):
        term = Fraction((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4)))
        for i in range(4): term *= A[i][p[i]]
        expected += term
    assert w.matrix_det(A) == w.number(expected)
    inverse = w.matrix_inverse(A, report=True)
    assert inverse['method'] == 'flint_rational'
    identity = [[int(i==j) for j in range(4)] for i in range(4)]
    assert w.matrix_dot(A, inverse['value']) == identity
    assert w.matrix_power(A, -2) == w.matrix_dot(inverse['value'], inverse['value'])
    assert w.matrix_power(A, 0) == identity


@pytest.mark.parametrize('A', [
    [[0, 2, 4, 1], [0, 4, 8, 2], [0, 1, 2, 3]],
    [[0,0,0], [0,0,0]], [[1,2], [3,4], [5,6]],
    [[Fraction(1,3), Fraction(1,7), Fraction(1,11)], [Fraction(2,3), Fraction(2,7), Fraction(2,11)]],
])
def test_rank_rref_null_match_symbolic_elimination(A):
    for op in (w.matrix_rank, w.row_reduce, w.null_space):
        direct = op(A, report=True)
        reference = op(A, method='elimination', report=True)
        assert direct['value'] == reference['value']
        assert direct['method'] == 'flint_rational'
    rref = w.row_reduce(A, report=True)
    assert len(rref['pivots']) == w.matrix_rank(A)


def test_multiple_rhs_and_singular_fallback():
    A = [[Fraction(2,3), 1], [Fraction(1,7), -2]]
    B = [[1,2,3], [4,5,6]]
    solved = w.linear_solve(A, B, report=True)
    assert solved['methods'] == ['flint_rational']*3
    assert w.matrix_dot(A, solved['value']) == B
    assert w.linear_solve([[1,2],[2,4]], [3,6]) == [3,0]
    with pytest.raises(UnsupportedDomainError, match='inconsistent'):
        w.linear_solve([[1,2],[2,4]], [3,7])
    with pytest.raises(UnsupportedDomainError, match='singular'):
        w.matrix_power([[1,2],[2,4]], -1)


def test_numeric_fast_path_retains_source_domain():
    x = w.symbol('fastPathDomain')
    token = _SOURCE_DOMAIN.set((w.ne(x, 0),))
    try:
        r = w.matrix_rank([[1,0],[0,1]], report=True)
        assert r['conditions'] == [w.ne(x, 0)]
        with w.assuming(w.eq(x,0)):
            with pytest.raises(UnsupportedDomainError):
                w.matrix_det([[1]])
    finally:
        _SOURCE_DOMAIN.reset(token)


@pytest.mark.parametrize('bad', [True, 1.5, 1j])
def test_fast_path_does_not_accept_approximate_or_boolean_inputs(bad):
    with pytest.raises(UnsupportedDomainError):
        w.matrix_dot([[1]], [[bad]])
    with pytest.raises(UnsupportedDomainError):
        w.linear_solve([[bad]], [1])


def test_symbolic_gaussian_and_sparse_fallbacks():
    x = w.symbol('fastPathSymbol')
    assert w.matrix_det([[x, 1], [1, x]]) == w.expand(x*x-1)
    assert w.matrix_dot([[w.I]], [[w.I]]) == [[-1]]
    s = w.SparseArray({(0,0):2,(1,1):3}, (2,2))
    assert isinstance(w.matrix_dot(s, [[1],[2]]), w.SparseArray)
    assert w.linear_solve(s, [2,6]) == [1,2]


def test_modular_full_rank_certificate_bad_prime_and_deficiency():
    # A bad prime must not turn a nonzero determinant into a deficient Q-rank.
    p = 2147483647
    assert w.matrix_rank([[p,0], [0,1]]) == 2
    assert w.matrix_rank([[p,2*p], [1,2]]) == 1
    assert w.matrix_rank([[Fraction(1,p), 0], [0, Fraction(2,p)]]) == 2


def test_numeric_context_and_characteristic_preserved():
    ctx = w.context(matrix_test="first")
    A = [[w.number(2,ctx), w.number(1,ctx)], [w.number(1,ctx), w.number(3,ctx)]]
    result = w.linear_solve(A, [w.number(1,ctx),w.number(0,ctx)])
    assert all(v.context.id == ctx.id for v in result)
    assert w.matrix_dot(A,result) == [w.number(1,ctx),w.number(0,ctx)]
    finite = w.context(characteristic=7)
    with pytest.raises(UnsupportedDomainError):
        w.matrix_rank([[w.number(2,finite)]])
    other = w.context(matrix_test="second")
    with pytest.raises(UnsupportedDomainError):
        w.matrix_dot([[w.number(1,ctx),w.number(1,other)]], [[1],[1]])


def test_dense_native_large_product_and_rank():
    # Cross the old 2M multiply-add and 100K input-slot boundaries.
    n = 128
    A = [[(i*17+j*7)%19-9 for j in range(n)] for i in range(n)]
    identity = [[int(i==j) for j in range(n)] for i in range(n)]
    assert w.matrix_dot(A, identity) == A
    # A sum of two independent outer products has rank two, regardless of size.
    B = [[(i+1)+(j+1)*(i%3) for j in range(400)] for i in range(256)]
    assert w.matrix_rank(B) == 2
    # The native storage bound remains explicit; oversized requests fall back.
    from wolfsymb import _core
    assert _core.rational_matrix('rank', [[1]*1100]*1100, None, 0) is None


def test_integral_product_large_entries_and_rational_fallback():
    big = 2**170+9
    A = [[big,-big],[-big, big+1]]
    assert w.matrix_dot(A, [[1,1],[1,-1]]) == [[0,2*big],[1,-2*big-1]]
    assert w.matrix_dot([[Fraction(1,3), Fraction(1,7)]], [[21],[21]]) == [[10]]


def test_coefficient_tensors_parameters_gaussian_and_variable_order():
    x,y,a = w.symbols('tensorX tensorY tensorA')
    ps=[(x+2*y+w.I*a)**3 + a*x*y, (a*x-y)**2 + w.sin(a)*y, x/a + y]
    tensors=w.coefficient_arrays(ps,[y,x])
    rebuilt=tensors[0]
    for degree,tensor in enumerate(tensors[1:],1):
        for key in tensor.entries:
            assert tuple(sorted(key[1:])) == key[1:]
        for _ in range(degree): tensor=w.matrix_dot(tensor,[y,x])
        rebuilt=rebuilt+tensor
    for p,q in zip(ps,rebuilt.normal()): assert w.together(p-q)==0
    assert w.coefficient_arrays(a*x**2,[x])[2].entries[(0,0)]==a
    assert w.coefficient_arrays(w.sin(a),[])[0]==w.sin(a)


def test_coefficient_tensor_degree_cancellation_and_domains():
    x,y=w.symbols('tensorDegreeX tensorDegreeY')
    tensors=w.coefficient_arrays((x+1)**31-x**31,[x])
    assert len(tensors)==31 and tensors[-1].entries[(0,)*30]==31
    for expr in [x**31, 1/x, 1/(x+y), w.sin(x)]:
        with pytest.raises(UnsupportedDomainError): w.coefficient_arrays(expr,[x])
    with pytest.raises(TypeError):
        w.coefficient_arrays(x,[x])[1].entries[(0,)]=7


def test_symbolic_multiple_rhs_pivot_domain_and_residual():
    a,b=w.symbols('pivotA pivotB')
    A=[[a,1],[0,a+1]]; B=[[b,1],[1,b]]
    result=w.linear_solve(A,B,report=True,method='elimination')
    for row,expected in zip(w.matrix_dot(A,result['value']),B):
        for value,target in zip(row,expected): assert w.together(value-target)==0
    assert result['conditions']
    with w.assuming(w.eq(a,0)):
        assert w.matrix_rank(A)==1


def test_native_polynomial_tensor_batch_exact_reconstruction():
    x,y,a=w.symbols('batchTensorX batchTensorY batchTensorA')
    ps=[(x+2*y+w.I*a)**3+a*x*y, (a*x-y)**4, (x-y)**2+(x+y)**2]
    tensors=w.coefficient_arrays(ps,[y,x])
    value=tensors[0]
    for degree,tensor in enumerate(tensors[1:],1):
        for _ in range(degree): tensor=w.matrix_dot(tensor,[y,x])
        value=value+tensor
    for p,q in zip(ps,value.normal()): assert w.expand(p-q)==0
    # Check parameter coefficients directly, independently of contraction.
    assert tensors[0].normal() == [w.expand((w.I*a)**3), 0, 0]
    assert tensors[3].entries[(0,1,1,1)] == 1
