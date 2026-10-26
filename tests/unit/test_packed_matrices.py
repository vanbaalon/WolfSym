"""Exact packed dispatch and polynomial matrix specialization contracts."""
from fractions import Fraction
import random

import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.assumptions import _SOURCE_DOMAIN


def reference(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


@pytest.mark.parametrize('shape', [(1,1,1),(3,17,9),(48,48,48),(129,65,33)])
def test_packed_exact_products_and_snapshot(shape):
    m,k,n=shape; rng=random.Random(763)
    a=[[rng.randrange(-999,1000) for _ in range(k)] for _ in range(m)]
    b=[[rng.randrange(-999,1000) for _ in range(n)] for _ in range(k)]
    expected=reference(a,b)
    pa,pb=w.packed_matrix(a),w.PackedMatrix(b)
    a[0][0]+=1
    got=w.matrix_dot(pa,pb)
    assert got.shape==(m,n)
    assert got.normal()==expected
    assert (pa@pb).normal()==expected
    with pytest.raises(AttributeError): pa._native=pb._native
    with pytest.raises(UnsupportedDomainError):got.normal(max_elements=m*n)


@pytest.mark.parametrize('a,b', [
    ([[2**26,2**26]], [[2**25],[2**25]]), # inclusive exact bound
    ([[2**26+1,-2**26]], [[2**26],[2**26]]), # bound exceeded, cancellation cannot justify conversion
    ([[2**170+9,-2**170]], [[3],[3]]),
    ([[Fraction(1,3),Fraction(1,7)]], [[Fraction(2,5)],[Fraction(-3,11)]]),
    ([[0,0]], [[2**300],[2**300]]),
])
def test_precision_dispatch_fallbacks(a,b):
    expected=reference(a,b)
    result=w.matrix_dot(w.packed_matrix(a),w.packed_matrix(b))
    assert result.normal()==expected
    assert w.matrix_dot(a,b)==expected


def test_chain_rechecks_range_and_materialization_is_independent():
    a=w.packed_matrix([[2**20,1],[1,-2**20]])
    b=a@a; c=b@b
    expected=reference(reference([[2**20,1],[1,-2**20]],[[2**20,1],[1,-2**20]]),
                       reference([[2**20,1],[1,-2**20]],[[2**20,1],[1,-2**20]]))
    out=c.normal();assert out==expected
    out[0][0]=0;assert c.normal()==expected


@pytest.mark.parametrize('bad', [[[True]],[[1.5]],[[1j]],[[w.symbol('packedX')]],[[1],[1,2]],[]])
def test_packed_rejects_unsupported(bad):
    with pytest.raises(UnsupportedDomainError):w.packed_matrix(bad)


def test_packed_context_and_dimensions():
    ctx=w.context(packed_test='context')
    a=w.packed_matrix([[w.number(3,ctx)]])
    assert (a@a).normal()[0][0].context.id==ctx.id
    with pytest.raises(UnsupportedDomainError):a@w.packed_matrix([[3]])
    with pytest.raises(UnsupportedDomainError):w.packed_matrix([[1,2]])@w.packed_matrix([[1,2]])
    with pytest.raises(UnsupportedDomainError):w.packed_matrix([[w.number(1,w.context(characteristic=7))]])


def test_polynomial_solve_multiple_rhs_residual_and_fallback():
    x,y=w.symbols('polyMatrixX polyMatrixY')
    for a in [ [[x+2,1],[1,x-2]], [[0,x],[1,x*x+1]], [[x*x+1,x+1],[x,2*x-1]] ]:
        b=[[1,x],[x+1,2]]
        out=w.linear_solve(a,b,report=True)
        assert out['methods']==['polynomial_fflu']*2
        assert all(w.together(v-t)==0 for row,targets in zip(w.matrix_dot(a,out['value']),b) for v,t in zip(row,targets))
        assert len(out['conditions'])<=1
    for a in [[[1/x,1],[1,x+1]], [[x+y,1],[1,x]], [[x+w.I,1],[1,x]], [[x,1],[2*x,2]]]:
        result=w.linear_solve(a,[0,0],report=True)
        assert w.matrix_dot(a,result['value'])==[0,0]


def test_polynomial_solve_specializations_and_source_domains():
    x=w.symbol('polySpecialize')
    a=[[x,0],[0,x+1]]
    with w.assuming(w.eq(x,0)):
        assert w.linear_solve(a,[0,1])==[0,1]
        with pytest.raises(UnsupportedDomainError):w.linear_solve(a,[1,1])
    token=_SOURCE_DOMAIN.set((w.ne(x,0),))
    try:
        result=w.linear_solve([[x+1]],[1],report=True)
        assert w.ne(x,0) in result['conditions']
    finally:_SOURCE_DOMAIN.reset(token)
    # This invertible matrix needs a row swap: no spurious x!=0 certificate.
    result=w.linear_solve([[x,1],[1,0]],[1,2],report=True)
    assert result['conditions']==[]
    assert result['value']==[2,1-2*x]


@pytest.mark.parametrize('bits', [24,32,40,52,55,60,61,170])
def test_residue_product_full_exact_reference(bits):
    rng=random.Random(924+bits);n=19
    a=[[rng.randrange(-(1<<bits),1<<bits) for _ in range(n)] for _ in range(n)]
    b=[[rng.randrange(-(1<<bits),1<<bits) for _ in range(n)] for _ in range(n)]
    pa,pb=w.packed_matrix(a),w.packed_matrix(b)
    first=pa@pb; second=pa@pb
    assert first.normal()==second.normal()==reference(a,b)
    # Changing a Python source after residue initialization cannot alter a plane.
    a[0][0]=0
    assert (pa@pb).normal()==first.normal()


def test_residue_cancellation_zero_and_parallel_reuse():
    from concurrent.futures import ThreadPoolExecutor
    n=32;big=2**49+65521
    a=[[big*(-1 if j%2 else 1) for j in range(n)] for _ in range(n)]
    b=[[big for _ in range(n)] for _ in range(n)]
    pa,pb=w.packed_matrix(a),w.packed_matrix(b)
    with ThreadPoolExecutor(max_workers=4) as pool:
        values=list(pool.map(lambda _: (pa@pb).normal(),range(4)))
    assert values==[[[0]*n for _ in range(n)]]*4


def test_script_packed_products():
    from wolfsymb.script import run_text
    result=run_text('normal(dot(packedMatrix({{1,2},{3,4}}), packedMatrix({{1,0},{0,1}})))')
    # Script return protocol is covered by its own tests; this must execute.
    assert result is not None


def test_automatic_compact_threshold_normal_and_sequence_access():
    for n in (15,16,32):
        a=[[int(i==j) for j in range(n)] for i in range(n)]
        out=w.matrix_dot(a,a)
        assert isinstance(out,w.PackedMatrix)==(n>=16)
        assert w.normal(out)==a
        assert isinstance(w.matrix_dot(a,a,compact=False),list)
        assert isinstance(w.matrix_dot(a,a,compact=True),w.PackedMatrix)
        if isinstance(out,w.PackedMatrix):
            assert out[0,0]==out[-1,-1]==1
            assert out[0]==a[0] and list(out)==a
            assert w.matrix_rank(out)==n
            assert w.matrix_dot(out,[1]*n)==[1]*n
            with pytest.raises(IndexError):out[n]
    x=w.symbol('normalIdentity')
    assert w.normal(x)==x
    p=w.packed_matrix([[1]])
    assert w.normal([p,x])==[[[1]],x]


def test_automatic_compact_zero_context_and_symbolic_fallback():
    ctx=w.context(packed_test='zero_neutral');n=16
    zero=[[0]*n for _ in range(n)]
    identity=[[w.number(int(i==j),ctx) for j in range(n)] for i in range(n)]
    out=w.matrix_dot(zero,identity)
    assert isinstance(out,w.PackedMatrix)
    assert out[0,0].context.id==ctx.id
    x=w.symbol('compactSymbol')
    symbolic=[[x if i==j else 0 for j in range(n)] for i in range(n)]
    assert isinstance(w.matrix_dot(symbolic,symbolic),list)
    assert w.matrix_dot(symbolic,symbolic)[0][0]==x*x


def test_polynomial_declared_assumptions():
    x=w.symbol('polyPositive',positive=True)
    result=w.linear_solve([[x+1]],[1],report=True)
    assert result['conditions']==[]


def test_compact_mathematica_bridge_materializes_at_boundary():
    from wolfsymb.mathematica_bridge import to_mathematica_text
    a=w.packed_matrix([[1,2],[3,4]])
    assert to_mathematica_text(a)=='{{1, 2}, {3, 4}}'


def test_normal_shared_wrappers_are_real_independent_expression_values():
    import gc
    a=w.packed_matrix([[17]*32 for _ in range(32)])
    out=w.normal(a)
    assert all(isinstance(v,w.Expr) for row in out for v in row)
    assert out[0][0] is out[31][31]  # only within this result
    atom=out[0][0]
    assert atom+1==18 and atom.context.id==w.number(17).context.id
    out[0][0]=99
    assert out[0][1]==17 and w.normal(a)[0][0]==17
    del out;gc.collect()
    assert atom**2==289
    # Repeated materialization neither mutates the native matrix nor stores a
    # result on it. Reference/hash semantics agree with ordinary constructors.
    for _ in range(20):
        out=w.normal(a)
        assert out[1][1]==w.number(17)
        assert hash(out[1][1])==hash(w.number(17))
