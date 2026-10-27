"""Traversal/topology invariants and exact dense-to-sparse layout transitions."""
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.numerics import functions as nf,optimize as opt
from wolfsymb.numerics.cache import clear_caches
from wolfsymb.numerics.values import context

@pytest.fixture(autouse=True)
def reset():
    clear_caches();opt._derivatives.cache_clear()
    yield
    clear_caches();opt._derivatives.cache_clear()


@pytest.mark.parametrize('reverse',[False,True])
def test_shared_postorder_and_limits_count_all_edges(reverse):
    x,y=w.symbols('traverseX traverseY');a=w.sin(x+y);b=w.exp(a)+a*a
    repeated=w.function('traversalRepeated',3)(b,b,b)
    roots=[a,b,repeated,a+b,b]
    if reverse:roots=roots[::-1]
    nodes=nf._walk_many(roots);positions={n:i for i,n in enumerate(nodes)}
    assert len(positions)==len(nodes) and all(e in positions for e in roots)
    assert all(positions[a]<positions[n] for n in nodes for a in n.args)
    edges=sum(len(n.args) for n in nodes)
    assert nf._walk_many(roots,max_nodes=len(nodes),max_edges=edges)==nodes
    assert nf._walk_many(roots,max_nodes=len(nodes)-1) is None
    assert nf._walk_many(roots,max_edges=edges-1) is None


def test_deep_walk_and_cancel_remain_iterative():
    x=w.symbol('traverseDeep');e=x
    for _ in range(1100):e=w.sin(e)
    nodes=nf._walk_many((x,e,e));assert len(nodes)==1101 and nodes[0]==x and nodes[-1]==e
    ctrl=w.AbortController();ctrl.abort()
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(ctrl):nf._walk_many((e,))


@pytest.mark.parametrize('missing',[(0,1),(2,3),(4,5)])
def test_missing_entry_after_full_rows_preserves_exact_layout(missing):
    n=6;vs=tuple(w.symbols(' '.join('layoutSwitch'+str(i) for i in range(n))))
    A=np.ones((n,n),dtype=int);np.fill_diagonal(A,20)
    i,j=missing;A[i,j]=A[j,i]=0
    f=sum(int(A[i,j])*vs[i]*vs[j] for i in range(n) for j in range(n))
    for variables,expected in [(vs,2*A),(vs[::-1],2*A[::-1,::-1])]:
        g,h,q=opt._derivatives(f,variables)
        assert q and not isinstance(h.positions,range)
        assert tuple(h.positions)==tuple(i for i,v in enumerate(expected.flat) if v)
        actual=np.zeros((n,n),dtype=int)
        for k,e in zip(h.positions,h.expressions):actual.flat[k]=int(e)
        np.testing.assert_array_equal(actual,expected)
        for row,v in zip(g,variables):
            for j,u in enumerate(variables):
                assert w.diff(row,u)==int(expected[variables.index(v),j])


def test_dense_rows_with_external_symbols_keep_dependencies():
    x,y,z,p=w.symbols('depX depY depZ depParameter');vs=(z,x,y)
    f=p*(x+2*y+3*z)**2
    g,h,q=opt._derivatives(f,vs)
    assert not q and isinstance(h.positions,range)
    assert all(w.expand(e-w.diff(g[k//3],vs[k%3]))==0 for k,e in zip(h.positions,h.expressions))


def test_zero_offsets_preserve_small_exact_constants_and_symbolic_constants():
    x,y=w.symbols('zeroOffsetX zeroOffsetY')
    tiny=w.rational(1,10**90)
    expressions=(x+2*y, w.pi*x+tiny, (x+tiny)*w.sqrt(2),y-x+7)
    offsets=opt._affine_offsets(expressions,(y,x))
    assert offsets==tuple(w.substitute(e,{x:0,y:0}) for e in expressions)
    assert offsets[1]==tiny and offsets[2]!=0


@pytest.mark.parametrize('pairs,accelerated',[(100,False),(101,True)])
def test_odd_dimension_density_guard_requires_at_least_half(pairs,accelerated):
    n=21;vs=tuple(w.symbols(' '.join('oddDensity'+str(i) for i in range(n))))
    edges=[(i,j) for i in range(n) for j in range(i+1,n)][:pairs]
    f=sum(v*v for v in vs[:-1])+sum(2*vs[i]*vs[j] for i,j in edges)
    bundle=opt._prepared_derivatives(f,vs,context(15,shared=True))
    assert len(bundle[1].expressions)==20+2*pairs
    assert isinstance(bundle[4],opt._AffineGradient)==accelerated
