"""Bounded immutable graph inspection must not cache rounded numerical state."""
from fractions import Fraction as F
from unittest.mock import patch
import pytest
import wolfsymb as w
from wolfsymb.numerics import functions as nf,optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches
from wolfsymb.numerics.values import context

@pytest.fixture(autouse=True)
def reset():
    clear_caches();opt._derivatives.cache_clear()
    # Exercise reuse semantics on small fixtures; the default size gate has its
    # own large-graph test below.
    with patch.object(nf,'_INSPECTION_MIN_NODES',0):yield
    clear_caches();opt._derivatives.cache_clear()


@pytest.mark.parametrize('vector',[False,True])
def test_inspection_reused_after_eviction_and_precision_changes(vector):
    x,y=w.symbols('inspectX inspectY');e=w.sin(x+y)+w.rational(1,7)
    f=w.NumericFunction([e,e*x] if vector else e,(x,y))
    assert f._inspection is not None and isinstance(f._inspection[1],tuple)
    graph=f._inspection
    for digits in (15,50,80):
        c=context(digits,shared=True)
        expected=w.NumericFunction([e,e*x] if vector else e,(x,y))._values((c.mpf(2),c.mpf(3)),c,digits)
        clear_caches()
        with patch.object(nf,'_walk_many',side_effect=AssertionError('repeated inspection')):
            actual=f._values((c.mpf(2),c.mpf(3)),c,digits)
        assert actual==expected and f._inspection is graph
    with w.assuming(w.gt(x,0)):
        with patch.object(nf,'_walk_many',side_effect=AssertionError('repeated inspection')):
            assert f._values((c.mpf(2),c.mpf(3)),c,80)==expected


@pytest.mark.parametrize('cap',['_INSPECTION_MAX_BYTES','_INSPECTION_MAX_EDGES'])
def test_oversized_inspection_is_not_retained(cap):
    x=w.symbol('inspectLimit');e=w.sin(x)+x*x
    with patch.object(nf,cap,1):f=w.NumericFunction(e,x)
    assert f._inspection is None and f._inspection_bytes==0
    with patch.object(nf,'_walk_many',wraps=nf._walk_many) as walk:
        r=f(2)
    assert walk.call_count==1
    assert abs(float(r)-(4+__import__('math').sin(2)))<1e-14


@pytest.mark.parametrize('cap',['_VECTOR_MAX_NODES','_VECTOR_MAX_EDGES','_VECTOR_MAX_OUTPUTS'])
def test_retained_graph_never_bypasses_vector_compiler_limits(cap):
    x,y=w.symbols('inspectVectorX inspectVectorY')
    f=w.NumericFunction([x*x+y,x+y*y],(x,y));assert f._inspection is not None
    with patch.object(nf,cap,1),patch.object(nf,'_compile_program',wraps=nf._compile_program) as compile_program:
        r=f(2,3)
    assert [float(v) for v in r.values]==[7,11] and compile_program.call_count==2


def test_seeded_traversal_preserves_topology_and_complete_limits():
    x,y=w.symbols('inspectSeedX inspectSeedY');shared=w.sin(x+y)
    f=w.NumericFunction(shared+x,(x,y));initial=f._inspection[1:]
    roots=(shared**2+y,shared+x)
    stats={};nodes=nf._walk_many(roots,stats=stats,initial=initial)
    expected=nf._walk_many(roots);assert set(nodes)==set(expected)
    positions={n:i for i,n in enumerate(nodes)}
    assert len(nodes)==len(positions)
    assert all(positions[a]<positions[n] for n in nodes for a in n.args)
    assert stats['edges']==sum(len(n.args) for n in nodes)
    assert nf._walk_many(roots,initial=initial,max_nodes=len(nodes)-1) is None
    assert nf._walk_many(roots,initial=initial,max_edges=stats['edges']-1) is None
    assert nf._walk_many(roots,initial=initial,max_nodes=0) is None
    assert nf._walk_many(roots,initial=initial,max_edges=0) is None


def test_prepared_cache_accounts_every_retained_inspection():
    x,y=w.symbols('inspectWeightX inspectWeightY');f=(x*x+y*y)**2+w.sin(x+y)
    ctx=context(15,shared=True)
    bundle=opt._prepared_derivatives(f,(x,y),ctx)
    fp,gp,hp=bundle[3:]
    inspection=fp.fn._inspection_bytes+gp.fn._inspection_bytes+hp.prepared.fn._inspection_bytes
    assert inspection>0
    array_bytes=hp.rows.nbytes+hp.cols.nbytes+hp.lower.nbytes
    assert fp.storage_bytes+gp.storage_bytes+hp.storage_bytes==inspection+array_bytes
    accounted=caches()[1].weight
    clear_caches()
    with patch.object(nf,'_INSPECTION_MAX_BYTES',0):
        other=opt._prepared_derivatives(f,(x,y),ctx)
        assert caches()[1].weight==accounted-inspection
        assert other[3].fn._inspection is None


def test_arb_domain_callback_and_native_context_separation():
    x=w.symbol('inspectFallback')
    f=w.NumericFunction(w.harmonic_number(x,2),x,domain=[(1,4)])
    assert f._inspection is not None
    assert abs(float(f(2,digits=50))-1.25)<1e-14
    clear_caches();assert abs(float(f(3,digits=80))-49/36)<1e-14
    with pytest.raises(w.errors.UnsupportedDomainError):f(0)
    cb=w.NumericFunction(lambda x:x*x)
    assert cb._inspection is None and cb._inspection_bytes==0 and float(cb(3))==9
    other=w.context(numeric_inspection='other');y=w.symbol('inspectFallback',other)
    g=w.NumericFunction(y*y,y)
    assert all(e.context==other for e in g._inspection[1]) and float(g(3))==9


def test_abort_on_reused_graph_cannot_publish_a_program():
    x=w.symbol('inspectAbort');f=w.NumericFunction(x*x+F(1,3),x)
    ctrl=w.AbortController();ctrl.abort()
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(ctrl):f(2)
    assert caches()[0].info()['entries']==0
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(ctrl):nf._walk_many((x,),initial=f._inspection[1:])


def test_default_gate_retains_large_inspections_only():
    x=w.symbol('inspectSizeGate')
    with patch.object(nf,'_INSPECTION_MIN_NODES',4096):
        small=w.NumericFunction(w.sin(x)+x*x,x)
        large=w.NumericFunction([w.sin(x+i) for i in range(2100)],x)
    assert small._inspection is None and small._inspection_bytes==0
    assert large._inspection is not None and len(large._inspection[1])>=4096
    assert large._inspection_bytes<=nf._INSPECTION_MAX_BYTES
    assert large._inspection[2]<=nf._INSPECTION_MAX_EDGES
