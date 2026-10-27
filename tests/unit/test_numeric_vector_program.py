from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from unittest.mock import patch
import threading
import pytest
import wolfsymb as w
from wolfsymb.numerics import functions as nf
from wolfsymb.numerics.cache import caches,clear_caches
from wolfsymb.numerics.values import context
x,y=w.symbols('vectorX vectorY')

@pytest.fixture(autouse=True)
def reset():
    clear_caches();yield;clear_caches()

@pytest.mark.parametrize('digits',[15,50,80])
def test_shared_nodes_order_duplicates_and_complex_match_scalar(digits):
    shared=w.sin(x+y)+w.rational(1,3)
    expressions=[shared**2,shared+x,shared**2,w.sqrt(x),w.exp(y),w.number(2)]
    f=w.NumericFunction(expressions,(x,y));c=context(digits,shared=True)
    for point in [(c.mpf(2),c.mpf(3)),(c.mpf(-1),c.mpf(2))]:
        actual=f._values(point,c,digits)
        expected=[f._eval_expr(e,point,c,digits) for e in expressions]
        assert actual==expected
    # A changed output order is a distinct program, not an old cached answer.
    reverse=w.NumericFunction(expressions[::-1],(x,y))
    assert reverse._values(point,c,digits)==actual[::-1]


def test_shared_special_function_evaluated_once_per_point():
    c=context(50);f=w.NumericFunction([w.sin(x)+y,w.sin(x)**2,w.sin(x)+2*y],(x,y))
    with patch.object(c,'sin',wraps=c.sin) as sine:
        f._values((c.mpf(1),c.mpf(2)),c,50)
        assert sine.call_count==1
        f._values((c.mpf(2),c.mpf(3)),c,50)
        assert sine.call_count==2


def test_dense_gradient_fits_budget_without_warm_compilation():
    n=300;vs=w.symbols(' '.join('vectorG'+str(i) for i in range(n)))
    total=sum(vs);f=w.NumericFunction([2*(i+1)*v+2*total for i,v in enumerate(vs)],vs)
    with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
        a=f(*([1]*n));assert compiler.call_count==1
        b=f(*([2]*n));assert compiler.call_count==1
    assert [float(v) for v in a.values]==[2*(i+1)+2*n for i in range(n)]
    assert [float(v) for v in b.values]==[4*(i+1)+4*n for i in range(n)]
    assert caches()[0].evictions==0 and caches()[0].weight<caches()[0].budget


def test_domain_nonfinite_and_arb_fallback():
    f=w.NumericFunction([w.sqrt(x),x*x],x,domain=[(0,4)])
    assert [float(v) for v in f(4).values]==[2,16]
    with pytest.raises(w.errors.UnsupportedDomainError):f(-1)
    fallback=w.NumericFunction([w.harmonic_number(x,2),x*x],x)
    assert [float(v) for v in fallback(2,digits=50).values]==[1.25,4]
    assert abs(float(fallback(3,digits=50).values[0])-49/36)<1e-15
    bad=w.NumericFunction([w.exp(x),x*x],x)
    with pytest.raises((w.errors.UnsupportedDomainError,OverflowError)):bad(10000)


@pytest.mark.parametrize('limit',['_VECTOR_MAX_OUTPUTS','_VECTOR_MAX_NODES','_VECTOR_MAX_EDGES'])
def test_bounded_vector_preparation_retains_scalar_fallback(limit):
    f=w.NumericFunction([x*x+y,x+y*y],(x,y))
    with patch.object(nf,limit,1),patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
        assert [float(v) for v in f(2,3).values]==[7,11]
        assert compiler.call_count==2
        assert [float(v) for v in f(3,4).values]==[13,19]
        assert compiler.call_count==2


def test_oversized_program_is_not_admitted():
    f=w.NumericFunction([x+i for i in range(20)],x);cache=caches()[0];old=cache.budget
    try:
        # Holds the negative vector entry and the tiny scalar programs, but not
        # the union program. Derive a budget from observed scalar entry weight.
        scalar=w.NumericFunction(x+1,x);scalar(1)
        scalar_weight=cache.weight;clear_caches();cache.budget=scalar_weight*2
        with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
            a=f(2)
        assert [float(v) for v in a.values]==[i+2 for i in range(20)]
        assert cache.weight<=cache.budget
        assert all(v is None or not isinstance(key[0],str) for key,(v,_) in cache.entries.items())
    finally:cache.budget=old


def test_failed_build_abort_precision_and_assumption_separation():
    f=w.NumericFunction([x+F(1,3),w.sqrt(x)],x)
    with patch.object(nf,'_compile_program',side_effect=RuntimeError('build interrupted')):
        with pytest.raises(RuntimeError):f(2)
    assert caches()[0].info()['entries']==0
    f(2);count=caches()[0].misses
    with w.assuming(w.gt(x,0)):f(2)
    assert caches()[0].misses==count+1
    c=context(50);f._values([c.mpf(2)],c,50);count=caches()[0].misses
    c.dps=80;f._values([c.mpf(2)],c,80)
    assert caches()[0].misses==count+1
    from wolfsymb import AbortController,abort_scope
    ctrl=AbortController();ctrl.abort()
    with pytest.raises(w.errors.OperationAborted):
        with abort_scope(ctrl):f(2)


def test_shared_object_uses_thread_local_programs_and_native_context_keys():
    gate=threading.Barrier(2);f=w.NumericFunction([x*x+F(1,3),x+2],x)
    def work(d):
        clear_caches();gate.wait();a=f(2,digits=d);before=caches()[0].misses
        b=f(3,digits=d);assert caches()[0].misses==before
        return id(caches()[0]),[float(v) for v in b.values]
    with ThreadPoolExecutor(2) as pool:a,b=list(pool.map(work,[50,80]))
    assert a[0]!=b[0] and a[1]==b[1]
    other=w.context(vector_program_test='other');u=w.symbol('vectorX',other)
    f(2);before=caches()[0].misses
    w.NumericFunction([u*u+1,u+2],u)(2)
    assert caches()[0].misses==before+1
