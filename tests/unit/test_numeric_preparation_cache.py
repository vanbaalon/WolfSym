from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from unittest.mock import patch
import pytest
import wolfsymb as w
from wolfsymb.numerics import functions as nf, optimize as opt
from wolfsymb.numerics.cache import WeightedLRU,_MISSING,caches,clear_caches
from wolfsymb.numerics.values import context
x,y=w.symbols('cacheX cacheY')

@pytest.fixture(autouse=True)
def reset():
    clear_caches()
    yield
    clear_caches()

@pytest.mark.parametrize('n',[63,64,65,100,300])
def test_output_vector_reuses_shared_program(n):
    f=w.NumericFunction([(i+1)*x**2+x for i in range(n)],[x])
    with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
        a=f(2);count=compiler.call_count
        b=f(3)
        assert compiler.call_count==count==1
    assert [float(v) for v in a.values]==[4*(i+1)+2 for i in range(n)]
    assert [float(v) for v in b.values]==[9*(i+1)+3 for i in range(n)]
    assert caches()[0].info()['evictions']==0


def test_repeated_solve_changed_start_objective_and_variables():
    f=(x-2)**2+3*(y+1)**2
    with patch.object(opt,'_Prepared',wraps=opt._Prepared) as build, patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
        a=w.find_minimum(f,[x,y],[0,0]);counts=build.call_count,compiler.call_count
        b=w.find_minimum(f,[x,y],[5,7])
        assert counts==(build.call_count,compiler.call_count)
        assert a.evaluations==b.evaluations and a.iterations==b.iterations
        assert max(abs(float(v)-q) for v,q in zip(b.point,[2,-1]))<1e-12
        reverse=w.find_minimum(f,[y,x],[4,3])
        assert max(abs(float(v)-q) for v,q in zip(reverse.point,[-1,2]))<1e-12
        changed=w.find_minimum((x+4)**2,x,1)
        assert abs(float(changed.point[0])+4)<1e-12
    assert all(r.converged for r in (a,b,reverse,changed))

@pytest.mark.parametrize('digits',[15,50,70])
def test_precision_and_multistart_reuse(digits):
    target=1+w.rational(1,10**30)
    tol='1e-8' if digits==15 else '1e-40'
    with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
        a=w.find_minimum((x-target)**2,x,0,digits=digits,tol=tol);count=compiler.call_count
        b=w.find_minimum((x-target)**2,x,2,digits=digits,tol=tol)
        assert compiler.call_count==count
    c=context(max(80,digits));err=abs(b.point[0].to_mpmath(c)-1-c.mpf('1e-30'))
    assert err<c.mpf('1e-12' if digits==15 else '1e-40')
    clear_caches()
    with patch.object(opt,'_Prepared',wraps=opt._Prepared) as build:
        m=w.multistart_minimum((x-1)**2,x,bounds=[(-2,2)],starts=4,seed=5,digits=digits)
        assert build.call_count==3
    assert m.best.converged and len(m.candidates)==4 and not m.global_certified


def test_precision_context_and_native_context_separation():
    f=w.NumericFunction(x+w.rational(1,3),[x])
    a=context(50);b=context(50)
    f._values([a.mpf(1)],a,50);before=caches()[0].misses
    f._values([b.mpf(1)],b,50);assert caches()[0].misses==before+1
    a.dps=70;f._values([a.mpf(1)],a,70);assert caches()[0].misses==before+2
    other=w.context(preparation_cache_test='other');assert other!=x.context
    u=w.symbol('cacheX',other)
    g=w.NumericFunction(u+w.rational(1,3,other),[u]);g(1,digits=50)
    assert caches()[0].misses==before+3
    # Changing a shared MP context must not retain rounded constants at higher precision.
    shared=context(60,shared=True);w.find_minimum((x-1-w.rational(1,10**40))**2,x,0,digits=50)
    shared.dps=90
    r=w.find_minimum((x-1-w.rational(1,10**40))**2,x,0,digits=70,tol='1e-55')
    assert abs(r.point[0].to_mpmath(shared)-1-shared.mpf('1e-40'))<shared.mpf('1e-55')


def test_assumptions_branch_domain_and_fallback_are_not_erased():
    f=w.NumericFunction(w.sqrt(x),[x]);v=f(-1,digits=50)
    assert abs(complex(v)-1j)<1e-14
    before=caches()[0].misses
    with w.assuming(w.gt(x,0)):
        f(4,digits=50)
    assert caches()[0].misses==before+1
    bounded=w.NumericFunction(w.sqrt(x),[x],domain=[(0,4)])
    assert float(bounded(4))==2
    with pytest.raises(w.errors.UnsupportedDomainError):bounded(-1)
    special=w.NumericFunction(w.harmonic_number(x,2),[x])
    assert abs(float(special(2))-1.25)<1e-14
    assert abs(float(special(3))-49/36)<1e-14


def test_eviction_budget_and_oversize_bypass_preserve_results():
    cache=WeightedLRU(10,max_entries=2)
    cache.put('a',1,4);cache.put('b',2,4);assert cache.get('a')==1
    cache.put('c',3,5);assert cache.get('b') is _MISSING and cache.get('a')==1
    cache.put('oversized',4,11);assert cache.get('oversized') is _MISSING
    assert cache.weight<=10 and cache.evictions==1 and cache.bypasses==1
    program,prepared=caches();old=(program.budget,prepared.budget)
    try:
        program.budget=1;prepared.budget=1
        for start in [0,5]:
            r=w.find_minimum((x-2)**2,x,start);assert abs(float(r.point[0])-2)<1e-12
        assert program.weight==prepared.weight==0 and prepared.bypasses==2
    finally:program.budget,prepared.budget=old


def test_failed_and_cancelled_builds_are_not_admitted():
    f=w.NumericFunction(x*x,[x])
    with patch.object(nf,'_compile_program',side_effect=RuntimeError('cancelled build')):
        with pytest.raises(RuntimeError):f(2)
    assert caches()[0].info()['entries']==0
    assert float(f(2))==4
    clear_caches()
    with patch.object(opt,'_Prepared',side_effect=RuntimeError('cancelled preparation')):
        with pytest.raises(RuntimeError):w.find_minimum(x*x,x,1)
    assert caches()[1].info()['entries']==0
    assert w.find_minimum(x*x,x,1).converged
    # Real cooperative abort must still run on a warm lookup.
    from wolfsymb import AbortController,abort_scope
    ctrl=AbortController();ctrl.abort()
    with pytest.raises(w.errors.OperationAborted):
        with abort_scope(ctrl):w.find_minimum(x*x,x,1)


def test_threads_keep_mutable_state_and_caches_separate():
    import threading
    gate=threading.Barrier(2)
    f=w.NumericFunction(x*x+F(1,3),[x])
    def work(d):
        clear_caches();gate.wait()
        r=w.find_minimum((x-d)**2,x,0,digits=d)
        f(2,digits=d);first=caches()[0].misses
        f(3,digits=d);assert caches()[0].misses==first
        return r,id(caches()[0]),id(caches()[1])
    with ThreadPoolExecutor(2) as pool:a,b=list(pool.map(work,[50,70]))
    assert a[1]!=b[1] and a[2]!=b[2]
    assert float(a[0].point[0])==50 and float(b[0].point[0])==70
    assert caches()[0].info()['entries']==caches()[1].info()['entries']==0

def test_reuse_rechecks_bounds_constraints_scaling_and_precision():
    f=x*x
    a=w.find_minimum(f,x,2)
    b=w.find_minimum(f,x,2,bounds=[(1,3)],variable_scale=[2])
    d=w.find_minimum(f,x,2,constraints=[w.eq(x,2)],constraint_scale=[3])
    assert abs(float(a.point[0]))<1e-12 and abs(float(b.point[0])-1)<1e-12 and abs(float(d.point[0])-2)<1e-12
    assert b.stability.active_constraints!=a.stability.active_constraints
    with pytest.raises(w.errors.UnsupportedDomainError):w.find_minimum(f,x,1,digits=50,bounds=[(0.,2)])


def test_real_program_lru_evicts_one_entry_not_the_whole_vector():
    programs,_=caches();old=programs.max_entries
    try:
        programs.max_entries=2
        a,b,c=(w.NumericFunction(e,[x]) for e in (x+1,x+2,x+3))
        assert float(a(1))==2 and float(b(1))==3
        assert float(a(2))==3
        assert float(c(1))==4 and programs.evictions==1
        misses=programs.misses
        assert float(a(3))==4 and programs.misses==misses
        assert float(b(2))==4 and programs.misses==misses+1
        assert len(programs.entries)==2 and programs.weight<=programs.budget
    finally:programs.max_entries=old
