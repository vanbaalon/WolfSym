"""Guarded native tableaux, independent moments and bounded context-free reuse."""
import gc,weakref
from concurrent.futures import ThreadPoolExecutor
import pytest
import wolfsymb as w
from wolfsymb.numerics.values import context
from wolfsymb.numerics.cache import caches,clear_caches
from wolfsymb.numerics.ode_radau import coefficients,_portable_coefficients


def native():
    f=getattr(w._core,'radau_tableau',None)
    if f is None:pytest.skip('rebuilt native tableau extension required')
    return f


def snapshot(tableau):return tuple(tuple(v._mpf_ for v in row) for row in [tableau[0],*tableau[1],*tableau[2]])


@pytest.mark.parametrize('digits',[30,50,100,200])
@pytest.mark.parametrize('s',[3,9,17,41])
def test_native_moments_and_independent_high_precision_reference(digits,s):
    native();clear_caches();c=context(digits+max(25,s+12));info={};nodes,A,basis=coefficients(c,s,info)
    assert info=={'tableau_backend':'native guarded nodal polynomial','tableau_cache_hit':False}
    h=context(c.dps+80);cn=[h.make_mpf(x._mpf_) for x in nodes]
    _,refA,refbasis=_portable_coefficients(h,s,cn)
    bound=h.mpf(10)**(-c.dps+s+3)
    for i in range(s):
        for j in range(s):assert abs(h.make_mpf(A[i][j]._mpf_)-refA[i][j])<bound
        for j in range(s+1):
            actual=h.make_mpf(basis[i][j]._mpf_);assert abs(actual-refbasis[i][j])/(1+abs(refbasis[i][j]))<8*h.mpf(c.eps._mpf_)
        for degree in range(s):
            assert abs(h.fsum(h.make_mpf(A[i][j]._mpf_)*cn[j]**degree for j in range(s))-cn[i]**(degree+1)/(degree+1))<bound
    for degree in range(2*s-1):
        assert abs(h.fsum(h.make_mpf(A[-1][j]._mpf_)*cn[j]**degree for j in range(s))-h.one/(degree+1))<bound
    assert all(v>0 for v in A[-1])
    info={};again=coefficients(c,s,info);assert info['tableau_cache_hit'] and snapshot(again)==snapshot((nodes,A,basis))


def test_cross_context_reuse_has_no_mutable_aliases_or_context_retention(monkeypatch):
    native();clear_caches();c=context(60);expected=coefficients(c,17);frozen=snapshot(expected);ref=weakref.ref(c)
    # Mutation of a caller's lists must not mutate the cached tuples.
    expected[0][0]=c.one;expected[1][0][0]=c.one;expected[2][0][0]=c.one
    del expected;del c;gc.collect();assert ref() is None
    other=context(60)
    def forbidden(*a,**kw):raise AssertionError('warm hit recomputed nodes')
    monkeypatch.setattr(other,'gauss_quadrature',forbidden)
    info={};actual=coefficients(other,17,info)
    assert info['tableau_cache_hit'] and snapshot(actual)==frozen
    assert all(v.context is other for row in [actual[0],*actual[1],*actual[2]] for v in row)


def test_cache_precision_stage_eviction_budget_and_thread_locality(monkeypatch):
    native();clear_caches();cache=caches()[1];monkeypatch.setattr(cache,'max_entries',2)
    for d,s in [(50,3),(60,3),(50,5)]:coefficients(context(d),s)
    assert cache.info()['entries']==2 and cache.info()['evictions']==1
    info={};coefficients(context(50),3,info);assert not info['tableau_cache_hit']
    clear_caches();monkeypatch.setattr(cache,'budget',1)
    coefficients(context(50),3);assert cache.info()['entries']==0 and cache.info()['bypasses']==1
    def task():
        clear_caches();info={};coefficients(context(50),3,info);return info,caches()[1].info()
    with ThreadPoolExecutor(max_workers=1) as pool:info,stats=pool.submit(task).result()
    assert not info['tableau_cache_hit'] and stats['entries']==1
    assert cache.info()['entries']==0


def test_rejected_native_and_old_extension_keep_portable_results(monkeypatch):
    native();clear_caches();c=context(60)
    def reject(*a):raise ValueError('injected moment failure')
    monkeypatch.setattr(w._core,'radau_tableau',reject);info={};got=coefficients(c,9,info)
    assert info['tableau_backend']=='portable Lagrange'
    assert snapshot(got)==snapshot(_portable_coefficients(c,9,got[0]))
    monkeypatch.delattr(w._core,'radau_tableau');info={};old=coefficients(c,9,info)
    assert not info['tableau_cache_hit'] and info['tableau_backend']=='portable Lagrange'
    assert snapshot(old)==snapshot(got)


def test_bounds_moments_and_cancellation_do_not_cache_failures(monkeypatch):
    f=native();clear_caches();c=context(60)
    with pytest.raises(ValueError):f([],c.prec)
    with pytest.raises(ValueError):f([c.mpf(1)/4,c.mpf(1)/2,c.one],c.prec)
    with pytest.raises(ValueError):f([c.one]*3,c.prec)
    with pytest.raises(ValueError):f([c.nan,c.mpf(1)/2,c.one],c.prec)
    with pytest.raises(ValueError):f([c.mpf(1)/4,c.mpf(1)/2,c.one],4001)
    info={};coefficients(c,3,info)
    for hit in (True,False):
        if not hit:clear_caches()
        before=caches()[1].info()['entries']
        with pytest.raises(w.errors.OperationAborted):
            with w.abort_scope() as ctl:
                ctl.abort();coefficients(c,3)
        assert caches()[1].info()['entries']==before
    def failed(*a):raise RuntimeError('node generation failed')
    monkeypatch.setattr(c,'gauss_quadrature',failed)
    with pytest.raises(RuntimeError):coefficients(c,3)
    assert caches()[1].info()['entries']==0
    with pytest.raises(w.errors.TimeBudgetExceeded):
        with w.time_limit(1e-6):
            import time
            time.sleep(.001);f([c.one]*3,c.prec)


def test_large_precision_transport_and_low_margin_fallback():
    native();clear_caches();info={};c=context(1195);coefficients(c,3,info)
    assert info['tableau_backend']=='native guarded nodal polynomial'
    c=context(30);info={};coefficients(c,41,info)
    assert info['tableau_backend']=='portable Lagrange'
