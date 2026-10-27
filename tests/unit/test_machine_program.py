"""Native tape parity, malformed-layout safety and transparent portable fallback."""
from concurrent.futures import ThreadPoolExecutor
import math
from unittest.mock import patch
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.numerics import functions as nf,optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches
from wolfsymb.numerics.values import context

Native=getattr(w._core,'MachineArithmeticProgram',None)
pytestmark=pytest.mark.skipif(Native is None,reason='native extension needs rebuilding')

@pytest.fixture(autouse=True)
def reset():
    clear_caches();opt._derivatives.cache_clear()
    yield
    clear_caches();opt._derivatives.cache_clear()


def make(program,n=2):
    with patch.object(nf,'_MACHINE_PROGRAM_MIN_NODES',0):
        return nf._machine_program(program,tuple(range(n)),context(15))


@pytest.mark.parametrize('exponent',[-4,-1,0,1,2,3,7,16])
def test_ordered_arithmetic_matches_portable(exponent):
    p=[('input',0),('input',1),('constant',.1),('constant',float(exponent)),
       ('mul',[0,2,1]),('add',[0,1,4]),('pow',[5,3])]
    native=make(p);portable=nf._compile_program(p,context(15))
    assert isinstance(native,Native) and native.storage_bytes>0
    for point in ([.25,.5],[1e12,-1e12+.125],[-.1,1.3],[1.25,-.5]):
        try:expected=portable(point)
        except OverflowError:assert native(point) is None
        else:assert native(point)==expected


def test_signed_zero_and_left_to_right_cancellation():
    p=[('input',i) for i in range(4)]+[('add',[0,1,2,3])]
    native=make(p,4);portable=nf._compile_program(p,context(15))
    for point in ([1e20,1.,-1e20,2.],[-0.]*4):
        a,b=native(point),portable(point)
        assert a==b and math.copysign(1,a)==math.copysign(1,b)
    assert native([1e20,1.,-1e20,2.])==2  # no reassociation or compensated summation


@pytest.mark.parametrize('ops,args,constants,inputs',[
    ([],[],[],1),([0],[[]],[0],1),([0],[[1]],[0],1),([5],[[]],[0],1),
    ([1],[[]],[],1),([1],[[0]],[1],1),([1],[[]],[float('inf')],1),
    ([0,2],[[0],[1]],[0,0],1),([0,3],[[0],[]],[0,0],1),
    ([0,4],[[0],[0,0]],[0,0],1),([0,1,4],[[0],[],[0,1]],[0,.5,0],1),
    ([0,1,4],[[0],[],[0,1]],[0,1025,0],1),
    ([1]*32769,[[]]*32769,[1]*32769,1),
    ([0,2],[[0],[0]*250001],[0,0],1)])
def test_invalid_native_layout_is_rejected(ops,args,constants,inputs):
    with pytest.raises(ValueError):Native(ops,args,constants,inputs)


def test_default_dispatch_budget_and_dimension():
    x=w.symbol('machineGate')
    small=w.NumericFunction(x*x,x);small(2)
    assert not any(isinstance(v,Native) for v,_ in caches()[0].entries.values())
    vs=tuple(w.symbols(' '.join('machineGate'+str(i) for i in range(100))))
    f=w.NumericFunction(sum((i+1)*(v-1)**2 for i,v in enumerate(vs)),vs)
    assert float(f(*([0]*100)))==5050
    assert any(isinstance(v,Native) for v,_ in caches()[0].entries.values())
    native=make([('input',0)],1)
    with pytest.raises(ValueError):native([])
    assert native([float('nan')]) is None
    cache=caches()[0];old=cache.budget;clear_caches()
    try:
        cache.budget=1
        assert float(f(*([1]*100)))==0 and cache.weight==0 and cache.bypasses==1
    finally:cache.budget=old


def test_complex_point_reuses_separately_accounted_portable_program():
    x=w.symbol('machineComplex');f=w.NumericFunction((x+1)**2,x)
    with patch.object(nf,'_MACHINE_PROGRAM_MIN_NODES',0):
        assert float(f(2))==9
        assert complex(f(1+2j))==8j
        assert float(f(3))==16
    assert any(isinstance(v,Native) for v,_ in caches()[0].entries.values())
    assert any(k[0]=='portable' for k in caches()[0].entries)
    assert caches()[0].weight<=caches()[0].budget


def test_exceptional_intermediates_and_noninteger_powers_keep_portable_semantics():
    x,y=w.symbols('machineRangeX machineRangeY')
    with patch.object(nf,'_MACHINE_PROGRAM_MIN_NODES',0):
        pole=w.NumericFunction(x**-1,x)
        assert float(pole(2))==.5
        with pytest.raises(ZeroDivisionError):pole(0)
        # Native returns None on overflow; portable float multiplication can
        # still produce a finite reciprocal, so the whole expression is retried.
        reciprocal=w.NumericFunction((x*y)**-1,(x,y))
        expected=reciprocal._eval_expr(reciprocal._expressions[0],[1e200,1e200],context(15),15,portable=True)
        assert float(reciprocal(1e200,1e200))==expected
        assert abs(complex(w.NumericFunction(w.sqrt(x),x)(-1))-1j)<1e-15
    assert make([('input',0),('constant',.5),('pow',[0,1])],1) is None
    assert make([('input',0),('constant',1j),('add',[0,1])],1) is None
    assert make([('input',0),('call',(math.sin,[0]))],1) is None


def test_multiprecision_and_missing_native_extension_keep_portable_path():
    x=w.symbol('machinePrecision');p=[('input',0),('constant',2.),('pow',[0,1])]
    with patch.object(nf,'_MACHINE_PROGRAM_MIN_NODES',0):
        assert nf._machine_program(p,(x,),context(50)) is None
        f=w.NumericFunction((x+w.rational(1,10**30))**2,x)
        value=f(1,digits=80)
        c=context(90);assert abs(value.to_mpmath(c)-(1+c.mpf('1e-30'))**2)<c.mpf('1e-75')
        with patch.object(w._core,'MachineArithmeticProgram',None):
            assert nf._machine_program(p,(x,),context(15)) is None
            assert float(w.NumericFunction(x*x,x)(3))==9


def test_native_state_is_per_call_and_abort_propagates():
    p=[('input',0),('constant',2.),('pow',[0,1])];native=make(p,1)
    with ThreadPoolExecutor(4) as pool:
        assert list(pool.map(lambda i:native([float(i)]),range(100)))==[float(i*i) for i in range(100)]
    ctrl=w.AbortController();ctrl.abort()
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(ctrl):native([2.])
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(ctrl):Native([0],[[0]],[0],1)
    x=w.symbol('machineAbort')
    with patch.object(nf,'_MACHINE_PROGRAM_MIN_NODES',0):
        f=w.NumericFunction(x*x,x)
        with pytest.raises(w.errors.OperationAborted):
            with w.abort_scope(ctrl):f(2)
    assert caches()[0].info()['entries']==0
