"""Exact graph blocks with independent original-matrix audits, not block-only gates."""
from types import SimpleNamespace
import random
import pytest
import wolfsymb as w
from wolfsymb.numerics.values import context
from wolfsymb.numerics.ode_radau import Radau


def native():
    cls=getattr(w._core,'NFloatLUFactor',None)
    if cls is None or not hasattr(cls,'block_sizes'):pytest.skip('rebuilt block LU extension required')
    return cls


def audit(c,M,b,x):return c.norm(M*x-b,'inf')/(1+c.norm(b,'inf')+c.mnorm(M,'inf')*c.norm(x,'inf'))


@pytest.mark.parametrize('digits',[30,50,100,200])
@pytest.mark.parametrize('dependent',[False,True])
def test_permuted_radau_blocks_assembly_inverse_metrics_and_solves(digits,dependent):
    cls=native();c=context(digits);s=9
    e=Radau(c,s,lambda t,y:y,lambda t,y:None,SimpleNamespace(jacobian_evaluations=0,linear_factorizations=0),c.mpf('1e-20'),c.mpf('1e-22'))
    J=c.matrix([[-2,c.mpf(1)/3,0,0,0,0],[c.mpf(1)/7,-3,0,0,0,0],[0,c.mpf(1)/5,-4,c.mpf(1)/11,0,0],[0,0,c.mpf(1)/13,-5,0,0],[0,0,0,c.mpf(1)/23,-6,c.mpf(1)/17],[0,0,0,0,c.mpf(1)/19,-7]])
    order=[4,2,0,5,3,1];J=[[J[i,j] for j in order] for i in order]
    if dependent:J=[[[v*(1+c.mpf(k)/17) for v in row] for row in J] for k in range(s)]
    h=-c.mpf(1)/23;f=cls.radau(e.A,J,h,False,dependent,c.prec);dense=cls.radau_dense(e.A,J,h,False,dependent,c.prec)
    assert sorted(f.block_sizes())==[18]*3 and dense.block_sizes()==[54]
    M=e._matrix(h,False,J,dependent)
    assert c.matrix([[c.make_mpf(v) for v in row] for row in f.matrix()])==M
    high=context(digits+70);MH=high.matrix([[high.make_mpf(v._mpf_) for v in row] for row in M.tolist()])
    inv=MH**-1;expected=high.mnorm(MH,'inf')*high.mnorm(inv,'inf');cond,res=map(high.mpf,f.diagnostics())
    assert abs(cond-expected)/expected<high.mpf(10)**(-digits+3) and res<high.mpf(c.eps._mpf_)
    for k in [0,1,2]:
        b=[c.zero if not k else c.mpf((-1)**i)/(i+k) for i in range(54)]
        raw,ratio=f.solve_checked(b);x=high.matrix([high.make_mpf(v) for v in raw]);bh=high.matrix([high.make_mpf(v._mpf_) for v in b])
        assert audit(high,MH,bh,x)<1000*54*high.mpf(c.eps._mpf_)
        reference=high.lu_solve(MH,bh)
        assert high.norm(x-reference,'inf')/(1+high.norm(reference,'inf'))<16*high.mpf(c.eps._mpf_)
        assert c.mpf(ratio)<=1000*54*c.eps
        raw2,_=dense.solve_checked(b);xd=high.matrix([high.make_mpf(v) for v in raw2])
        assert high.norm(x-xd,'inf')<16*high.mpf(c.eps._mpf_)*(1+high.norm(x,'inf'))


def test_disconnected_pivoted_blocks_and_global_condition_rejection():
    cls=native();c=context(80);M=c.zeros(32)
    for k in range(0,32,2):M[k,k+1]=1;M[k+1,k]=1;M[k+1,k+1]=2
    order=list(range(32));random.Random(41).shuffle(order);M=c.matrix([[M[i,j] for j in order] for i in order])
    f=cls(M.tolist(),c.prec);assert f.block_sizes()==[2]*16
    raw,_=f.solve_checked([c.one]*32);x=c.matrix([c.make_mpf(v) for v in raw]);assert x==c.lu_solve(M,c.ones(32,1))
    M=c.eye(32);M[31,0]=c.mpf('1e80')
    # Every diagonal scalar block is perfectly conditioned; the original matrix is not.
    with pytest.raises(ValueError,match='conditioning|inverse residual'):cls(M.tolist(),c.prec)
    M[31,0]=0;M[31,31]=0
    with pytest.raises(ValueError,match='singular'):cls(M.tolist(),c.prec)


def test_exact_nonzeros_merge_cycles_and_dense_small_dispatch():
    cls=native();c=context(60);M=c.eye(32)
    for i in range(1,32):M[i,i-1]=c.mpf(1)/7
    assert cls(M.tolist(),c.prec).block_sizes()==[1]*32
    M[0,31]=c.mpf('1e-1000')
    assert cls(M.tolist(),c.prec).block_sizes()==[32]
    assert cls(c.eye(8).tolist(),c.prec).block_sizes()==[8]
    M=c.eye(32)
    for start in [0,16]:
        for i in range(start+1,start+16):M[i,i-1]=c.one/7;M[i-1,i]=c.one/11
    assert cls(M.tolist(),c.prec).block_sizes()==[32]  # two-block dispatch stays dense
    M=c.eye(32)
    for i in range(1,30):M[i,i-1]=c.mpf(1)/7;M[i-1,i]=c.mpf(1)/11
    assert cls(M.tolist(),c.prec).block_sizes()==[32]  # one block exceeds half the rows


def test_block_abort_recovery_and_shared_factor_threads():
    from concurrent.futures import ThreadPoolExecutor
    cls=native();c=context(60);M=c.eye(32)
    for i in range(1,32):M[i,i-1]=c.mpf(1)/13
    f=cls(M.tolist(),c.prec)
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as ctl:ctl.abort();f.solve_checked([c.one]*32)
    def run(k):
        b=[c.mpf(k)]*32;raw,res=f.solve_checked(b);x=c.matrix([c.make_mpf(v) for v in raw]);return audit(c,M,c.matrix(b),x)<1000*32*c.eps
    with ThreadPoolExecutor(max_workers=2) as pool:assert all(pool.map(run,range(4)))


def test_solver_block_diagnostics_and_portable_fallback(monkeypatch):
    cls=native();c=context(60);s=17
    e=Radau(c,s,lambda t,y:y,lambda t,y:None,SimpleNamespace(jacobian_evaluations=0,linear_factorizations=0),c.mpf('1e-20'),c.mpf('1e-22'))
    J=[[-c.one,c.zero,c.zero],[c.one,-c.one,c.zero],[c.zero,c.one,-c.one]];h=c.mpf(1)/10;f=e.factor(h,False,J)
    assert e.info['native_block_factorizations']==1 and e.info['max_native_blocks']==3 and e.info['max_native_block_size']==17
    assert f[0] is None
    class Rejected:
        def solve_checked(self,b):raise ValueError('injected block rejection')
    f[1]=Rejected();x=e.linear(f,c.ones(51,1))
    assert f[0] is not None and e.info['native_fallbacks']==1
    assert audit(c,e._matrix(h,False,J),c.ones(51,1),x)<1000*51*c.eps
