"""Independent spectral, enclosure, sparse and conversion contracts for Stage 6."""
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import mpmath as mp
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError, NumericalPrecisionError

COMPANION=[[0,0,2],[1,0,0],[0,1,0]]

def points(result,c):return [x.to_mpmath(c) for x in result.values]
def vector_matrix(r,c):
 if isinstance(r.vectors,w.NumericArray):return c.matrix([[r.vectors.values[i*r.vectors.shape[1]+j].to_mpmath(c) for j in range(r.vectors.shape[1])] for i in range(r.vectors.shape[0])])
 return c.matrix(r.vectors.tolist())

@pytest.mark.parametrize('digits',[15,50,80])
def test_companion_complex_spectrum_and_returned_residuals(digits):
 r=w.eigensystem(COMPANION,digits=digits);c=mp.mp.clone();c.dps=digits+30
 assert r.complete and all(r.converged)
 z=points(r,c);v=vector_matrix(r,c);a=c.matrix(COMPANION)
 for j,x in enumerate(z):
  assert abs(x**3-2)<c.mpf(10)**(-digits+3)
  assert c.norm(a*v[:,j]-x*v[:,j])<c.mpf(10)**(-digits+3)
  assert abs(c.norm(v[:,j])-1)<c.mpf(10)**(-digits+3)
 assert sum(c.im(x)>c.mpf('.1') for x in z)==1
 assert sum(c.im(x)<-c.mpf('.1') for x in z)==1

@pytest.mark.parametrize('digits',[15,50,80])
def test_degenerate_hermitian_subspaces(digits):
 # Eigenvalue 1 on the plane x+y+z=0, 4 on its orthogonal complement.
 a=[[2,1,1],[1,2,1],[1,1,2]];r=w.eigensystem(a,digits=digits)
 c=mp.mp.clone();c.dps=digits+20;v=vector_matrix(r,c);vals=points(r,c)
 ids=[i for i,x in enumerate(vals) if abs(x-1)<c.mpf('1e-10')]
 projector=c.zeros(3)
 for j in ids:projector+=v[:,j]*v[:,j].H
 expected=c.eye(3)-c.ones(3)/3
 assert c.norm(projector-expected)<c.mpf(10)**(-digits+3)
 assert r.clusters and r.complete

@pytest.mark.parametrize('digits',[15,50,80])
def test_complex_hermitian(digits):
 a=[[2,w.I],[-w.I,2]];r=w.eigensystem(a,digits=digits)
 assert sorted(round(float(x)) for x in r.values)==[1,3]
 assert r.complete

@pytest.mark.parametrize('certified',[False,True])
def test_generalized_singular_and_indeterminate(certified):
 if certified:
  with pytest.raises(UnsupportedDomainError):w.eigensystem([[1,0],[0,2]],[[1,0],[0,0]],certified=True)
  return
 r=w.eigensystem([[1,0],[0,2]],[[1,0],[0,0]])
 assert [p.kind for p in r.homogeneous]==['finite','infinite'] and r.complete
 assert r.values[1] is None and max(r.residuals)<1e-14
 r=w.eigensystem([[1,0],[0,0]],[[1,0],[0,0]])
 assert not r.complete and r.homogeneous[1].kind=='indeterminate' and not r.converged[1]
 assert w.eigenvalues([[1,0],[0,2]],[[1,0],[0,0]])[1].kind=='infinite'


def test_definite_and_indefinite_pencils():
 a=np.array([[3.,1.],[1.,3.]]);b=np.diag([2.,1.])
 r=w.eigensystem(a,b,hermitian=True)
 assert 'Hermitian' in r.backend
 for j,x in enumerate(r.values):assert np.linalg.norm(a@r.vectors[:,j]-float(x)*b@r.vectors[:,j])<1e-13
 r=w.eigensystem(a,np.diag([1.,-1.]));assert 'generalized' in r.backend and r.complete
 with pytest.raises(UnsupportedDomainError):w.eigensystem(a,np.diag([1.,-1.]),hermitian=True)

@pytest.mark.parametrize('digits',[15,50,80])
def test_jordan_exponential_without_eigenbasis(digits):
 a=[[1,1,0],[0,1,1],[0,0,1]];out=w.numerical_matrix_exp(a,digits=digits)
 c=mp.mp.clone();c.dps=digits+30
 if isinstance(out,w.NumericArray):m=c.matrix([[out.values[i*3+j].to_mpmath(c) for j in range(3)] for i in range(3)])
 else:m=c.matrix(out.tolist())
 assert c.norm(m-c.e*c.matrix([[1,1,Fraction(1,2)],[0,1,1],[0,0,1]]))<c.mpf(10)**(-digits+3)


def test_certified_balls_include_printed_midpoint_rounding():
 c=mp.mp.clone();c.dps=100
 out=w.numerical_matrix_exp([[1,1],[0,1]],digits=50,certified=True)
 for i,j in ((0,0),(0,1),(1,1)):
  b=out[i][j];assert b.certified
  assert abs(c.mpf(b.real)-c.e)<=c.mpf(b.radius_exact.numerator)/b.radius_exact.denominator
 r=w.eigensystem(COMPANION,digits=50,certified=True)
 expected=[c.root(2,3)*c.exp(2*c.pi*c.j*k/3) for k in range(3)]
 for b in r.eigenvalue_enclosures:
  radius=c.mpf(b.radius_exact.numerator)/b.radius_exact.denominator
  z=c.mpc(b.real,b.imag);q=min(expected,key=lambda x:abs(x-z))
  assert abs(c.re(z-q))<=radius and abs(c.im(z-q))<=radius
 assert r.certified
 with pytest.raises(NumericalPrecisionError):w.eigensystem([[1,0],[0,1]],digits=50,certified=True)


def test_sparse_selection_shift_invert_and_no_dense_storage():
 n=512;a=sp.diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csc')
 r=w.eigensystem(a,k=4,sigma=0)
 assert r.complete and r.vectors.shape==(n,4)
 expected=2-2*np.cos(np.pi*np.arange(1,5)/(n+1))
 assert np.max(np.abs(sorted(float(x) for x in r.values)-expected))<1e-13
 assert max(r.residuals)<1e-12 and r.iterations is None
 # Native exact SparseArray is adapted without making a dense n*n object.
 s=w.SparseArray({(i,i):i+1 for i in range(80)},(80,80))
 r=w.eigensystem(s,k=3);assert sorted(round(float(x)) for x in r.values)==[78,79,80]


def test_partial_convergence_is_explicit(monkeypatch):
 def partial(*args,**kw):
  raise spla.ArpackNoConvergence('test budget',np.array([1.]),np.eye(8)[:,:1])
 monkeypatch.setattr(spla,'eigsh',partial)
 r=w.eigensystem(sp.diags(np.arange(1.,9.)),k=3,max_iterations=1)
 assert not r.complete and len(r.values)==1 and r.converged==(True,) and r.requested==3
 assert 'partial' in r.reason
 with pytest.raises(NumericalPrecisionError):w.eigenvectors(sp.eye(8),k=3,max_iterations=1)


def test_nonnormal_conditioning_not_claimed_from_residuals():
 r=w.eigensystem([[1,1000000],[0,1.000001]],hermitian=False)
 assert r.complete and min(r.condition_estimates)>1e11 and not r.certified

@pytest.mark.parametrize('digits',[15,50,80])
def test_numerical_rank_threshold_and_rectangular(digits):
 a=[[1,0,0],[0,Fraction(1,10**10),0]]
 assert w.numerical_rank(a,digits=digits)==2
 r=w.numerical_rank(a,digits=digits,tolerance=Fraction(1,10**8),report=True)
 assert r.rank==1 and not r.certified
 assert w.numerical_rank([[0,0],[0,0]],digits=digits)==0

@pytest.mark.parametrize('a,digits',[(np.eye(2,dtype=np.float32),15),(np.eye(2),50),([[w.approx('1.25'),0],[0,1]],15)])
def test_precision_promotion_rejected(a,digits):
 for fun in (w.eigensystem,w.numerical_matrix_exp,w.numerical_rank):
  with pytest.raises(UnsupportedDomainError):fun(a,digits=digits)


def test_invalid_contracts_and_exact_preservation():
 for a in ([],[[1,2]],[[1],[2,3]],[[float('nan')]]):
  with pytest.raises((ValueError,UnsupportedDomainError)):w.eigensystem(a)
 with pytest.raises(UnsupportedDomainError):w.eigensystem([[1,1],[0,1]],hermitian=True)
 with pytest.raises(UnsupportedDomainError):w.eigensystem([[1]],[[1]],digits=50)
 with pytest.raises(UnsupportedDomainError):w.eigensystem(np.eye(3),certified=True)
 with pytest.raises(UnsupportedDomainError):w.eigensystem(sp.eye(8),k=2,digits=50)
 with pytest.raises(ValueError):w.eigensystem(sp.eye(8),k=8)
 assert w.eigenvalues([[1,0],[0,2]])==[w.number(1),w.number(2)] or set(w.eigenvalues([[1,0],[0,2]]))=={w.number(1),w.number(2)}
 from wolfsymb.numerics.spectra import matrix_exp
 assert matrix_exp([[0,1],[0,0]])==[[w.number(1),w.number(1)],[w.number(0),w.number(1)]]
 assert w.matrix_rank([[1,0],[0,w.rational(1,10**30)]])==2


def test_conversion_and_script_surfaces():
 from wolfsymb.convert import convert_text
 from wolfsymb.script import Interpreter
 for source in ('N[Eigenvalues[{{0,0,2},{1,0,0},{0,1,0}}],50]',
                'N[Eigensystem[{{2,I},{-I,2}}],50]',
                'N[Eigenvectors[{{2,1},{1,2}}],50]',
                'N[MatrixExp[{{1,1},{0,1}}],50]',
                'Eigensystem[{{2.,1.},{1.,2.}}]',
                'N[Eigensystem[{{{1,0},{0,2}},{{1,0},{0,0}}}]]'):
  it=Interpreter();it.run(convert_text(source));assert not it.errors,(source,it.errors)
 for source in ('N[Eigensystem[{{1.,0},{0,2.}}],50]','Eigensystem[{{1,0},{0,2}}]',
                'Eigensystem[{{1,0},{0,2}},Method->"bad"]'):
  from wolfsymb.errors import ScriptError
  with pytest.raises(ScriptError):Interpreter().run(convert_text(source))


def test_machine_extreme_scaling_and_empty_partial(monkeypatch):
 a=np.array([[1e200,1e200],[0,2e200]])
 r=w.eigensystem(a);assert r.complete and all(np.isfinite(r.residuals))
 def empty(*args,**kw):raise spla.ArpackNoConvergence('no convergence',np.array([]),None)
 monkeypatch.setattr(spla,'eigsh',empty)
 r=w.eigensystem(sp.eye(8),k=3,max_iterations=1)
 assert not r.complete and r.values==() and r.vectors.shape==(8,0)


def test_sparse_general_complex_and_abort_cleanup():
 a=sp.diags(np.arange(1.,13.)*(1+1j),format='csc')
 r=w.eigensystem(a,k=3,which='LM',hermitian=False)
 assert r.complete
 assert sorted(round(complex(x).real) for x in r.values)==[10,11,12]
 controller=w.AbortController()
 with pytest.raises(w.errors.OperationAborted):
  with w.abort_scope(controller):
   controller.abort()
   w.eigensystem([[1,0],[0,2]])
 assert w.eigensystem([[1,0],[0,2]]).complete


def test_numeric_matrix_rank_conversion_and_nested_machine_precision():
 from wolfsymb.mathematica_bridge import Session
 s=Session()
 r=s.eval('MatrixRank[{{1.,0},{0,0.}}]');assert r['ok'] and r['output']=='1'
 r=s.eval('N[Eigensystem[{{1. + 2. I,0},{0,2.}}],50]');assert not r['ok']
