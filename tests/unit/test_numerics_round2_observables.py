"""R2 acceptance: analytic controls, source precision and callback diagnostics."""
from fractions import Fraction as F
import math
import pytest
import mpmath as mp
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError, ScriptError

x,a,b=w.symbols('x a b')

@pytest.mark.parametrize('digits',[15,50])
@pytest.mark.parametrize('method',['cubic','local-cubic','hermite'])
def test_polynomial_interpolation_derivatives_and_integrals(digits,method):
    knots=[-1,0,F(1,3),2,3];poly=lambda t:(1+2j)*t**3-2*t+1
    # Exact complex source values for MP requests.
    vals=[(1+2*w.I)*w.number(t)**3-2*w.number(t)+1 for t in knots]
    opts={'derivatives':[3*(1+2*w.I)*w.number(t)**2-2 for t in knots]} if method=='hermite' else {}
    f=w.interpolation(knots,vals,method=method,**opts)
    c=mp.mp.clone();c.dps=70;eps=c.mpf('1e-12' if digits==15 else '1e-45')
    for t in [F(-1,2),F(1,5),F(3,2)]:
        tt=c.mpf(t.numerator)/t.denominator
        assert abs(f(t,digits=digits).to_mpmath(c)-((1+2*c.j)*tt**3-2*tt+1))<eps
        assert abs(f.derivative(t,digits=digits).to_mpmath(c)-(3*(1+2*c.j)*tt**2-2))<eps
    answer=(1+2*c.j)*c.mpf(15)/4-c.mpf(3)+3
    assert abs(f.integrate(-1,2,digits=digits).to_mpmath(c)-answer)<eps*10
    assert abs(f.integrate(2,-1,digits=digits).to_mpmath(c)+answer)<eps*10
    report=f.integrate(0,1,digits=digits,report=True)
    assert report.quadrature_error==0 and report.roundoff_error is None and not report.certified

@pytest.mark.parametrize('digits',[15,50])
def test_pchip_monotonicity_nonuniform_and_scipy_agreement(digits):
    knots=[0,F(1,10),1,2,7];values=[0,1,1,3,4]
    f=w.interpolation(knots,values,method='pchip',source_error=F(1,1000))
    points=[F(i,100) for i in range(701)]
    ys=[float(v) for v in f.evaluate_many(points,digits=digits).values]
    assert all(b>=a-1e-14 for a,b in zip(ys,ys[1:])) and min(ys)>=0 and max(ys)<=4
    from scipy.interpolate import PchipInterpolator
    ref=PchipInterpolator([float(t) for t in knots],values)
    assert max(abs(v-ref(float(t))) for t,v in zip(points,ys))<1e-13
    assert abs(float(f.integrate(0,7,digits=digits))-ref.integrate(0,7))<1e-12
    assert f.integrate(0,7,report=True).error_info['source_error']==F(1,1000)
    with pytest.raises(UnsupportedDomainError):w.interpolation([0,1],[1,w.I],method='pchip')(0)


def test_interpolation_defaults_local_piece_knots_and_precision():
    assert float(w.interpolation([0,1,2],[0,1,4])(F(1,2)))==.5
    f=w.interpolation([0,1,2,3,5],[0,1,0,2,-1],method='local-cubic')
    assert abs(float(f(F(3,2)))-.4375)<1e-14
    assert abs(float(f.derivative(2))+F(1,3))<1e-14
    assert abs(float(f.evaluate_many([2],order=1).values[0])+F(1,3))<1e-14
    with pytest.raises(UnsupportedDomainError):f.integrate(-1,1)
    with pytest.raises(UnsupportedDomainError):w.interpolation([0.,1.],[0.,1.],method='cubic').integrate(0,1,digits=50)
    for method in ['cubic','local-cubic','pchip']:
        assert float(w.interpolation([0,1],[1,3],method=method)(F(1,2)))==2
    with pytest.raises(ValueError):w.interpolation([0,1],[0,1],method='pchip',derivatives=[1,1])

@pytest.mark.parametrize('digits',[15,50])
def test_linear_fit_rank_condition_weights_and_predictions(digits):
    data=[(F(i,15),F(-3,4)+F(2,5)*(1-F(i,15))) for i in range(16)]
    fit=w.find_fit(data,a+b*(1-x),[a,b],x,digits=digits)
    c=mp.mp.clone();c.dps=70;tol=c.mpf('1e-13' if digits==15 else '1e-45')
    assert fit.converged and fit.identifiable and fit.rank==2
    assert abs(fit.point[0].to_mpmath(c)+c.mpf(3)/4)<tol
    assert abs(fit.point[1].to_mpmath(c)-c.mpf(2)/5)<tol
    assert abs(fit(F(1,2)).to_mpmath(c)+c.mpf(11)/20)<tol
    assert fit.confidence_intervals is None and fit.error_info['model_error'] is None
    singular=w.find_fit([(0,1),(1,1),(2,1)],a+b,[a,b],x,digits=digits)
    assert singular.converged and not singular.identifiable and singular.condition_number=='inf'
    assert max(abs(float(v)-.5) for v in singular.point)<1e-12
    weighted=w.find_fit([(0,0),(1,1),(2,2)],a,[a],x,weights=[1,2,1],digits=digits)
    assert abs(float(weighted.point[0])-1)<1e-14


def test_fit_precision_and_nonlinear_bounded_residuals():
    with pytest.raises(UnsupportedDomainError):w.find_fit([(0.,1.),(1.,2.)],a+b*x,[a,b],x,digits=50)
    data=[(F(i,5),w.exp(-2*w.number(F(i,5)))) for i in range(11)]
    fit=w.find_fit(data,a*w.exp(-b*x),[a,b],x,initial=[F(4,5),1],bounds=[(0,3),(0,4)])
    assert fit.converged and max(abs(float(v)-z) for v,z in zip(fit.point,[1,2]))<1e-8
    assert float(fit.residual_norm)<1e-8 and fit.rank==2
    with pytest.raises(UnsupportedDomainError):w.find_fit(data,a*w.exp(-b*x),[a,b],x,initial=[1,1],digits=50)
    residual=w.NumericFunction(lambda a,b:[a+b-3,a-b-1],dimension=2,shape=(2,))
    result=w.least_squares(residual,[a,b],[0,0],bounds=[(-4,4),(-4,4)])
    assert result.converged and result.rank==2 and 'estimated' in result.derivative_method
    assert max(abs(float(v)-z) for v,z in zip(result.point,[2,1]))<1e-8


def test_callback_minimum_bounds_curvature_and_maximum_sign():
    def f(t):
        assert 0<=t<=2
        return (t-1)**2
    result=w.find_minimum(w.NumericFunction(f,domain=((0,2),)),x,0)
    assert result.converged and abs(float(result.point[0])-1)<1e-7
    assert result.stability.classification=='estimated_local_minimum'
    assert 'estimated' in result.stability.curvature_method
    maximum=w.find_maximum(-(x-1)**2,x,0,bounds=[(-2,2)])
    assert maximum.converged and maximum.stability.classification=='strict_local_maximum'
    assert float(maximum.stability.tangent_eigenvalues[0])<0
    boundary=w.find_maximum(x,x,0,bounds=[(0,2)])
    assert boundary.converged and abs(float(boundary.point[0])-2)<1e-12
    assert float(boundary.stability.multipliers[0])<0
    with pytest.raises(UnsupportedDomainError):w.find_minimum(lambda x:x*x,x,1,digits=50)

@pytest.mark.parametrize('digits',[15,50])
def test_ode_observable_maximum_and_source_refinement(digits):
    t,u,v=w.symbols('t u v')
    solution=w.solve_ivp(w.ODESystem([v,-u],[u,v],t),(0,3),[0,1],digits=digits)
    result=w.find_maximum(solution.component(0),t,1,bounds=[(0,3)],digits=digits)
    assert result.converged and result.stability.classification=='estimated_local_maximum'
    assert abs(float(result.point[0])-math.pi/2)<1e-8
    assert abs(float(result.value)-1)<1e-10
    assert result.source_error_info['global_ode_error']=='unproved'


def test_script_conversion_fitting_maximum_and_default_cubic():
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    code='r=FindFit[{{0,2},{1,5},{2,8}},a+b*x,{a,b},x]; q=Interpolation[{{0,0},{1,1},{2,8},{3,27}}]; v=q[1/2]; m=FindMaximum[-(x-1)^2,{x,0}];'
    out=run_text(convert_text(code));assert abs(float(out.env['v'])-.125)<1e-14
    assert len(out.env['r'])==2 and abs(float(out.env['r'][0][1])-2)<1e-12
    assert float(out.env['m'][0])==0
    code="s=NDSolve[{y''[t]==-y[t],y[0]==0,y'[0]==1},y,{t,0,3}]; o=y[t]/.First[s]; m=FindMaximum[o,{t,1,0,3}];"
    out=run_text(convert_text(code));assert abs(float(out.env['m'][0])-1)<1e-10

@pytest.mark.parametrize('digits',[15,50])
def test_underdetermined_fit_and_residual_at_public_point(digits):
    r=w.find_fit([(0,1)],a+b,[a,b],x,digits=digits)
    assert r.rank==1 and r.reason=='rank_deficient_minimum_norm'
    assert max(abs(float(v)-.5) for v in r.point)<1e-14
    r=w.find_fit([(0,0),(1,1),(2,1)],a+b*x,[a,b],x,digits=digits)
    for (xx,yy),rr in zip([(0,0),(1,1),(2,1)],r.residuals.values):
        assert abs(float(r(xx))-yy-float(rr))<1e-14


def test_callback_flat_mode_and_vector_interpolation():
    r=w.classify_extremum(lambda z:z**4,x,0)
    assert r.classification!='strict_local_minimum' and r.curvature_error is not None
    f=w.interpolation([0,1,2],[[0,1],[1,2],[4,3]],method='cubic',interpolation_error=F(1,100))
    assert [float(v) for v in f.integrate(0,2).values]==pytest.approx([8/3,4])
    assert f.as_numeric_function().error_info['interpolation_error']==F(1,100)
    with pytest.raises(ValueError):w.interpolation([0,1],[0,1],source_error=1j)
    with pytest.raises(ValueError):w.find_fit([(0,1)],a,[a],x,source_error=-1)


def test_converted_source_exclusions_and_mp_ode_expression():
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    for code in ['r=FindFit[{{0,1},{1,2}},a*x/x,{a},x];','m=FindMaximum[x/x,{x,1}];']:
        with pytest.raises(ScriptError,match="source exclusions"):run_text(convert_text(code))
    code="s=NDSolve[{y''[t]==-y[t],y[0]==0,y'[0]==1},y,{t,0,3},WorkingPrecision->50]; o=y[t]/.First[s]; m=FindMaximum[o,{t,1,0,3},WorkingPrecision->50];"
    result=run_text(convert_text(code)).env['m']
    assert abs(float(result[0])-1)<1e-14

@pytest.mark.parametrize('digits',[15,50])
def test_nonuniform_mathematica_local_cubic_receipt(digits):
    import json,re
    from pathlib import Path
    rows=json.loads((Path(__file__).parents[1]/'benchmarks/physics_round2_r2_interpolation_control.json').read_text())
    reference=next(r for r in rows if r['digits']==digits)
    c=mp.mp.clone();c.dps=70
    def read(s):return c.mpf(re.sub(r'`[0-9.]*','',s).replace('*^','e'))
    knots=[0,F(1,7),1,F(5,3),3,4,7];values=[1,2,0,4,-1,2,3]
    points=sorted(knots+[(a+b)/2 for a,b in zip(map(F,knots),map(F,knots[1:]))])
    f=w.interpolation(knots,values,method='local-cubic')
    tolerance=c.mpf('1e-12' if digits==15 else '1e-44')
    for order,key in [(0,'values'),(1,'derivatives')]:
        for point,ref in zip(points,reference[key]):
            assert abs(f.derivative(point,order=order,digits=digits).to_mpmath(c)-read(ref))<tolerance
    assert abs(f.integrate(0,7,digits=digits).to_mpmath(c)-read(reference['integral']))<tolerance


def test_nonlinear_budget_failure_and_domain_intersection():
    r=w.least_squares([w.exp(a)-10],a,0,max_evaluations=1)
    assert not r.converged
    f=w.NumericFunction(lambda z:[z-2],shape=(1,),domain=((0,1),))
    r=w.least_squares(f,a,F(1,2),bounds=[(-2,2)])
    assert r.converged and abs(float(r.point[0])-1)<1e-8
    with pytest.raises(ValueError):w.find_minimum(w.NumericFunction(lambda z:z*z,domain=((0,1),)),x,0,bounds=[(2,3)])


def test_seeded_nonuniform_mathematica_tables():
    import json
    from pathlib import Path
    p=Path(__file__).parents[1]/'benchmarks'
    inputs=json.loads((p/'physics_round2_r2_interpolation_inputs.json').read_text())
    outputs=json.loads((p/'physics_round2_r2_interpolation_random.json').read_text())
    for (xs,ys),ref in zip(inputs,outputs):
        f=w.interpolation(xs,ys,method='local-cubic')
        points=sorted(xs+[F(a+b,2) for a,b in zip(xs,xs[1:])])
        for order,key in [(0,'values'),(1,'derivatives')]:
            actual=[float(v) for v in f.evaluate_many(points,order=order,digits=50).values]
            assert actual==pytest.approx(ref[key],rel=1e-13,abs=1e-12)
        assert float(f.integrate(xs[0],xs[-1],digits=50))==pytest.approx(ref['integral'],rel=1e-13,abs=1e-10)


def test_cosmology_composition_precision_refinement_and_reference():
    import sys,json,re
    from pathlib import Path
    p=Path(__file__).parents[1]/'benchmarks'
    sys.path.insert(0,str(p))
    try:
        from physics_round2_r2 import cosmology_workflow
        rows=cosmology_workflow()
    finally:sys.path.remove(str(p))
    reference=json.loads((p/'physics_round2_r2_workflow_mathematica.json').read_text())
    c=mp.mp.clone();c.dps=70
    def number(s):return c.mpf(re.sub(r'`[0-9.]*','',s).replace('*^','e'))
    for row,ref in zip(rows,reference):
        tol=c.mpf('1e-9' if row['digits']==15 else '1e-27' if row['digits']==30 else '1e-45')
        assert row['complete'] and row['converged'] and row['classification']=='estimated_local_maximum'
        assert max(abs(number(a)-number(b)) for a,b in zip(row['parameters'],ref['parameters']))<tol
        assert abs(number(row['maximum'])-number(ref['endpoint_value']))<tol
        assert number(ref['endpoint_derivative'])>0 and number(row['location'][0])==c.mpf(1)/4
        assert number(row['residual_norm'])>c.mpf('.02')  # deterministic model mismatch, not a noise estimate
        assert row['source_error_info']['global_ode_error']=='unproved'
    assert max(abs(number(a)-number(b)) for a,b in zip(rows[1]['parameters'],rows[2]['parameters']))<c.mpf('1e-27')
