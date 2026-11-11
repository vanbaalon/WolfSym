"""Roadmap Stage 4: scalar physics functions and controlled identities."""
from build_reference import entry
G=['physics-special-functions']
GUIDE=dict(name=G[0],title='Physics special functions',summary='Harmonic sums, shifted zeta, Barnes G, Jacobi theta and bounded special-function identities.',sections=[('Native scalar functions',['harmonic_number','hurwitz_zeta','barnes_g','elliptic_theta','stieltjes_gamma']),('Explicit reductions',['function_expand','whittaker_w','chebyshev_t','chebyshev_u','gegenbauer_c'])])
SETUP="from wolfsymb import *\nx,z,q = symbols('x z q')"
SCRIPT_EXAMPLES={'harmonic_number':'harmonicNumber(5)', 'hurwitz_zeta':'functionExpand(hurwitzZeta(2,3))',
 'barnes_g':'barnesG(5)', 'elliptic_theta':'ellipticTheta(3,0,1/5)', 'stieltjes_gamma':'stieltjesGamma(1)',
 'function_expand':'functionExpand(hurwitzZeta(2,3))', 'whittaker_w':'whittakerW(0,1/2,z)',
 'chebyshev_t':'chebyshevT(4,x)', 'chebyshev_u':'chebyshevU(4,x)', 'gegenbauer_c':'gegenbauerC(3,3/4,x)'}
def page(name,signature,description,aliases,details,examples):
 examples=['%ws\n'+SCRIPT_EXAMPLES[name]]+examples
 return entry(name,[(signature,description)],guides=G,setup=SETUP,aliases=aliases,status='partial',details=details,examples={'Basic examples':examples},related=['evaluate','series','diff','function_expand'],errors={'E_DOMAIN':'outside the documented domain or degree/index bounds'},algorithms='Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).')
ENTRIES=[
 page('harmonic_number','harmonic_number(n, r=None)','H_n or generalized H_n^(r).',['HarmonicNumber','harmonicNumber'],[
  'Python and scripts evaluate finite rational sums for integer 0<=n<=100000 and integer |r|<=32. Native L0 folds n<=64; larger sums are explicit constructor work. Other inputs retain an exact head.',
  'Negative integer orders down to -32 reduce to Bernoulli polynomials; order zero is n. Complex continuation uses digamma at r=1, and deflated Hurwitz-zeta differences near r=1.',
  'd/dn is implemented; general order derivatives remain formal. Taylor series in n and order expansions at r=1 are supported. Principal branch in n+1; negative integer n may be singular.'
 ],['harmonic_number(5), harmonic_number(5, 2)','series(harmonic_number(x),x,0,3)','evaluate(harmonic_number(rational(2,3),1+rational(1,10**40)),backend="arb",digits=50)']),
 page('hurwitz_zeta','hurwitz_zeta(s,a)','Shifted zeta with Mathematica argument order.',['HurwitzZeta','hurwitzZeta'],[
  'Principal branch in a. A simple pole at s=1. Nonpositive integer shifts are excluded from the supported numeric contract, except polynomial reductions for integer -32<=s<=0.',
  'd/da=-s*zeta(s+1,a); d/ds remains a formal derivative. Laurent series at s=1 use generalized Stieltjes constants. Taylor series in regular shifts use exact derivatives.',
  'function_expand reduces positive integer shifts <=128 and positive integer orders <=32; even-order constants reuse native Bernoulli values.'
 ],['function_expand(hurwitz_zeta(2,3))','series(hurwitz_zeta(1+x,3),x,0,2)','diff(hurwitz_zeta(2,z),z)']),
 page('barnes_g','barnes_g(z)','Entire Barnes G, G(1)=1 and G(z+1)=Gamma(z)G(z).',['BarnesG','barnesG'],[
  'Native exact nonpositive integer zeros and positive integer values through 32. Other values use certified acb_barnes_g.',
  'The derivative uses G times a digamma expression. At nonpositive integers this representation has removable singularities: use series to evaluate derivatives there.',
  'Taylor series at regular arguments; recurrence handles zero centers 0,-1,...,-32. log(barnes_g(z)) is the principal logarithm of G, not an analytically continued log-G.'
 ],['barnes_g(5)','series(barnes_g(x),x,0,2)','evaluate(barnes_g(rational(2,3)+I/5),backend="arb",digits=50)']),
 page('elliptic_theta','elliptic_theta(j,z,q=None)','Jacobi theta_j(z,q); the two-argument form sets z=0.',['EllipticTheta','ellipticTheta'],[
  'j is an exact integer 1..4; |q|<1. Classical argument z, nome q=exp(i*pi*tau). The Arb adapter uses z/pi and Log(q)/(i*pi). Theta 1/2 use principal q^(1/4).',
  'z derivatives through order 64 evaluate with certified theta jets. The first q derivative is -theta_zz/(4*q); higher q derivatives may remain formal. The index is discrete.',
  'Series in q about zero are Fourier/Puiseux expansions; Taylor series in z are supported. Simultaneous z and q expansions are rejected. No continuation outside the unit nome disk.'
 ],['elliptic_theta(3,0), elliptic_theta(2,0)','series(elliptic_theta(2,z,x),x,0,3)','evaluate(elliptic_theta(3,rational(1,3),rational(999,1000)),backend="arb",digits=50)']),
 page('stieltjes_gamma','stieltjes_gamma(n, a=None)','Stieltjes constant gamma_n(a): the regular Laurent coefficients of Hurwitz zeta at s=1.',['StieltjesGamma','stieltjesGamma'],[
  'zeta(s,a) = 1/(s-1) + sum_n (-1)^n gamma_n(a) (s-1)^n/n!; the one-argument form is a=1, with gamma_0 = EulerGamma. Other values keep an exact head.',
  'Numerical values through Arb. Laurent series of hurwitz_zeta at s=1 are written with these constants.'
 ],['stieltjes_gamma(0), stieltjes_gamma(1)','evaluate(stieltjes_gamma(1),backend="arb",digits=30)','series(hurwitz_zeta(1+x,3),x,0,1)']),
 page('function_expand','function_expand(expr, assumptions=None, report=False)','Apply bounded, branch-aware special-function identities.',['FunctionExpand','functionExpand'],[
  'Expands harmonic and shifted-zeta identities, then calls the existing hypergeometric simplifier, core C3 Gamma/polygamma shift reduction and C4 special-values registry.',
  'report=True includes value, required_conditions, assumptions, source_domain and applied identities. Source cuts remain metadata. A default expression result carries the original domain implicitly; use the report when exporting conditions.',
  'Unsupported identities stay unchanged. No unrestricted Mathematica FunctionExpand equivalence or minimal-form guarantee. General parameter derivative heads are retained.'
 ],['function_expand(hurwitz_zeta(2,3))','function_expand(harmonic_number(z))','function_expand(hurwitz_zeta(2,x),report=True)["required_conditions"]']),
 page('whittaker_w','whittaker_w(k,m,z)','Principal Whittaker W via exp(-z/2)*z^(m+1/2)*U(m-k+1/2,1+2*m,z).',['WhittakerW','whittakerW'],[
  'An explicit expression over the existing confluent hypergeometric U engine, not a new native head. Branches and parameter-derivative limitations are inherited from U and principal powers.'
 ],['whittaker_w(0,rational(1,2),z)']),
 page('chebyshev_t','chebyshev_t(n,x)','Exact Chebyshev polynomial T_n(x).',['ChebyshevT','chebyshevT'],['Degree must be an integer 0..256. Uses the terminating three-term recurrence. Noninteger degrees raise a typed error.'],['chebyshev_t(4,x)']),
 page('chebyshev_u','chebyshev_u(n,x)','Exact Chebyshev polynomial U_n(x).',['ChebyshevU','chebyshevU'],['Degree must be an integer 0..256; U_0=1 and U_1=2*x.'],['chebyshev_u(4,x)']),
 page('gegenbauer_c','gegenbauer_c(n,lam,x=None)','Gegenbauer C_n^lambda(x), or the renormalized two-argument form.',['GegenbauerC','gegenbauerC'],[
  'Three arguments: integer degree 0..256, C_0=1 and C_1=2*lambda*x. Two arguments: 2*T_n(x)/n, degree 1..256. The two-argument degree-zero pole raises a typed error.'
 ],['gegenbauer_c(3,rational(3,4),x)','gegenbauer_c(2,x)']),
]
