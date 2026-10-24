"""Owned computation inputs, versioned constructors and conservative ancestry.

Recipe families are not independent samples: stages share their mechanism and
historical related families retain their original whole-component partition.
No external expression or solver answer enters these constructors.
"""
import random
from .. import kernel
from ..contracts import Budget
from ..serialization import digest_json
from . import search_seed_families as F
from .authored_extra_families import Dom,E,R,V,add,mul,det

VERSION='owned-curriculum/1'
# Producing computations, not different random coefficients of one template.
# Three captured quantities per computation remain in ONE ancestry component.
RECIPES={
    'schur_update':('train','linear_elimination'),
    'pole_residues':('train',None),
    'riccati_filter':('train','kalman_riccati'),
    'twoport_product':('train','two_port_cascade'),
    'log_product_derivative':('train',None),
    'discrete_correlation':('train',None),
    'q_product_coefficient':('train','principal_specialisation'),
    'sensitivity_recursion':('train',None),
    'bernstein_moments':('train','bernstein_operator'),
    'euclid_update':('train','remainder_sequence'),
    'scattering_chain':('train','two_port_cascade'),
    'coordinate_pullback':('train','linear_elimination'),
    'bernoulli_convolution':('validation',None),
    'series_reversion':('validation','pade_reconstruction'),
    'continued_convergents':('validation',None),
    'characteristic_traces':('validation','secular_determinant'),
    'discrete_lagrangian':('validation',None),
    'projective_crossratio':('validation',None),
}


def legacy_roles(partition):
    roles={}
    for row in partition['records']:
        value=(row['split'],row['component'])
        if roles.setdefault(row['family'],value)!=value:raise ValueError('historical family partition conflict')
    return roles


def descriptors(partition, *, count=2500):
    """Stable, outcome-independent candidate order, balanced across families.

    The staging runner screens size/resources, deduplicates, and applies quotas.
    Increasing count adds instances; it never manufactures new family counts.
    """
    if not 1<=count<=50000:raise ValueError('curriculum count bound')
    roles=legacy_roles(partition)
    families=[('legacy',f) for f in sorted(F.FAMILIES) if f in roles and roles[f][0]!='excluded']
    families += [('fresh',f'{name}/{stage}') for name in sorted(RECIPES) for stage in range(3)]
    for index in range(count):
        kind,family=families[index%len(families)];instance=index//len(families)
        if kind=='legacy':
            candidates=F.candidates(family);item=candidates[instance%len(candidates)]
            role,component=roles[family]
            yield {'schema':VERSION,'kind':kind,'family':family,'key':item['key'],'variant':instance//len(candidates),
                'split':role,'component':'legacy/'+component,'index':instance}
        else:
            name,stage=family.split('/');role,related=RECIPES[name]
            if related is not None:
                inherited,component=roles[related]
                if inherited!=role:raise ValueError(f'{name} conflicts with historical ancestry')
                component='legacy/'+component
            else:component=VERSION+'/'+name
            yield {'schema':VERSION,'kind':kind,'family':family,'recipe':name,'stage':int(stage),'index':instance,
                'split':role,'component':component}


def _fresh(d):
    x,y,z=V('x y z');dom=Dom();rng=random.Random(digest_json(d));a=2+d['index']%11;n=3+d['index']%4;s=d['stage'];name=d['recipe']
    q=lambda k:x+(k+1)*y+a
    poly=lambda shift: add((rng.randint(1,7)+y*(i%2))*x**i for i in range(n+shift))
    if name=='schur_update':
        A=[[q(i+j)+x**(1+(i+j)%2) for j in range(3)] for i in range(3)]
        S=[[A[i][j]-dom.div(A[i][0]*A[0][j],A[0][0]) for j in (1,2)] for i in (1,2)]
        values=[S[0][0]*S[1][1]-S[0][1]*S[1][0],dom.div(S[0][0]+S[1][1],S[0][0]*S[1][1]-S[0][1]*S[1][0]),S[0][1]+S[1][0]]
    elif name=='pole_residues':
        roots=[(i+1)*y+a+i*i for i in range(n)];weights=[dom.div(1,mul(t-u for u in roots if u!=t)) for t in roots]
        values=[add(dom.div(w*t**s,x-t) for w,t in zip(weights,roots)),add(dom.div(w,x-t)**2 for w,t in zip(weights,roots)),add(dom.div(w*q(i),x-t) for i,(w,t) in enumerate(zip(weights,roots)))]
    elif name=='riccati_filter':
        P=x+y;gain=E(0);innovation=E(0)
        for i in range(n):
            predicted=(1+x)**2*P+q(i);gain=dom.div(predicted,predicted+y+a)
            innovation+=(1-gain)*q(i);P=(1-gain)**2*predicted+gain**2*(y+a)
        values=[P,gain,innovation]
    elif name in ('twoport_product','scattering_chain'):
        M=[[E(1),E(0)],[E(0),E(1)]]
        for i in range(n):
            t=dom.div(q(i),x+a+i+1)
            T=[[E(1),t],[E(0),E(1)]] if i%2 else [[E(1),E(0)],[t,E(1)]]
            M=[[add(M[j][k]*T[k][l] for k in range(2)) for l in range(2)] for j in range(2)]
        values=[dom.div(M[0][0]*(x+y)+M[0][1],M[1][0]*(x+y)+M[1][1]),M[0][0]*M[1][1]-M[0][1]*M[1][0],dom.div(M[0][0]+M[1][1],M[0][1]+M[1][0])]
    elif name=='log_product_derivative':
        P=mul(q(i) for i in range(n));g=add(dom.inv(q(i)) for i in range(n))
        values=[g,dom.div(kernel.differentiate(P,x),P),kernel.differentiate(g,x)+g*g]
    elif name=='discrete_correlation':
        terms=[dom.div((i+a)**2,(x+i+a)*(y+i+a+1)) for i in range(n+2)]
        values=[add(terms),add((x+i)*t for i,t in enumerate(terms)),add(t*terms[-1-i] for i,t in enumerate(terms))]
    elif name=='q_product_coefficient':
        t=dom.div(x,y+a);product=E(1);coeff=[E(1)]
        for i in range(1,n+2):
            factor=1-t**i;product*=factor
            coeff=[(coeff[k] if k<len(coeff) else E(0))-(t**i*coeff[k-1] if k else E(0)) for k in range(len(coeff)+1)]
        values=[dom.div(coeff[min(n,len(coeff)-1)],product),dom.div(kernel.differentiate(product,x),product),add(coeff[i]*(x+y)**i for i in range(len(coeff)))]
    elif name=='sensitivity_recursion':
        value=x+y;gradient=E(1);curvature=E(0)
        for i in range(n):
            den=1+(y+i+1)*value;dom.guard(den)
            curvature=dom.div(curvature,den**2)-dom.div(2*(y+i+1)*gradient**2,den**3)
            gradient=dom.div(gradient,den**2);value=dom.div(value,den)+q(i)
        values=[gradient,curvature,dom.div(gradient,value)]
    elif name=='bernstein_moments':
        from math import comb
        t=dom.div(x,x+y+a);weights=[comb(n,i)*t**i*(1-t)**(n-i) for i in range(n+1)]
        values=[add((i+a)**(s+1)*w for i,w in enumerate(weights)),add(q(i)*w for i,w in enumerate(weights)),dom.div(add(i*i*w for i,w in enumerate(weights)),add((i+1)*w for i,w in enumerate(weights)))]
    elif name=='euclid_update':
        f=poly(2);g=poly(1);lead=kernel.ws.coeff(g,x**n)
        # Leading cancellation is one genuine unnormalized long-division step.
        lead_f=kernel.ws.coeff(f,x**(n+1));r=f-dom.div(lead_f,lead)*x*g
        values=[r,dom.div(r,g),kernel.differentiate(r,x)*g-r*kernel.differentiate(g,x)]
    elif name=='coordinate_pullback':
        u=dom.div(x,x+y+a);v=dom.div(y,x+2*y+a);P=poly(2)
        f=kernel.ws.substitute(P,{x:u,y:v})
        values=[f,kernel.differentiate(f,x),dom.div(f,u+v)]
    elif name=='bernoulli_convolution':
        from math import comb
        B=[E(1)]
        for k in range(1,n+5):B.append(-R(1,k+1)*add(comb(k+1,j)*B[j] for j in range(k)))
        p=add(comb(n+4,k)*B[k]*(x+y)**(n+4-k) for k in range(n+5))
        values=[p,add(kernel.ws.substitute(p,{x:x+i}) for i in range(n)),kernel.differentiate(p,x)]
    elif name=='series_reversion':
        # Coefficients of (1+a*t+b*t^2)^(-m), from its differential recurrence.
        m=n+s;A=dom.div(x+y,x+a);B=dom.div(y+a,x+y+1);c=[E(1)]
        for k in range(1,n+4):c.append(-R(1,k)*(A*(k-1+m)*c[k-1]+(B*(k-2+2*m)*c[k-2] if k>1 else 0)))
        values=[c[-1],add(c[k]*x**k for k in range(len(c))),dom.div(c[-1],c[-2])]
    elif name=='continued_convergents':
        p0,p1,q0,q1=E(1),q(0),E(0),E(1)
        for k in range(1,n+3):
            term=dom.div(q(k),x+k+a);p0,p1=p1,term*p1+p0;q0,q1=q1,term*q1+q0
        values=[dom.div(p1,q1),p1*q0-p0*q1,dom.div(p1+p0,q1+q0)]
    elif name=='characteristic_traces':
        A=[[q(i+j)+R(i+1,j+1)*x**(1+(i+j)%2) for j in range(3)] for i in range(3)];M=[r[:] for r in A];cs=[]
        for k in range(1,4):
            c=-R(1,k)*add(M[i][i] for i in range(3));cs.append(c)
            M=[[add(A[i][l]*(M[l][j]+(c if l==j else 0)) for l in range(3)) for j in range(3)] for i in range(3)]
        values=[cs[2],add(c*x**(2-i) for i,c in enumerate(cs)),cs[1]*cs[1]-cs[0]*cs[2]]
    elif name=='discrete_lagrangian':
        L=dom.div((x-y)**2,1+x*y)+dom.div((y-z)**2,1+y*z)+dom.div((x+z)**2,a+x*z)
        values=[kernel.differentiate(L,y),kernel.differentiate(kernel.differentiate(L,y),x),dom.div(kernel.differentiate(L,x),kernel.differentiate(L,z))]
        for node in kernel.conditions(L,Budget()):dom.guard(kernel.decode(node['expression_cbor']))
    elif name=='projective_crossratio':
        ts=[dom.div(x+i+y*i*i,x+a+i*i) for i in range(4)]
        u,v,w,t=ts;cross=dom.div((u-w)*(v-t),(u-t)*(v-w))
        values=[cross,dom.div(1,cross)+dom.div(1,1-cross),kernel.differentiate(cross,x)]
    else:raise ValueError('unknown owned recipe')
    return values[s],dom


def build(descriptor):
    if descriptor.get('schema')!=VERSION:raise ValueError('owned constructor version')
    if descriptor.get('split') not in ('train','validation'):raise ValueError('owned partition')
    if descriptor['kind']=='legacy':return F.candidate_variant(descriptor['family'],descriptor['key'],descriptor['variant'])['build']()
    if descriptor['kind']=='fresh' and descriptor['recipe'] in RECIPES and type(descriptor['stage']) is int and 0<=descriptor['stage']<3:
        role,related=RECIPES[descriptor['recipe']]
        if descriptor['split']!=role:raise ValueError('recipe partition differs')
        if related is None and descriptor['component']!=VERSION+'/'+descriptor['recipe']:raise ValueError('recipe ancestry differs')
        return _fresh(descriptor)
    raise ValueError('unregistered constructor')


def row(descriptor):
    expr,dom=build(descriptor)
    if expr is None:raise ValueError('constructor unavailable for this parameter')
    guards={c['digest']:c for c in kernel.conditions(expr,Budget())}
    for key,g in dom.guards.items():guards[key]={'kind':'nonzero','digest':key,'expression':kernel.text(g),'expression_cbor':kernel.encode(g)}
    provenance={'source':'original_constructor','constructor_version':VERSION,'descriptor':descriptor,'external_expression_used':False}
    return {'id':digest_json([VERSION,descriptor]),'expression_cbor':kernel.encode(expr),'conditions':tuple(guards[k] for k in sorted(guards)),
        'component':descriptor['component'],'split':descriptor['split'],'provenance':provenance}


def regenerate(provenance):return row(provenance['descriptor'])
