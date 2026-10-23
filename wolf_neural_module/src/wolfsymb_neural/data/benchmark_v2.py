"""Coverage revision: operation-derived swell and construction-disjoint holdouts.

The v1 frozen candidate and its generator are untouched. Categories describe
sources; construction lineage, not operation names or coefficient rows, splits.
"""
from dataclasses import dataclass
from fractions import Fraction
import itertools
import math
import random

from .. import kernel
from ..contracts import Budget
from ..measures import leaf_count
from ..errors import ResourceLimit
from .benchmark_v1 import renaming_fingerprint, scaled_expression as legacy_scaled

VERSION = 'scalar-benchmark/2'
STRATA = ((100,299), (300,999), (1000,10000))
GROUPS = (
    ('propagator_channels','train','propagator',('shared_mass','mixed_mass','weighted_numerators','repeated_propagator','coupled_channels')),
    ('expanded_rational_identities','train','hidden_cancellation',('cross_cancel','disguised_zero','separated_pair_cancel','fraction_product_identity','resolvent_identity')),
    ('rational_differentiation','train','natural_swell',('derivative_rational','mixed_derivative','jacobian_entry','hessian_entry')),
    ('nested_rational','train','representation',('nested_fraction',)),
    ('polynomial_products','train','representation',('expanded_product_chain','sparse_horner_blocks','monomial_content_blocks')),
    ('irreducible_spectra','validation','propagator',('quadratic_spectral_sum',)),
    ('rational_coefficient_collection','validation','representation',('multivariate_collect_blocks',)),
    ('determinant_identities','validation','hidden_cancellation',('rank_one_determinant','vandermonde_determinant')),
    ('rational_generating_series','validation','natural_swell',('series_reciprocal_quadratic','series_reciprocal_cubic')),
    ('interpolation_divided_differences','test','propagator',('finite_difference_resolvent',)),
    ('tridiagonal_elimination','test','representation',('continued_fraction_coordinates',)),
    ('interpolation_divided_differences','test','hidden_cancellation',('lagrange_barycentric','newton_interpolation')),
    ('tridiagonal_elimination','test','natural_swell',('gaussian_schur_entry','gaussian_ldu_entry')),
)
REGISTRY = {name:{'id':name,'split':split,'category':category,'relationship_group':group}
            for group,split,category,names in GROUPS for name in names}
LIMITS = Budget(max_nodes=10000,max_power=256)
LEGACY = {name for name, info in REGISTRY.items() if info['split']=='train'}-{
    'derivative_rational','mixed_derivative','jacobian_entry','hessian_entry',
    'expanded_product_chain','sparse_horner_blocks','monomial_content_blocks'}


def registry_manifest():
    counts = {split:sum(r['split']==split for r in REGISTRY.values()) for split in ('train','validation','test')}
    coverage = {split:{category:sum(r['split']==split and r['category']==category for r in REGISTRY.values())
                      for category in ('propagator','representation','hidden_cancellation','natural_swell')}
                for split in counts}
    groups = {}
    for info in REGISTRY.values():
        if groups.setdefault(info['relationship_group'],info['split']) != info['split']:
            raise ValueError('related construction lineage crosses partitions')
    assert counts=={'train':18,'validation':6,'test':6}
    return {'schema':VERSION,'status':'development_candidate','templates':list(REGISTRY.values()),
            'split_counts':counts,'category_counts':coverage,'size_strata':STRATA,
            'coverage_gate':'construction coverage present; mathematical audit and review required',
            'natural_swell':'differentiate, coefficient extraction, or tridiagonal elimination performed after size parameters are chosen',
            'legacy_scaling':'11 retained train templates use the disclosed v1 coordinate map; no held-out or natural-swell template does',
            'relationship_policy':'shared construction ancestry and all renaming/parameter augmentations stay in one partition',
            'frozen_v1_policy':'unchanged; no frozen v1 test template is reassigned to train'}


@dataclass
class Construction:
    value: object
    provenance: dict
    reference: object = None


def _product(values):
    result=kernel.ws.number(1)
    for value in values: result=result*value
    return result


def _expand(value):
    return kernel.ws.expand(value,max_terms=10000)


def _determinant(matrix):
    n=len(matrix)
    result=kernel.ws.number(0)
    for perm in itertools.permutations(range(n)):
        inversions=sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
        term=_product(matrix[i][perm[i]] for i in range(n))
        result=result+(-term if inversions%2 else term)
    return result


def construct(template, seed, width):
    if template not in REGISTRY or type(width) is not int or not 1<=width<=192:
        raise ValueError('unknown template or unsupported construction width')
    rng=random.Random(seed)
    a,b,c,d=(rng.randint(1,19) for _ in range(4))
    x,y,z,t=kernel.ws.symbols('x y z t')
    provenance={'template':template,'width':width,'parameters':[a,b,c,d]}
    def result(value,operation,reference=None,**extra):
        return Construction(value,{**provenance,'operation':operation,**extra},reference)
    if template in LEGACY:
        return result(legacy_scaled(template,seed,width),'legacy_coordinate_map/1')
    if template in {'derivative_rational','mixed_derivative','jacobian_entry','hessian_entry'}:
        numerator=_product(x+(a+i)*y+(b+i)*z+1 for i in range(width))
        denominator=(x+c*y+z+d)*(x+y+b*z+c)
        source=numerator/denominator
        if template=='derivative_rational': value=kernel.differentiate(source,x)
        elif template=='mixed_derivative': value=kernel.differentiate(kernel.differentiate(source,x),y)
        elif template=='jacobian_entry': value=kernel.jacobian_entry(source,y)
        else: value=kernel.differentiate(source,y,2)
        return result(value,template,source_cbor=kernel.encode(source),variables=['x','y'] if template=='mixed_derivative' else ['x' if template=='derivative_rational' else 'y'],order=2 if template=='hessian_entry' else 1)
    if template=='expanded_product_chain':
        reference=_product(x+(a+i)*y+(b+i)*z+i for i in range(width+1))
        return result(_expand(reference),'expand_polynomial_product',reference)
    if template=='sparse_horner_blocks':
        reference=sum((y+(a+i)*z+b)*(x+c)**i for i in range(1,width+2))
        return result(_expand(reference),'expand_horner_blocks',reference)
    if template=='monomial_content_blocks':
        reference=a*x*x*y*sum((x+(b+i)*y+c*z)**i for i in range(1,width+2))
        return result(_expand(reference),'expand_monomial_content',reference)
    if template=='quadratic_spectral_sum':
        value=sum(((a+i)*x+b*y+z)/(x*x+(c+i)*y*y+d+i) for i in range(width+1))
        return result(value,'irreducible_quadratic_spectral_sum')
    if template=='multivariate_collect_blocks':
        value=sum(((y+i*z)**2/(z+a)+(b*z+c)/(y+d))*x**i for i in range(1,width+2))
        return result(_expand(value),'expanded_rational_coefficient_blocks')
    if template=='rank_one_determinant':
        n=width+1
        if n>5: raise ValueError('determinant dimension exceeds bounded catalogue')
        diagonal=[x+(a+i)*y+b+i for i in range(n)]
        u=[z+(i+1)*t for i in range(n)]; v=[c+i for i in range(n)]
        matrix=[[(diagonal[i] if i==j else 0)+u[i]*v[j] for j in range(n)] for i in range(n)]
        reference=_product(diagonal)*(1+sum(u[i]*v[i]/diagonal[i] for i in range(n)))
        return result(_determinant(matrix),'rank_one_determinant',reference,dimension=n)
    if template=='vandermonde_determinant':
        n=width+1
        if n>5: raise ValueError('determinant dimension exceeds bounded catalogue')
        points=[x**(i+1)+y**(i%3+1)+(a+i)*z+b+i*i for i in range(n)]
        matrix=[[point**j for j in range(n)] for point in points]
        reference=_product(points[j]-points[i] for i in range(n) for j in range(i+1,n))
        return result(_determinant(matrix),'vandermonde_determinant',reference,dimension=n)
    if template.startswith('series_reciprocal_'):
        source=1/(a+(y+b*z)*x+(z+c)*x*x+((y*z+d)*x**3 if template.endswith('cubic') else 0))
        order=width+2
        return result(kernel.series_coefficient(source,x,order),'series_coefficient',source_cbor=kernel.encode(source),variable='x',order=order)
    if template=='finite_difference_resolvent':
        n=width+2
        poles=[x+(a+i)*y+b for i in range(n+1)]
        value=sum(((-1)**i*math.comb(n,i))/poles[i] for i in range(n+1))
        reference=kernel.ws.number(math.factorial(n))*y**n/_product(poles)
        return result(value,'divided_difference_resolvent',reference,order=n)
    if template in {'lagrange_barycentric','newton_interpolation'}:
        n=width+2; nodes=[a+i for i in range(n)]
        values=[(point*z+b*y)**(n-1)+c*point for point in nodes]
        reference=(x*z+b*y)**(n-1)+c*x
        if template=='lagrange_barycentric':
            weights=[Fraction(1,math.prod(nodes[i]-nodes[j] for j in range(n) if j!=i)) for i in range(n)]
            # Exact rational weights; no Python floating division.
            weights=[kernel.ws.number(w.numerator)/w.denominator for w in weights]
            value=sum(weights[i]*values[i]/(x-nodes[i]) for i in range(n))/sum(weights[i]/(x-nodes[i]) for i in range(n))
        else:
            differences=[_expand(value) for value in values]
            coefficients=[differences[0]]
            for order in range(1,n):
                differences=[(differences[i+1]-differences[i])/(nodes[i+order]-nodes[i]) for i in range(n-order)]
                coefficients.append(differences[0])
            value=coefficients[-1]
            for i in range(n-2,-1,-1): value=coefficients[i]+(x-nodes[i])*value
        return result(value,template,reference,points=n,degree=n-1)
    if template in {'continued_fraction_coordinates','gaussian_schur_entry','gaussian_ldu_entry'}:
        n=width+2
        diagonal=[x+(a+i)*y+b+i for i in range(n)]
        right=[z+c+i*y for i in range(n)]
        if template=='continued_fraction_coordinates':
            # Unexpanded continuants are a finite continued-fraction coordinate
            # representation. Polynomial degree grows linearly, not with the
            # size of the duplicated expression tree.
            older=kernel.ws.number(1); previous=diagonal[0]
            for entry in diagonal[1:]: older,previous=previous,entry*previous-z*z*older
            reference=diagonal[0]
            for entry in diagonal[1:]: reference=entry-z*z/reference
            return result(previous/older,'unexpanded_continuant_quotient',reference,dimension=n)
        pivots=[diagonal[0]]; modified=[right[0]]
        for i in range(1,n):
            modified.append(right[i]-z*modified[-1]/pivots[-1])
            pivots.append(diagonal[i]-z*z/pivots[-1])
        value=modified[-1]/pivots[-1]
        kolder=kernel.ws.number(1); kprevious=diagonal[0]; rprevious=right[0]
        for i in range(1,n):
            # Independent continuant/Cramer's-rule reference. Keep its DAG
            # recurrence rather than expanding a large auxiliary polynomial:
            # reference swell must not exclude otherwise eligible inputs.
            kcurrent=diagonal[i]*kprevious-z*z*kolder
            rcurrent=right[i]*kprevious-z*rprevious
            kolder,kprevious,rprevious=kprevious,kcurrent,rcurrent
        if template=='gaussian_schur_entry': reference=rprevious/kprevious
        else:
            for i in range(n-2,-1,-1): value=(modified[i]-z*value)/pivots[i]
            tail=[kernel.ws.number(1)]*(n+2); tail[n]=kernel.ws.number(1); tail[n+1]=kernel.ws.number(0)
            for i in range(n-1,-1,-1): tail[i]=diagonal[i]*tail[i+1]-z*z*tail[i+2]
            reference=sum((-z)**j*tail[j+1]*right[j] for j in range(n))/kprevious
        return result(value,'tridiagonal_forward_elimination' if template=='gaussian_schur_entry' else 'tridiagonal_ldu_back_substitution',reference,dimension=n,
                      diagonal_cbor=[kernel.encode(e) for e in diagonal],off_diagonal_cbor=kernel.encode(z),rhs_cbor=[kernel.encode(e) for e in right])
    raise ValueError('constructor missing')


def maximum_width(template):
    if template in LEGACY: return 192
    if template=='finite_difference_resolvent': return 192
    if template in {'rank_one_determinant','vandermonde_determinant'}: return 4
    if template in {'continued_fraction_coordinates','gaussian_schur_entry','gaussian_ldu_entry'}: return 32
    if template in {'derivative_rational','mixed_derivative','jacobian_entry','hessian_entry'}: return 32
    return 96


def sized_construction(template,seed,stratum):
    if type(stratum) is not int or not 0<=stratum<3: raise ValueError('invalid size stratum')
    lower,upper=STRATA[stratum]
    target=math.exp(random.Random(seed ^ 0x53495A45).uniform(math.log(lower),math.log(upper)))
    observations={}
    def sample(width):
        if width not in observations:
            try:
                value=construct(template,seed,width)
                observations[width]=(value,leaf_count(value.value,LIMITS))
            except (ResourceLimit,kernel.ws.errors.ExpansionBudgetExceeded):
                # A sizing candidate exceeds this catalogue's resource bounds.
                # This is not cached as mathematical impossibility. Wall-time
                # failures propagate unchanged and remain unresolved.
                observations[width]=(None,float('inf'))
        return observations[width]
    left=1; right=1
    while sample(right)[1]<target and right<maximum_width(template):
        left=right+1; right=min(maximum_width(template),right*2)
    if sample(right)[1]<lower: raise ValueError('size stratum unreachable within construction bounds')
    while left<right:
        middle=(left+right)//2
        if sample(middle)[1]<target: left=middle+1
        else: right=middle
    construction,cost=sample(right)
    if cost>upper and right>1: construction,cost=sample(right-1); right-=1
    if not lower<=cost<=upper: raise ValueError('construction skips requested size stratum')
    size={'width':right,'leaf_count':cost,'stratum':stratum,'construction':VERSION,'target_leaves':target,
          'provenance':construction.provenance}
    if construction.reference is not None: size['reference_cbor']=kernel.encode(construction.reference)
    return construction.value,size


def audit_registry(*,samples=3,master_seed=20261023,seconds=300):
    """Review every category/template/stratum without selecting by solver scores."""
    import hashlib
    from pathlib import Path
    import time
    from ..serialization import digest_json
    from .benchmark_corpus_v2 import _construct
    if type(samples) is not int or not 1<=samples<=100:
        raise ValueError('samples must be from 1 to 100')
    if not math.isfinite(seconds) or not 0<seconds<=3600:
        raise ValueError('audit job limit must be positive and at most one hour')
    started=time.monotonic(); owners={}; violations=[]; unresolved=[]; rows=[]
    for name,info in REGISTRY.items():
        for index in range(samples):
            for stratum in range(3):
                if time.monotonic()-started>=seconds:
                    unresolved.append({'template':name,'index':index,'stratum':stratum,'reason':'job_time_limit'})
                    continue
                seed=int(digest_json({'schema':VERSION,'template':name,'index':index,'stratum':stratum,'master_seed':master_seed})[:16],16)
                result=_construct({'version':VERSION,'template':name,'seed':seed,'stratum':stratum,'split':info['split'],'index':index})
                if 'row' not in result:
                    (violations if result.get('quarantine') else unresolved).append({'template':name,'stratum':stratum,'index':index,'reason':result['error']})
                    continue
                row=result['row']; key=row['family_id']
                owner=owners.setdefault(key,(name,info['split']))
                if owner[1]!=info['split']:
                    violations.append({'kind':'cross_partition_equivalence','templates':[owner[0],name],'fingerprint':key})
                rows.append({'template':name,'index':index,'stratum':stratum,'leaf_count':row['size']['leaf_count'],
                             'width':row['size']['width'],'operation':row['size']['provenance']['operation'],
                             'reference_checked':row['reference_check'] is not None,'fingerprint':key})
    return {'schema':'coverage-registry-audit/2','registry':registry_manifest(),'samples_per_template_stratum':samples,
            'checked':len(rows),'violations':violations,'unresolved':unresolved,'passed':not violations and not unresolved,
            'scope':'seeded construction/size/category review, reference equality plus independent Fraction checks where defined, exhaustive symbol-renaming separation',
            'elapsed_seconds':time.monotonic()-started,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'kernel':kernel.provenance(),'rows':rows,'phase_B_gate_met':False}
