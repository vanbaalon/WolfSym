"""Held, scoped compatibility for bounded Stage-9 calculation contracts."""
from . import api
from .constraints import reduce_real, find_instance
from .numerics.optimize import find_minimum, multistart_minimum
from .errors import UnsupportedDomainError, NumericalPrecisionError


def _scope(it,env,variables):
    from .script import Scope
    return Scope(env,{str(v):v for v in variables})


def _vars(tree):
    nodes=tree['args'] if tree.get('head')=='list' else [tree]
    if not nodes or any(t.get('atom')!='sym' for t in nodes): raise ValueError('symbolic variables required')
    return [api.symbol(t['value']) for t in nodes]


def _predicate(it,tree,env):
    from .assumptions import condition_from_tree
    if tree.get('head')=='list':return api.and_(*[_predicate(it,a,env) for a in tree['args']])
    # Surface parsing is left-associative for chained comparisons. Split each
    # adjacent comparison before constructing numeric predicate expressions.
    comparisons={'<','<=','>','>=','=','==','!='}
    def normalize(t):
        h=t.get('head');a=t.get('args',[])
        if h in comparisons and a and a[0].get('head') in comparisons:
            left=a[0]
            return {'head':'and','args':[normalize(left),normalize({'head':h,'args':[left['args'][-1],a[1]]})]}
        return {**t,'args':[normalize(x) for x in a]} if a else t
    return condition_from_tree(normalize(tree),lambda n:it.value_of(n,env))


def held_reduce(it,args,env,attrs):
    variables=_vars(args[1])
    if len(variables)!=1: raise UnsupportedDomainError('reduceReal supports one real variable')
    local=_scope(it,env,variables)
    return reduce_real(_predicate(it,args[0],local),variables[0]).condition


def _integer_bounds(condition,variables):
    bounds={v:[None,None] for v in variables}
    def visit(e):
        if e.kind!='call':return
        if e.name=='and':
            for a in e.args:visit(a)
        elif e.name in ('le','lt','eq'):
            a,b=e.args
            for v,value,side in [(a,b,1),(b,a,0)]:
                if v not in bounds:continue
                try:
                    number=value.to_python()
                    if isinstance(number,bool) or int(number)!=number:continue
                    number=int(number)
                except (ValueError,TypeError):continue
                if e.name=='lt':number+=-1 if side else 1
                old=bounds[v][side]
                bounds[v][side]=number if old is None else (min if side else max)(old,number)
                if e.name=='eq':bounds[v][1-side]=number
    visit(condition)
    if any(None in b for b in bounds.values()):raise UnsupportedDomainError('integer FindInstance requires explicit conjunctive finite integer bounds for every variable')
    if any(lo>hi for lo,hi in bounds.values()):return None
    return list(bounds.values())


def held_instance(it,args,env,attrs):
    from .script import Rule
    variables=_vars(args[1]);local=_scope(it,env,variables)
    predicate=_predicate(it,args[0],local)
    domain=it.eval(args[2],local) if len(args)>2 else 'reals'
    count=int(str(it.eval(args[3],local))) if len(args)>3 else 1
    bounds=_integer_bounds(predicate,variables) if domain=='integers' else None
    if domain=='integers' and bounds is None:return []
    result=find_instance(predicate,variables,domain=domain,bounds=bounds,count=count)
    if result.status not in ('found','exhausted'):raise UnsupportedDomainError('FindInstance stopped at '+result.status+'; no nonexistence claim')
    return [[Rule((v,x)) for v,x in row.items()] for row in result.witnesses]


def held_minimum(it,args,env,attrs):
    variables=[];specs=[];opts=[]
    for a in args[1:]:
        if a.get('head')=='list' and not opts:
            if len(a['args']) not in (2,4):raise UnsupportedDomainError('FindMinimum variable specification needs {x,start} or {x,start,lower,upper}')
            variables.extend(_vars(a['args'][0]));specs.append(a['args'])
        else:opts.append(a)
    if not variables:raise ValueError('FindMinimum needs starting points')
    local=_scope(it,env,variables)
    body=args[0];constraints=()
    if body.get('head')=='list':
        if len(body['args'])!=2:raise ValueError('expected {objective,constraints}')
        body,ct=body['args'];constraints=[_predicate(it,ct,local)]
    from .assumptions import _SOURCE_DOMAIN
    if _SOURCE_DOMAIN.get():raise UnsupportedDomainError('FindMinimum source exclusions require an explicit closed feasible-domain reformulation')
    objective=it.eval(body,local);initial=[it.eval(a[1],env) for a in specs]
    bounds=[tuple(it.eval(t,env) for t in a[2:]) if len(a)==4 else (None,None) for a in specs]
    options={};names={'WorkingPrecision':'digits','AccuracyGoal':'tol','MaxIterations':'max_iterations'}
    for a in opts:
        rule=it.eval(a,env);name=str(rule[0]);value=int(str(rule[1]))
        if name not in names or names[name] in options:raise UnsupportedDomainError('unsupported or duplicate FindMinimum option')
        if name=='AccuracyGoal':
            if not 1<=value<=200:raise ValueError('AccuracyGoal must be 1..200')
            value='1e-'+str(value)
        options[names[name]]=value
    r=find_minimum(objective,variables,initial,constraints=constraints,bounds=bounds,**options)
    if not r.converged or r.stability.classification!='strict_local_minimum':
        raise NumericalPrecisionError('FindMinimum: '+r.reason+'; '+r.stability.classification+'; use the Python report to inspect unresolved candidates')
    from .script import Rule
    return [r.value,[Rule((v,x)) for v,x in r.rules.items()]]


def script_multistart(objective,variables,bounds,starts,seed):
    return multistart_minimum(objective,variables,bounds=bounds,starts=int(str(starts)),seed=int(str(seed)))


SPECIAL_FUNCTIONS={'reduceReal':held_reduce,'findInstance':held_instance,'findMinimum':held_minimum}
SCRIPT_FUNCTIONS={'multistartMinimum':script_multistart}
