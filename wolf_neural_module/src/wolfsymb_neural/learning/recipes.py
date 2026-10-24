"""Registered short recipes; every internal move is an ordinary checked action.

Offline portfolio oracles are data/headroom tools, never deployable speed claims.
The learned and deterministic controllers execute the same recipe registry.
"""
from dataclasses import replace
import json
from pathlib import Path
import time
import numpy as np
from .. import kernel
from ..actions import domain_digest
from ..check import verify,domain_conditions
from ..contracts import Action,ActionArguments,ACTION_V2,Budget,Goal,Step,Statistics,SimplifyResult,Check
from ..errors import ResourceLimit,VerificationError
from ..garden.checking import EndpointChecker
from ..search.native import native_limits
from ..serialization import digest_json,load_json
from .arithmetic import Encoder,VERSION as FEATURES
from .checkpoint import atomic,write_tensors,read_tensors,sha

VERSION='checked-recipes/2'
REGISTRY={
    'cancel':(('cancel','',''),),
    'factor':(('factor','',''),),
    'quotient':(('together','',''),('num','factor',''),('den','factor','')),
    'expand_cancel':(('expand','',''),('cancel','',''),('factor','','')),
    'content_factor':(('factor_content','',''),('factor','','')),
    'merge_factor':(('merge_terms','together',''),('num','factor','')),
    'collect_factor':(('collect','','factor'),('factor','','')),
    'apart_cancel':(('apart','',''),('cancel','','')),
    'together_factor':(('together','',''),('factor','','')),
    'numerator_cancel':(('num','expand',''),('cancel','','')),
    'denominator_cancel':(('den','factor',''),('cancel','','')),
    'collect_together':(('collect','','together'),('cancel','','')),
}
NAMES=tuple(REGISTRY)
DIM=len(NAMES)*97


def features(expr,names=NAMES):
    root=Encoder().prepare(expr).local[expr].vector
    rows=np.zeros((len(names),DIM),np.float32)
    for i,name in enumerate(names):
        offset=97*NAMES.index(name);rows[i,offset:offset+96]=root;rows[i,offset+96]=1
    return rows


def _action(expr,spec,budget,conditions,session,designated=None):
    operation,inner,coeff=spec;subset=();variable='';symbol=None
    if operation=='merge_terms':
        raw,_=session.enumerate(expr,native_limits(budget))
        a=next((a for a in raw if a['operation']=='merge_terms'),None)
        if a is None:return None,None
        from ..search.native import from_raw_action
        return from_raw_action(a,budget,conditions),a
    if operation in ('collect','apart'):
        candidates=kernel.symbols(expr)
        if not candidates:return None,None
        symbol=designated if designated is not None else candidates[0]
        if symbol not in candidates:return None,None
        variable=kernel.digest(symbol)
    action=Action(kernel.digest(expr),kernel.digest(expr),operation,ACTION_V2,
                  ActionArguments(subset,variable,inner,coeff),domain_digest(expr,conditions,budget))
    return action,{'target':expr,'operation':operation,'subset':list(subset),'variable':symbol,'inner_op':inner,'coeff_op':coeff}


def search(expr,*,budget=None,names=None,selector=None):
    budget=budget or Budget(catalogue='v2')
    if budget.catalogue!='v2':raise ValueError('recipes require v2 catalogue')
    started=time.monotonic();session=kernel.ws._core.neural.Session();conditions=kernel.conditions(expr,budget)
    source_cbor,source_digest=kernel.encode(expr),kernel.digest(expr);before=kernel.ws.leaf_count(expr)
    stats=Statistics();best=expr;best_trace=();best_cost=before;reason='portfolio_complete';attempted=[]
    best_check=Check(True,'true','exact','identity',0);best_conditions=conditions
    if names is None:names=NAMES
    if selector is not None:
        tick=time.monotonic();names=selector.rank(expr,names,max(1e-6,budget.seconds-(time.monotonic()-started)))
        stats.network_seconds+=time.monotonic()-tick
    checker=EndpointChecker(expr,budget)
    def deadline():
        if time.monotonic()-started>=budget.seconds:raise ResourceLimit('wall_time')
    try:
        if any(name not in REGISTRY for name in names):raise ValueError('unregistered recipe')
        expanded=[(name,v) for name in names for v in (kernel.symbols(expr) if REGISTRY[name][0][0] in ('collect','apart') else (None,))]
        for name,designated in expanded:
            state=expr;trace=[]
            for spec in REGISTRY[name]:
                deadline()
                if len(trace)>=budget.max_depth:stats.pruning=True;break
                if stats.actions_attempted>=budget.max_actions:raise ResourceLimit('max_actions')
                action,raw=_action(state,spec,budget,conditions,session,designated)
                if action is None:break
                deadline();stats.actions_attempted+=1;tick=time.monotonic()
                try:
                    with kernel.ws.time_limit(max(1e-9,budget.seconds-(time.monotonic()-started))):
                        child=session.apply(state,raw['target'],raw['operation'],native_limits(budget),raw['subset'],raw['variable'],raw['inner_op'],raw['coeff_op'])
                except kernel.operation_error_types():stats.operation_failures+=1;break
                finally:stats.apply_call_seconds+=time.monotonic()-tick
                deadline();check_started=time.monotonic();checker.check(child);stats.checker_seconds+=time.monotonic()-check_started;deadline()
                trace.append(Step(action,kernel.digest(child)));state=child;cost=kernel.ws.leaf_count(state);stats.states_checked+=1
                if cost<best_cost:
                    tick=time.monotonic()
                    with kernel.ws.time_limit(max(1e-9,budget.seconds-(time.monotonic()-started))):
                        checked=verify(expr,state,budget=budget,deadline=deadline)
                    stats.checker_seconds+=time.monotonic()-tick
                    if not checked.accepted:raise VerificationError('recipe endpoint verification failed')
                    best_check=checked;best_conditions=domain_conditions(expr,state,budget)
                    deadline()
                    best,best_cost,best_trace=state,cost,tuple(trace)
                    stats.improvements.append({'seconds':time.monotonic()-started,'cost':cost,'digest':kernel.digest(state)})
            attempted.append({'recipe':name,'variable':kernel.digest(designated) if designated is not None else None,'executed_depth':len(trace)})
    except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded) as error:
        reason='budget_exhausted';stats.budget_limit='wall_time' if isinstance(error,kernel.ws.errors.TimeBudgetExceeded) else str(error)
    stats.elapsed_seconds=time.monotonic()-started;stats.budget_overrun_seconds=max(0.,stats.elapsed_seconds-budget.seconds)
    stats.kernel_seconds=stats.apply_call_seconds;stats.orchestration_seconds=max(0.,stats.elapsed_seconds-stats.kernel_seconds-stats.checker_seconds-stats.network_seconds)
    stats.max_depth_reached=len(best_trace);stats.failures.append({'recipe_attempts':attempted})
    return SimplifyResult(best,best_trace,before,best_cost,best_check,
        tuple(best_conditions),stats,reason,Goal(),'recipe_learned' if selector else 'recipe_deterministic',False,source_cbor,source_digest,budget,True,'not_claimed',kernel.encode(best))


def oracle(expr,*,budget=None):
    budget=budget or Budget(seconds=1,catalogue='v2');records=[]
    for name in NAMES:
        # Each recipe has its own *offline* teaching allowance, recorded explicitly.
        result=search(expr,budget=budget,names=(name,))
        records.append({'recipe':name,'benefit':1-result.complexity_after/max(1,result.complexity_before),
            'seconds':result.stats.elapsed_seconds,'censored':result.stats.budget_limit=='wall_time',
            'actions':result.stats.actions_attempted,'trace':result.to_dict()})
    return {'version':VERSION,'expression_digest':kernel.digest(expr),'offline_oracle':True,'per_recipe_budget':budget.__dict__,
            'total_seconds':sum(r['seconds'] for r in records),'recipes':records,'best_benefit':max(r['benefit'] for r in records)}


class Selector:
    def __init__(self,weights,manifest=None):
        if weights.shape!=(DIM,2) or not np.isfinite(weights).all():raise ValueError('invalid recipe selector')
        self.weights,self.manifest=weights,manifest

    def rank(self,expr,names,remaining):
        scores=features(expr,names)@self.weights
        if not np.isfinite(scores).all():return tuple(names)
        benefit=scores[:,0]-.01*np.exp2(np.clip(scores[:,1],-30,30))/max(remaining,1e-6)
        return tuple(names[i] for i in sorted(range(len(names)),key=lambda i:(-round(float(benefit[i])/.001),names[i])))

    def save(self,directory,training):
        directory=Path(directory);directory.mkdir(parents=True,exist_ok=True);path=directory/'pending';write_tensors(path,{'weights':self.weights})
        checksum=sha(path);path.replace(directory/(checksum+'.safetensors'))
        m={'schema':'recipe-selector/2','executor':VERSION,'features':FEATURES,'registry':digest_json(REGISTRY),'weights':checksum+'.safetensors','sha256':checksum,'training':training,'production_promoted':False}
        m['id']=digest_json(m);atomic(directory/'checkpoint.json',(json.dumps(m,indent=2)+'\n').encode());return m

    @classmethod
    def load(cls,directory):
        directory=Path(directory);m=load_json(directory/'checkpoint.json');body=dict(m);ident=body.pop('id');path=directory/m['weights']
        if digest_json(body)!=ident or m['schema']!='recipe-selector/2' or m.get('executor')!=VERSION or m.get('features')!=FEATURES or m['registry']!=digest_json(REGISTRY) or m['weights']!=m['sha256']+'.safetensors' or path.is_symlink() or sha(path)!=m['sha256']:raise ValueError('recipe checkpoint mismatch')
        return cls(read_tensors(path,{'weights':(DIM,2)})['weights'],m)


def fit(observations,*,regularization=.1):
    # Training observations only; the oracle's total compute is never inference time.
    if not observations or any(r['split']!='train' for r in observations):raise ValueError('train-only recipe observations required')
    x=[];y=[]
    for row in observations:
        expr=kernel.decode(row['expression_cbor']);f=features(expr)
        for i,r in enumerate(row['oracle']['recipes']):
            if r['recipe']!=NAMES[i]:raise ValueError('recipe correspondence changed')
            if r['censored']:continue
            x.append(f[i]);y.append([r['benefit'],np.log2(max(r['seconds'],1e-6))])
    if not x:raise ValueError('no uncensored recipe observations')
    x,y=np.asarray(x,np.float64),np.asarray(y,np.float64);weights=np.zeros((DIM,2),np.float32)
    # Independent affine maps create expression/recipe interactions. A plain
    # root-vector plus one-hot linear model would rank recipes identically on
    # every expression, since its common root contribution cancels.
    for i in range(len(NAMES)):
        block=slice(i*97,(i+1)*97);active=x[:,i*97+96]>0
        if not active.any():continue
        local=x[active,block]
        weights[block]=np.linalg.solve(local.T@local+regularization*np.eye(97),local.T@y[active]).astype(np.float32)
    return Selector(weights)
