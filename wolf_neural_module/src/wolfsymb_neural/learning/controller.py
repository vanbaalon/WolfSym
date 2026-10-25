"""Small F32 controller, NumPy specification and bounded safe checkpoints.

Benefit and execution-cost heads remain separate. Search applies actual remaining
budget only to scheduling. Semantic auxiliary vectors never certify equivalence.
"""
from dataclasses import replace
import json
from pathlib import Path
import time
import numpy as np
from ..contracts import Budget,Goal,ACTION_V2,ACTION_V3
from ..serialization import digest_json,load_json
from .. import kernel
from .arithmetic import DIM,NODE_DIM,VERSION as FEATURES,contract
from .checkpoint import atomic,write_tensors,read_tensors,sha

VERSION='arithmetic-controller/2'
CONDITIONAL_VERSION='arithmetic-controller/3'
V3_VERSION='arithmetic-controller/4'
QUANTIZATION=.001


def initialize(seed=0,width=32,conditional=False,catalogue='v2'):
    _,dimension=contract(catalogue)
    if type(width) is not int or width not in (0,32,64):raise ValueError('controller width must be 0, 32 or 64')
    if type(conditional) is not bool:raise ValueError('conditional must be boolean')
    rng=np.random.default_rng(seed);h=width or 3
    p={'input.w':rng.normal(0,.025,(dimension,h)).astype(np.float32),'input.b':np.zeros(h,np.float32),
       'semantic.w':rng.normal(0,.025,(h,16)).astype(np.float32)}
    if width:p.update({'output.w':rng.normal(0,.025,(width,3)).astype(np.float32),'output.b':np.array([0,-10,0],np.float32)})
    else:p['input.b'][1]=-10
    if conditional:
        # Explicit state/target × typed-action interactions. A concatenated
        # linear scorer otherwise has expression-independent operation ordering
        # whenever source and target are shared by its candidates.
        for name,size in (('op',11 if catalogue=='v3' else 10),('inner',6),('coeff',3)):
            p['policy.'+name]=np.zeros((393,size),np.float32)
    return p


def forward(p,x,*,xp=np):
    hidden=x@p['input.w']+p['input.b']
    if xp is np and not np.isfinite(hidden).all():raise ValueError('non-finite controller hidden scores')
    out=xp.tanh(hidden)@p['output.w']+p['output.b'] if 'output.w' in p else hidden
    if 'policy.op' in p:
        context=xp.concatenate((x[...,:384],x[...,403:412]),axis=-1)
        op=x[...,384:394] if x.shape[-1]==DIM else xp.concatenate((x[...,384:394],x[...,412:413]),axis=-1)
        score=sum(xp.sum((context@p['policy.'+name])*typed,axis=-1)
            for name,typed in (('op',op),('inner',x[...,394:400]),('coeff',x[...,400:403])))
        out=xp.concatenate((out[...,:1]+score[...,None],out[...,1:]),axis=-1)
    return out


def loss(p,b,*,xp=np,mode='pairwise',objective='terminal',semantic_weight=.05,predictions=None,components='full',witness_floor_weight=0):
    if mode not in ('pairwise','soft_ce','near_best','imitation') or objective not in ('terminal','ns2','b2_advantage') or components not in ('full','policy_only'):raise ValueError('invalid controller objective')
    out=forward(p,b['x'],xp=xp) if predictions is None else predictions;mask=b['mask'];count=xp.maximum(xp.sum(mask),1)
    floor=0
    if witness_floor_weight:
        from .witness_floors import loss as floor_loss
        floor=witness_floor_weight*floor_loss(out[:,:,0],b,xp=xp,objective=objective)
    target=b['ns2_benefit'] if objective=='ns2' else b['benefit']
    regression_mask=mask
    if objective=='b2_advantage':
        target=target-b['reference_gain'][:,None]
        regression_mask=mask*b['reference_known'][:,None]
    # Feasible endpoint improvements are best-known observations, not optima.
    benefit=xp.sum((out[:,:,0]-target)**2*regression_mask)/xp.maximum(xp.sum(regression_mask),1)
    logits=xp.where(mask>0,out[:,:,0]/.05,-1e9)
    prob=xp.exp(logits-xp.max(logits,axis=-1,keepdims=True))*mask
    prob=prob/xp.maximum(xp.sum(prob,axis=-1,keepdims=True),1)
    q=xp.where(mask>0,target/.05,-1e9);weights=xp.exp(q-xp.max(q,axis=-1,keepdims=True))*mask
    weights=weights/xp.maximum(xp.sum(weights,axis=-1,keepdims=True),1)
    entropy=-xp.sum(weights*xp.log(xp.maximum(weights,1e-20)),axis=-1)
    gap=xp.log(xp.maximum(xp.sum(mask,axis=-1),1))-entropy
    informative=xp.minimum(1.,xp.maximum(gap,0)/.05)*(xp.sum(mask,axis=-1)>1)
    if mode=='imitation':
        # A demonstrated inverse path supplies a policy observation, not proof
        # that the other actions are mathematically bad. Their value masks stay
        # zero. Keep policy eligibility separate from observed continuation cost.
        candidates=b['policy_candidates'];demonstration=b['demonstration']*candidates
        imitation_logits=xp.where(candidates>0,out[:,:,0]/.05,-1e9)
        imitation_prob=xp.exp(imitation_logits-xp.max(imitation_logits,axis=-1,keepdims=True))*candidates
        imitation_prob/=xp.maximum(xp.sum(imitation_prob,axis=-1,keepdims=True),1e-20)
        demonstration/=xp.maximum(xp.sum(demonstration,axis=-1,keepdims=True),1e-20)
        active=(xp.sum(demonstration,axis=-1)>0).astype(xp.float32)
        policy=xp.sum(-xp.sum(demonstration*xp.log(xp.maximum(imitation_prob,1e-20)),axis=-1)*active)/xp.maximum(xp.sum(active),1)
    elif mode=='near_best':
        best=xp.max(xp.where(mask>0,target,-1e9),axis=-1,keepdims=True)
        acceptable=mask*(target>=best-.001)
        acceptable=acceptable/xp.maximum(xp.sum(acceptable,axis=-1,keepdims=True),1)
        active=(xp.sum(mask,axis=-1)>1).astype(xp.float32)
        policy=xp.sum(-xp.sum(acceptable*xp.log(xp.maximum(prob,1e-20)),axis=-1)*active)/xp.maximum(xp.sum(active),1)
    elif mode=='soft_ce':
        policy=xp.sum(-xp.sum(weights*xp.log(xp.maximum(prob,1e-20)),axis=-1)*informative)/xp.maximum(xp.sum(informative),1)
    else:
        delta=target[:,:,None]-target[:,None,:]
        valid=mask[:,:,None]*mask[:,None,:]*(delta>.001)
        margin=out[:,:,0,None]-out[:,None,:,0]
        # Stable softplus; each sibling receives the same configured search budget.
        errors=xp.maximum(-margin,0)+xp.log(1+xp.exp(-xp.abs(margin)))
        weight=valid*xp.minimum(delta,1)*informative[:,None,None]
        policy=xp.sum(errors*weight)/xp.maximum(xp.sum(weight),1)
    if components=='policy_only':return policy+floor
    residual=out[:,:,1]-b['log_seconds'];residual=xp.where(b['censored']>0,xp.minimum(residual,0),residual)
    cost=xp.sum(residual*residual*b['cost_mask'])/xp.maximum(xp.sum(b['cost_mask']),1)
    stop_target=(target<=0).astype(xp.float32);z=out[:,:,2]
    stop=xp.sum((xp.maximum(z,0)-z*stop_target+xp.log(1+xp.exp(-xp.abs(z))))*regression_mask)/xp.maximum(xp.sum(regression_mask),1)
    if semantic_weight==0:
        return benefit+policy+.01*cost+.1*stop+floor
    # Share the root projection with the policy, while its unregularized
    # target/subset form inputs remain available to distinguish equivalent forms.
    semantic=lambda x:xp.tanh(x@p['input.w'][:NODE_DIM]+p['input.b'])@p['semantic.w']
    left=semantic(b['semantic_left']);right=semantic(b['semantic_right'])
    distance=xp.mean((left-right)**2,axis=-1)
    semantic=xp.sum(xp.where(b['semantic_equal']>0,distance,xp.maximum(1-xp.sqrt(distance+1e-6),0)**2)*b['semantic_mask'])/xp.maximum(xp.sum(b['semantic_mask']),1)
    return benefit+policy+.01*cost+.1*stop+semantic_weight*semantic+floor


def save(directory,p,*,width=32,training=None,optimizer=None):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    conditional='policy.op' in p
    catalogue='v3' if p['input.w'].shape[0]==413 else 'v2'
    features,dimension=contract(catalogue)
    expected={k:v.shape for k,v in initialize(width=width,conditional=conditional,catalogue=catalogue).items()}
    if set(expected)!=set(p) or any(p[k].shape!=v for k,v in expected.items()):raise ValueError('controller parameter shapes differ')
    def tensors(name,values):
        pending=directory/(name+'.pending');write_tensors(pending,values);checksum=sha(pending)
        destination=directory/(checksum+'.safetensors');pending.replace(destination);return {'file':destination.name,'sha256':checksum}
    manifest={'schema':V3_VERSION if catalogue=='v3' else CONDITIONAL_VERSION if conditional else VERSION,'conditional':conditional,'features':features,'width':width,'dimension':dimension,'action_version':ACTION_V3 if catalogue=='v3' else ACTION_V2,
              'trained_catalogue':catalogue,'goal':'leaf_count','quantization':QUANTIZATION,
              'weights':tensors('weights',p),'training':training or {},'usage':'engineering_only','production_promoted':False}
    if optimizer is not None:manifest['optimizer']=tensors('optimizer',optimizer)
    manifest['id']=digest_json(manifest);atomic(directory/'checkpoint.json',(json.dumps(manifest,indent=2)+'\n').encode());return manifest


def load(directory):
    directory=Path(directory);m=load_json(directory/'checkpoint.json');body=dict(m);ident=body.pop('id')
    catalogue=m.get('trained_catalogue');features,dimension=contract(catalogue)
    if (digest_json(body)!=ident or m['schema'] not in ((V3_VERSION,) if catalogue=='v3' else (VERSION,CONDITIONAL_VERSION)) or m['features']!=features or m['dimension']!=dimension
        or m['action_version']!=(ACTION_V3 if catalogue=='v3' else ACTION_V2) or m['quantization']!=QUANTIZATION or m['goal']!='leaf_count'):
        raise ValueError('incompatible controller checkpoint')
    artifact=m['weights'];path=directory/artifact['file']
    if artifact['file']!=artifact['sha256']+'.safetensors' or path.is_symlink() or not path.resolve().is_relative_to(directory.resolve()) or sha(path)!=artifact['sha256']:
        raise ValueError('controller checksum/path mismatch')
    p=read_tensors(path,{k:v.shape for k,v in initialize(width=m['width'],conditional=m.get('conditional',m['schema']==CONDITIONAL_VERSION),catalogue=catalogue).items()});return p,m


class ControllerPolicy:
    def __init__(self,directory,*,amortized=True):
        if type(amortized) is not bool:raise ValueError('amortized must be boolean')
        self.amortized=amortized;self._native=None
        self.parameters,self.manifest=load(directory)
        if self.manifest.get('training',{}).get('configuration',{}).get('diagnostic'):
            raise ValueError('diagnostic fitting checkpoint cannot guide search')
        for v in self.parameters.values():v.flags.writeable=False

    def install(self,session):
        caps=kernel.ws._core.neural.capabilities()
        if self.manifest['features'] not in caps.get('controller_feature_versions',(caps.get('controller_features'),)):raise ValueError('native controller feature version differs')
        p=self.parameters
        session.controller_schedule(self.amortized)
        if self._native is None:
            args=[self.manifest['width'],p['input.w'].ravel().tolist(),p['input.b'].tolist(),p['output.w'].ravel().tolist() if 'output.w' in p else [],p['output.b'].tolist() if 'output.b' in p else []]
            if 'controller_versions' in caps:args.extend([self.manifest['dimension'],*[p.get('policy.'+name,np.array([],np.float32)).ravel().tolist() for name in ('op','inner','coeff')]])
            elif 'policy.op' in p:raise ValueError('native conditional controller unavailable')
            self._native=kernel.ws._core.neural.Controller(*args)
        session.use_controller(self._native)


def search(expr,*,model,goal=None,budget=None,_started=None,backend="auto",handoff=None,attempt_limit=None):
    from ..search.native import search as native_search,available
    from .search import NeuralResult
    started=time.monotonic() if _started is None else _started;goal,budget=goal or Goal(),budget or Budget()
    from .handoff import normalize,install
    handoff=normalize(handoff)
    from .attempts import normalize as normalize_attempts
    attempt_limit=normalize_attempts(attempt_limit)
    native_ready=available(budget.catalogue) and hasattr(kernel.ws._core.neural,'Controller') and kernel.ws._core.neural.capabilities().get('controller_features')==FEATURES
    if handoff is not None and (not native_ready or backend=='python' or budget.catalogue!='v3' or goal!=Goal()):
        raise ValueError('handoff requires native v3 LeafCount search')
    if attempt_limit is not None and (not native_ready or backend=='python'):raise ValueError('attempt limits require native search')
    if backend=='python' or backend=='auto' and not native_ready:return search_python(expr,model=model,goal=goal,budget=budget,_started=started)
    if not native_ready:
        raise ValueError('arithmetic controller requires arithmetic-relations/4 native features (runtime 0.2.2+)')
    session=kernel.ws._core.neural.Session();policy=None;reason=None
    if budget.catalogue=='v3':session.search_profile('audit-lazy')
    try:
        policy=model if isinstance(model,ControllerPolicy) else ControllerPolicy(model)
        if budget.catalogue!=policy.manifest['trained_catalogue'] or goal!=Goal():raise ValueError('controller goal/catalogue differs')
        policy.install(session)
    except (ValueError,OSError,KeyError,TypeError,OverflowError) as e:reason=f'incompatible_controller: {type(e).__name__}: {e}'
    if reason:session.search_profile('audit-lazy' if attempt_limit is not None and 'retry' in attempt_limit else 'legacy')
    elif handoff is not None:
        install(session,handoff);session.baseline_reserve(4)
    loading=time.monotonic()-started
    result=native_search(expr,goal=goal,budget=replace(budget,seconds=max(0.,budget.seconds-loading)),
                         strategy='neural' if reason is None else 'b2',session=session,attempt_limit=attempt_limit)
    if handoff is not None and reason:result.stats.handoff_status='model_unavailable'
    elapsed=time.monotonic()-started;result.stats.elapsed_seconds=elapsed;result.stats.budget_overrun_seconds=max(0.,elapsed-budget.seconds)
    reason=reason or next((f["reason"] for f in result.stats.failures if f.get("stage")=="controller_fallback"),None)
    result=replace(result,budget=budget,strategy='neural',search_complete=False,optimality='not_claimed')
    return NeuralResult(result,policy.manifest['id'] if policy else None,reason,loading)


def search_python(expr,*,model,goal=None,budget=None,_started=None):
    """Reference controller on the existing Python B2, used for differential tests."""
    from ..search.baselines import search as baseline
    from .search import NeuralResult
    from .arithmetic import Encoder
    from ..errors import ResourceLimit
    started=time.monotonic() if _started is None else _started;goal,budget=goal or Goal(),budget or Budget()
    policy=None;reason=None;encoder=Encoder();network=[0.];pending_scores={};calls=[0];last_call=[.00025]
    try:
        policy=model if isinstance(model,ControllerPolicy) else ControllerPolicy(model)
        if budget.catalogue!=policy.manifest['trained_catalogue'] or goal!=Goal():raise ValueError('controller goal/catalogue differs')
    except (ValueError,OSError,KeyError,TypeError) as e:reason=str(e)
    loading=time.monotonic()-started
    def rank(current,actions,conditions,deadline):
        nonlocal reason
        if reason or len(actions)<2:return actions
        if policy.amortized:
            elapsed=time.monotonic()-started;remaining=budget.seconds-elapsed
            if budget.catalogue=='v3':
                estimate=last_call[0] if calls[0] else max(last_call[0],.000004*kernel.node_stats(current)[0]+.000002*len(actions))
                if remaining<=5*estimate or not (calls[0]==0 and estimate<=.2*remaining or network[0]+estimate<=.2*elapsed):return actions
            elif elapsed<.005 or network[0]+.00025>.05*elapsed:return actions
        calls[0]+=1
        tick=time.monotonic()
        try:
            deadline();x=encoder.prepare(current,budget=budget).actions(actions,goal=goal,budget=budget,conditions=conditions)
            out=forward(policy.parameters,x)
            if not np.isfinite(out).all():raise ValueError('non-finite scores')
            if out[:,0].max()<=0:return actions
            remaining=max(1e-6,budget.seconds-(time.monotonic()-started))
            if budget.catalogue=='v3':
                for action,prediction in zip(actions,out):pending_scores[action.id]=(prediction.copy(),remaining)
                while len(pending_scores)>16384:pending_scores.pop(next(iter(pending_scores)))
            scores=np.rint((out[:,0]-(.1 if budget.catalogue=='v3' else .01)*np.exp2(np.clip(out[:,1],-30,30))/remaining)/QUANTIZATION)
            return tuple(actions[i] for i in sorted(range(len(actions)),key=lambda i:(-scores[i],actions[i].id)))
        except (ValueError,ResourceLimit,OverflowError,FloatingPointError) as e:reason=str(e);return actions
        finally:
            last_call[0]=max(.00005,time.monotonic()-tick);network[0]+=time.monotonic()-tick
    def pending_priority(current,action,depth,conditions,deadline):
        scale=kernel.ws.leaf_count(current)/max(1,kernel.ws.leaf_count(expr))
        value=scale+.01*(depth+1)
        if not reason and action.id in pending_scores:
            prediction,remaining=pending_scores[action.id]
            value=scale*(1-float(np.clip(prediction[0],0,1)))+.01*(depth+1)+.1*float(np.exp2(np.clip(prediction[1],-30,30)))/remaining
        return round(value*1000000)
    result=baseline(expr,goal=goal,budget=replace(budget,seconds=max(0.,budget.seconds-loading)),strategy='b2',_rank_actions=rank,
        _search_profile='audit-lazy' if budget.catalogue=='v3' and not reason else 'legacy',
        _pending_priority=pending_priority if budget.catalogue=='v3' and not reason else None)
    result.stats.network_seconds=network[0];result.stats.elapsed_seconds=time.monotonic()-started
    result.stats.budget_overrun_seconds=max(0.,result.stats.elapsed_seconds-budget.seconds)
    return NeuralResult(replace(result,budget=budget,strategy='neural',search_complete=False,optimality='not_claimed'),
                        policy.manifest['id'] if policy else None,reason,loading)
