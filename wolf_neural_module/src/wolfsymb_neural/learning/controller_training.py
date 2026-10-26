"""Bounded AdamW controller training, exact resume and native parity receipts."""
from pathlib import Path
import time
import numpy as np
from ..serialization import digest_json
from . import controller as M
from .controller_data import load as load_data
from .checkpoint import atomic,sha,read_tensors
from . import controller_metrics as CM


def metrics(p,b,objective="terminal"):
    """Historical terminal diagnostics. New training uses CM's versioned fields."""
    out=M.forward(p,b['x']);mask=b['mask']>0;mse_mask=mask*(b['reference_known'][:,None] if objective=='b2_advantage' else 1);n=mask.sum(axis=-1);active=n>0
    selected=np.where(mask,out[:,:,0],-1e9).argmax(axis=-1);best=np.where(mask,b['benefit'],-1e9).max(axis=-1)
    actual=b['benefit'][np.arange(len(n)),selected]
    logits=np.where(mask,out[:,:,0]/.05,-1e9);prob=np.exp(logits-logits.max(axis=-1,keepdims=True))*mask
    prob/=np.maximum(prob.sum(axis=-1,keepdims=True),1e-20)
    target=np.exp(np.where(mask,b['benefit']/.05,-1e9)-np.where(mask,b['benefit']/.05,-1e9).max(axis=-1,keepdims=True))*mask
    target/=np.maximum(target.sum(axis=-1,keepdims=True),1e-20)
    return {'policy_ce':float((-np.sum(target*np.log(np.maximum(prob,1e-20)),axis=-1))[active].mean()),
            'uniform_ce':float(np.log(n[active]).mean()),'mean_best_known_regret':float((best-actual)[active].mean()),
            'best_known_accuracy':float((actual[active]>=best[active]-1e-6).mean()),
            'benefit_mse':float(np.sum((out[:,:,0]-(b['benefit']-b['reference_gain'][:,None] if objective=='b2_advantage' else b['benefit']))**2*mse_mask)/max(1,mse_mask.sum()))}


def ranking_metrics(p,b,action_ids):
    """Actual quantized tie-breaking; inactive/unresolved actions cannot win."""
    scores=M.forward(p,b['x'])[:,:,0]
    if len(action_ids)!=len(scores):raise ValueError('ranking case correspondence')
    regrets=[];informative=[]
    for values,mask,target,ids in zip(scores,b['mask'],b['benefit'],action_ids):
        known=np.flatnonzero(mask>0)
        if not len(known):continue
        if any(i>=len(ids) for i in known):raise ValueError('ranking candidate correspondence')
        chosen=min(known,key=lambda i:(-int(np.rint(values[i]/M.QUANTIZATION)),ids[i]))
        regrets.append(float(max(target[known])-target[chosen]))
        informative.append(float(np.ptp(target[known]))>.001)
    if not regrets:raise ValueError('no resolved decisions')
    regrets=np.array(regrets);informative=np.array(informative)
    return {'mean_best_known_regret':float(regrets.mean()),'tie_aware_accuracy':float((regrets<=.001).mean()),
        'informative_panels':int(informative.sum()),
        'informative_regret':float(regrets[informative].mean()) if informative.any() else None,
        'informative_accuracy':float((regrets[informative]<=.001).mean()) if informative.any() else None}


def sampling_probabilities(cases,sampler):
    from collections import Counter
    owners=[r['component'] for r in cases]
    if sampler=='mechanism_uniform':
        from .mechanism_coverage import mechanism
        if any(r['provenance']['descriptor']['component']!=r['component'] for r in cases):
            raise ValueError('sampler descriptor component differs')
        owners=[r['component']+':'+mechanism(r['provenance']['descriptor'])['id'] for r in cases]
    sizes=Counter(owners);probabilities=np.array([1/sizes[g] for g in owners],np.float64);probabilities/=probabilities.sum()
    return owners,probabilities


def initial_parameters(seed,width,conditional,catalogue,benefit_initialization='random'):
    if benefit_initialization not in ('random','zero'):raise ValueError('unknown benefit initialization')
    parameters=M.initialize(seed,width,conditional=conditional,catalogue=catalogue)
    if benefit_initialization=='zero':
        if width!=0:raise ValueError('zero benefit initialization requires the linear controller')
        parameters['input.w'][:,0]=0;parameters['input.b'][0]=0
        for key in parameters:
            if key.startswith('policy.'):parameters[key].fill(0)
    return parameters


def train(dataset,directory,*,seed=0,width=32,epochs=20,batch_size=32,seconds=3500,max_steps=None,
          mode='pairwise',objective='terminal',semantic_weight=.05,representation='full',sampler='ancestry_uniform',
          components='full',selection_metric=None,fit_case_ids=None,diagnostic=False,conditional=False,witness_floor_weight=0,
          root_holdout=False,require_clean_teacher=False,benefit_only=False,benefit_initialization='random'):
    if not 0<seconds<=3600 or not 1<=epochs<=20 or not 1<=batch_size<=256 or not 0<=semantic_weight<=1:raise ValueError('training resource bound')
    if type(witness_floor_weight) not in (int,float) or not np.isfinite(witness_floor_weight) or not 0<=witness_floor_weight<=10:raise ValueError('invalid witness floor weight')
    if benefit_initialization not in ('random','zero'):raise ValueError('unknown benefit initialization')
    if benefit_initialization=='zero' and (not diagnostic or not benefit_only or width!=0):
        raise ValueError('zero benefit initialization requires diagnostic benefit-only linear fitting')
    import mlx.core as mx
    mx.set_memory_limit(24<<30)
    if sampler not in ('uniform','ancestry_uniform','mechanism_uniform'):raise ValueError('unknown sampler')
    if representation not in ('full','without_numbers','without_relations'):raise ValueError('unknown feature ablation')
    if any(type(v) is not bool for v in (root_holdout,require_clean_teacher,benefit_only)):
        raise ValueError('invalid diagnostic training option')
    if root_holdout and (not diagnostic or fit_case_ids is not None):raise ValueError('root holdout requires an unfiltered diagnostic')
    if benefit_only and width!=0:raise ValueError('benefit-only updates require the linear controller')
    data,source=load_data(dataset,require_clean_teacher=require_clean_teacher)
    selection_metric=CM.selection_metric(selection_metric)
    if components not in ('full','policy_only') or objective not in CM.OBJECTIVES:raise ValueError('training objective/selection')
    if type(diagnostic) is not bool or fit_case_ids is not None and not diagnostic:raise ValueError('fitting subsets are diagnostic only')
    cases={s:[r for r in source['cases'] if r['split']==s and 'tensors' in r] for s in data}
    if root_holdout:
        from .root_holdout import apply
        data,cases=apply(data,source)
    if fit_case_ids is not None:
        requested=list(fit_case_ids)
        eligible={r['id']:i for i,r in enumerate(cases.get('train',()))}
        if not requested or len(set(requested))!=len(requested) or any(k not in eligible for k in requested):raise ValueError('fitting subset must contain distinct admitted TRAIN cases')
        indices=[eligible[k] for k in requested]
        data['train']={k:v[indices] for k,v in data['train'].items()}
        cases['train']=[cases['train'][i] for i in indices]
    catalogue=source['identity']['budget']['catalogue']
    action_ids={s:[[a['id'] for a in r['actions']] for r in rows] for s,rows in cases.items()}
    disabled=[]
    if representation!='full':
        start,end=(16,88) if representation=='without_numbers' else (88,96)
        disabled=[offset+i for offset in (0,96,192,288) for i in range(start,end)]
        for part in data.values():
            part['x'][:,:,disabled]=0
            root_disabled=[i for i in disabled if i<96]
            part['semantic_left'][:,root_disabled]=0;part['semantic_right'][:,root_disabled]=0
    if 'train' not in data or not np.any(data['train']['mask']):raise ValueError('resolved fitting labels required')
    # Diagnostic runs select only on fitting observations and produce models
    # rejected by the search loader. A held partition may deliberately be absent.
    if not diagnostic and (set(data)!= {'train','validation'} or not np.any(data['validation']['mask'])):
        raise ValueError('independent validation partition required')
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    config={'dataset_id':source['id'],'seed':seed,'width':width,'epochs':epochs,'batch_size':batch_size,
            'sampler':sampler,'selection_metric':selection_metric,'mode':mode,'objective':objective,'semantic_weight':semantic_weight,'representation':representation,'lr':3e-4,'weight_decay':.01,
            'components':components,'diagnostic':diagnostic,'fit_case_ids':list(fit_case_ids) if fit_case_ids is not None else None,
            'conditional':conditional,'witness_floor_weight':witness_floor_weight,'metrics_schema':CM.VERSION,'metrics_sha256':sha(Path(CM.__file__)),
            'root_holdout':source['root_holdout']['id'] if root_holdout else None,'require_clean_teacher':require_clean_teacher,
            'root_holdout_sha256':sha(Path(__file__).with_name('root_holdout.py')) if root_holdout else None,
            'teacher_lineage_sha256':sha(Path(__file__).with_name('teacher_lineage.py')) if require_clean_teacher else None,
            'benefit_only':benefit_only,'benefit_initialization':benefit_initialization,
            'loader_sha256':sha(Path(__file__).with_name('controller_data.py')),'reference_convention':'first-root-factor/1','model_sha256':sha(Path(M.__file__)),'training_sha256':sha(Path(__file__))}
    owners,probabilities=sampling_probabilities(cases['train'],sampler)
    if sampler=='mechanism_uniform':
        config['sampler_mechanism_sha256']=sha(Path(__file__).with_name('mechanism_coverage.py'))
    config['sampler_owner_digest']=digest_json(owners)
    rng=np.random.default_rng(seed)
    if (directory/'checkpoint.json').exists():
        weights,manifest=M.load(directory);state=manifest['training']
        if state['configuration']!=config:raise ValueError('controller resume configuration differs')
        opt=manifest['optimizer'];path=directory/opt['file']
        if opt['file']!=opt['sha256']+'.safetensors' or sha(path)!=opt['sha256']:raise ValueError('optimizer checksum')
        values=read_tensors(path,{prefix+k:v.shape for prefix in ('m.','v.') for k,v in weights.items()})
        m={k:mx.array(values['m.'+k]) for k in weights};v={k:mx.array(values['v.'+k]) for k in weights}
        rng.bit_generator.state=state['rng']
    else:
        weights=initial_parameters(seed,width,conditional,catalogue,benefit_initialization)
        weights['input.w'][disabled]=0
        m={k:mx.zeros_like(mx.array(v)) for k,v in weights.items()};v={k:mx.zeros_like(mx.array(v)) for k,v in weights.items()}
        state={'configuration':config,'epoch':0,'position':0,'order':None,'step':0,'unimproved':0,
               'history':[],'updates':[],'best_validation':None,'initial_validation':None if diagnostic else CM.evaluate(weights,data['validation'],action_ids['validation'],objective=objective)}
    initial_weights=initial_parameters(seed,width,conditional,catalogue,benefit_initialization)
    initial_weights['input.w'][disabled]=0
    p={k:mx.array(v) for k,v in weights.items()};start=time.monotonic();last=start;jobs=0
    masks={k:np.ones_like(value) for k,value in weights.items()}
    if benefit_only:
        masks={k:np.zeros_like(value) for k,value in weights.items()}
        masks['input.w'][:,0]=1;masks['input.b'][0]=1
        for k in masks:
            if k.startswith('policy.'):masks[k].fill(1)
    update_masks={k:mx.array(v) for k,v in masks.items()}
    def checkpoint(best=False):
        state['rng']=rng.bit_generator.state
        return M.save(directory/'best' if best else directory,{k:np.asarray(v) for k,v in p.items()},width=width,training=state,
            optimizer=None if best else {**{'m.'+k:np.asarray(v) for k,v in m.items()},**{'v.'+k:np.asarray(z) for k,z in v.items()}})
    # Explicit precision preflight before any training updates.
    selected_split='train' if diagnostic else 'validation'
    sample={k:v[:2] for k,v in data[selected_split].items()}
    reference=M.forward(weights,sample['x']);accelerated=M.forward(p,mx.array(sample['x']),xp=mx)
    if not np.allclose(reference,np.asarray(accelerated),atol=1e-5,rtol=1e-4):raise ValueError('precision preflight; run MLX_ENABLE_TF32=0')
    while state['epoch']<epochs and (diagnostic or state['unimproved']<3):
        if state['order'] is None:
            n=len(data['train']['x']);state['order']=(rng.permutation(n) if sampler=='uniform' else rng.choice(n,size=n,replace=True,p=probabilities)).tolist()
        while state['position']<len(state['order']):
            if time.monotonic()-start>seconds-1 or max_steps is not None and jobs>=max_steps:
                checkpoint();return {'status':'checkpointed','step':state['step'],'epoch':state['epoch']}
            indices=state['order'][state['position']:state['position']+batch_size]
            b={k:mx.array(v[indices]) for k,v in data['train'].items()}
            value,grads=mx.value_and_grad(lambda w:M.loss(w,b,xp=mx,mode=mode,objective=objective,semantic_weight=semantic_weight,components=components,witness_floor_weight=witness_floor_weight))(p)
            if benefit_only:grads={k:g*update_masks[k] for k,g in grads.items()}
            norm=mx.sqrt(sum(mx.sum(g*g) for g in grads.values()));mx.eval(value,norm)
            if not np.isfinite(float(value)) or not np.isfinite(float(norm)):raise ValueError('non-finite training update')
            step=state['step']+1;clip=mx.minimum(1.,1./mx.maximum(norm,1e-12))
            for k in p:
                g=grads[k]*clip;m[k]=mx.contiguous(.9*m[k]+.1*g);v[k]=mx.contiguous(.999*v[k]+.001*g*g)
                decay=(1-3e-4*.01*update_masks[k]) if benefit_only else (1-3e-4*.01)
                p[k]=mx.contiguous(p[k]*decay-3e-4*(m[k]/(1-.9**step))/(mx.sqrt(v[k]/(1-.999**step))+1e-6))
            mx.eval(p,m,v);state['step']=step;state['position']+=len(indices);jobs+=1
            if diagnostic:state['updates'].append({'step':step,'loss':float(value),'gradient_norm':float(norm)})
            if time.monotonic()-last>=240:checkpoint();last=time.monotonic()
        weights={k:np.asarray(v) for k,v in p.items()}
        measured={**metrics(weights,data[selected_split],objective),**ranking_metrics(weights,data[selected_split],action_ids[selected_split]),
                  **CM.evaluate(weights,data[selected_split],action_ids[selected_split],objective=objective)}
        observation={'epoch':state['epoch']+1,'step':state['step'],selected_split:measured}
        state['history'].append(observation);score=measured[selection_metric]
        if score is None or not np.isfinite(score):raise ValueError('selection metric has no observed finite labels')
        improved=state['best_validation'] is None or score<state['best_validation']-1e-6
        if improved:state['best_validation']=score
        state['unimproved']=0 if improved else state['unimproved']+1
        state['epoch']+=1;state['position']=0;state['order']=None;checkpoint()
        if improved:checkpoint(True)
    weights={k:np.asarray(v) for k,v in p.items()};reference=M.forward(weights,data[selected_split]['x'])
    accelerated=M.forward(p,mx.array(data[selected_split]['x']),xp=mx);mx.eval(accelerated)
    parity=bool(np.allclose(reference,np.asarray(accelerated),atol=1e-5,rtol=1e-4))
    report={'schema':'controller-training/3','configuration':config,'parameters':sum(v.size for v in weights.values()),
            'history':state['history'],'initial_validation':state['initial_validation'],'numpy_mlx_parity':parity,
            'executed_steps':state['step'],'diagnostic_only':diagnostic,'selected_on':selected_split,
            'parameter_delta_l2':float(np.sqrt(sum(np.sum((weights[k].astype(np.float64)-initial_weights[k])**2) for k in weights))),
            'updates':state.get('updates',[]),
            'peak_memory_bytes':mx.get_peak_memory(),'seconds':time.monotonic()-start,'checkpoint_id':checkpoint()['id'],
            'production_promoted':False}
    if not parity:raise ValueError('controller parity failed')
    import json
    atomic(directory/'report.json',(json.dumps(report,indent=2)+'\n').encode());return report
