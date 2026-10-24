"""Bounded AdamW controller training, exact resume and native parity receipts."""
from pathlib import Path
import time
import numpy as np
from ..serialization import digest_json
from . import controller as M
from .controller_data import load as load_data
from .checkpoint import atomic,sha,read_tensors


def metrics(p,b,objective="terminal"):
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


def train(dataset,directory,*,seed=0,width=32,epochs=20,batch_size=32,seconds=3500,max_steps=None,
          mode='pairwise',objective='terminal',semantic_weight=.05,representation='full',sampler='ancestry_uniform'):
    if not 0<seconds<=3600 or not 1<=epochs<=20 or not 1<=batch_size<=256 or not 0<=semantic_weight<=1:raise ValueError('training resource bound')
    import mlx.core as mx
    mx.set_memory_limit(24<<30)
    if sampler not in ('uniform','ancestry_uniform'):raise ValueError('unknown sampler')
    if representation not in ('full','without_numbers','without_relations'):raise ValueError('unknown feature ablation')
    data,source=load_data(dataset)
    disabled=[]
    if representation!='full':
        start,end=(16,88) if representation=='without_numbers' else (88,96)
        disabled=[offset+i for offset in (0,96,192,288) for i in range(start,end)]
        for part in data.values():
            part['x'][:,:,disabled]=0
            root_disabled=[i for i in disabled if i<96]
            part['semantic_left'][:,root_disabled]=0;part['semantic_right'][:,root_disabled]=0
    if set(data)!= {'train','validation'} or any(not np.any(part['mask']) for part in data.values()):raise ValueError('independent validation partition required')
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    config={'dataset_id':source['id'],'seed':seed,'width':width,'epochs':epochs,'batch_size':batch_size,
            'sampler':sampler,'selection_metric':'policy_ce','mode':mode,'objective':objective,'semantic_weight':semantic_weight,'representation':representation,'lr':3e-4,'weight_decay':.01,
            'loader_sha256':sha(Path(__file__).with_name('controller_data.py')),'reference_convention':'first-root-factor/1','model_sha256':sha(Path(M.__file__)),'training_sha256':sha(Path(__file__))}
    from collections import Counter
    owners=[r['component'] for r in source['cases'] if r['split']=='train' and 'tensors' in r]
    sizes=Counter(owners);probabilities=np.array([1/sizes[g] for g in owners],np.float64);probabilities/=probabilities.sum()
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
        weights=M.initialize(seed,width)
        weights['input.w'][disabled]=0
        m={k:mx.zeros_like(mx.array(v)) for k,v in weights.items()};v={k:mx.zeros_like(mx.array(v)) for k,v in weights.items()}
        state={'configuration':config,'epoch':0,'position':0,'order':None,'step':0,'unimproved':0,
               'history':[],'best_validation':None,'initial_validation':metrics(weights,data['validation'],objective)}
    p={k:mx.array(v) for k,v in weights.items()};start=time.monotonic();last=start;jobs=0
    def checkpoint(best=False):
        state['rng']=rng.bit_generator.state
        return M.save(directory/'best' if best else directory,{k:np.asarray(v) for k,v in p.items()},width=width,training=state,
            optimizer=None if best else {**{'m.'+k:np.asarray(v) for k,v in m.items()},**{'v.'+k:np.asarray(z) for k,z in v.items()}})
    # Explicit precision preflight before any training updates.
    sample={k:v[:2] for k,v in data['validation'].items()}
    reference=M.forward(weights,sample['x']);accelerated=M.forward(p,mx.array(sample['x']),xp=mx)
    if not np.allclose(reference,np.asarray(accelerated),atol=1e-5,rtol=1e-4):raise ValueError('precision preflight; run MLX_ENABLE_TF32=0')
    while state['epoch']<epochs and state['unimproved']<3:
        if state['order'] is None:
            n=len(data['train']['x']);state['order']=(rng.permutation(n) if sampler=='uniform' else rng.choice(n,size=n,replace=True,p=probabilities)).tolist()
        while state['position']<len(state['order']):
            if time.monotonic()-start>seconds-1 or max_steps is not None and jobs>=max_steps:
                checkpoint();return {'status':'checkpointed','step':state['step'],'epoch':state['epoch']}
            indices=state['order'][state['position']:state['position']+batch_size]
            b={k:mx.array(v[indices]) for k,v in data['train'].items()}
            value,grads=mx.value_and_grad(lambda w:M.loss(w,b,xp=mx,mode=mode,objective=objective,semantic_weight=semantic_weight))(p)
            norm=mx.sqrt(sum(mx.sum(g*g) for g in grads.values()));mx.eval(value,norm)
            if not np.isfinite(float(value)) or not np.isfinite(float(norm)):raise ValueError('non-finite training update')
            step=state['step']+1;clip=mx.minimum(1.,1./mx.maximum(norm,1e-12))
            for k in p:
                g=grads[k]*clip;m[k]=mx.contiguous(.9*m[k]+.1*g);v[k]=mx.contiguous(.999*v[k]+.001*g*g)
                p[k]=mx.contiguous(p[k]*(1-3e-4*.01)-3e-4*(m[k]/(1-.9**step))/(mx.sqrt(v[k]/(1-.999**step))+1e-6))
            mx.eval(p,m,v);state['step']=step;state['position']+=len(indices);jobs+=1
            if time.monotonic()-last>=240:checkpoint();last=time.monotonic()
        weights={k:np.asarray(v) for k,v in p.items()};observation={'epoch':state['epoch']+1,'validation':metrics(weights,data['validation'],objective)}
        state['history'].append(observation);score=observation['validation']['policy_ce']
        improved=state['best_validation'] is None or score<state['best_validation']-1e-6
        if improved:state['best_validation']=score
        state['unimproved']=0 if improved else state['unimproved']+1
        state['epoch']+=1;state['position']=0;state['order']=None;checkpoint()
        if improved:checkpoint(True)
    weights={k:np.asarray(v) for k,v in p.items()};reference=M.forward(weights,data['validation']['x'])
    accelerated=M.forward(p,mx.array(data['validation']['x']),xp=mx);mx.eval(accelerated)
    parity=bool(np.allclose(reference,np.asarray(accelerated),atol=1e-5,rtol=1e-4))
    report={'schema':'controller-training/2','configuration':config,'parameters':sum(v.size for v in weights.values()),
            'history':state['history'],'initial_validation':state['initial_validation'],'numpy_mlx_parity':parity,
            'peak_memory_bytes':mx.get_peak_memory(),'seconds':time.monotonic()-start,'checkpoint_id':checkpoint()['id'],
            'production_promoted':False}
    if not parity:raise ValueError('controller parity failed')
    import json
    atomic(directory/'report.json',(json.dumps(report,indent=2)+'\n').encode());return report
