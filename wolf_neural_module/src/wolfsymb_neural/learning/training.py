"""Opt-in MLX AdamW training with resumable non-executable state and NumPy parity."""
import argparse
from dataclasses import asdict
import json
import os
from pathlib import Path
import time
import numpy as np
from . import model
from .features import Shape,trim_batch
from .checkpoint import atomic,save,load,read_tensors,sha
from .teacher import load_dataset,prepare


def losses(p,b,*,xp=np,max_depth=None,objective='legacy'):
    out=model.forward(p,b,xp=xp,max_depth=max_depth)
    if objective=='matched_controller':
        from .controller import loss
        predictions=xp.stack((out['policy'],out['cost'][:,:,0],xp.broadcast_to(out['stop'][:,None],out['policy'].shape)),axis=-1)
        return loss(p,b,xp=xp,predictions=predictions,semantic_weight=0)
    if objective!='legacy':raise ValueError('unsupported training objective')
    logits=xp.where(b['policy_mask']>0,out['policy'],-1e9)
    prob=model.softmax(logits,xp)
    valid=xp.sum(b['policy_mask'],axis=-1)>0
    policy=-xp.sum(xp.sum(b['policy_target']*xp.log(xp.maximum(prob,1e-20)),axis=-1)*valid)/xp.maximum(xp.sum(valid),1)
    value_prob=model.softmax(out['value'],xp)
    value=-xp.mean(xp.log(xp.maximum(value_prob[xp.arange(len(b['value_target'])),b['value_target']],1e-20)))
    stop=out['stop'];target=b['stop_target']
    stop_loss=xp.mean(xp.maximum(stop,0)-stop*target+xp.log(1+xp.exp(-xp.abs(stop))))
    residual=out['cost']-b['cost_target']
    residual=xp.where(b['cost_censored']>0,xp.minimum(residual,0),residual)
    cost=xp.sum(residual*residual*b['cost_mask'])/xp.maximum(xp.sum(b['cost_mask']),1)
    return policy+.1*value+.1*stop_loss+.01*cost


def metrics(p,data,mx,batch_size=8,*,matched=False):
    totals={};counts={}
    for offset in range(0,len(data['root']),batch_size):
        raw=trim_batch({k:v[offset:offset+batch_size] for k,v in data.items()});b={k:mx.array(v) for k,v in raw.items()}
        out=model.forward(p,b,xp=mx,max_depth=int(raw['level'].max()))
        mx.eval(out);out={k:np.asarray(v) for k,v in out.items()}
        logits=np.where(raw['policy_mask']>0,out['policy']/(.05 if matched else 1),-1e9);prob=model.softmax(logits,np)
        n=len(raw['root']);mask=raw['policy_mask'];target=raw['policy_target'];active=mask.sum(axis=-1)>0
        row_entropy=-np.sum(target*np.log(np.maximum(target,1e-20)),axis=-1)
        selected=logits.argmax(axis=-1);best=target.max(axis=-1)
        values={'policy_ce':float(np.mean(-np.sum(target*np.log(np.maximum(prob,1e-20)),axis=-1)[active])) if active.any() else 0.,
                'uniform_ce':float(np.mean(np.log(mask.sum(axis=-1)[active]))) if active.any() else 0.,
                'policy_kl':float(np.mean((-np.sum(target*np.log(np.maximum(prob,1e-20)),axis=-1)-row_entropy)[active])) if active.any() else 0.,
                'best_action_accuracy':float(np.mean((target[np.arange(n),selected]>=best-1e-7)[active])) if active.any() else 0.,
                'stop_accuracy':float(np.mean((out['stop']>=0)==(raw['stop_target']>.5)))}
        if matched:
            benefit=raw['benefit'];actual=benefit[np.arange(n),selected];best_known=np.where(mask>0,benefit,-1e9).max(axis=-1)
            values['mean_best_known_regret']=float(np.mean((best_known-actual)[active]))
        for k,v in values.items():
            weight=n if k=='stop_accuracy' else int(active.sum())
            totals[k]=totals.get(k,0)+weight*v;counts[k]=counts.get(k,0)+weight
    return {k:v/max(1,counts[k]) for k,v in totals.items()}


def train(dataset,directory,*,seed=0,epochs=20,batch_size=256,seconds=3500,max_steps=None,initial_checkpoint=None,
          search_control='action_ranking/1',objective='legacy'):
    if type(epochs) is not int or not 1<=epochs<=20 or type(batch_size) is not int or not 1<=batch_size<=256 or not 0<seconds<=3600:
        raise ValueError('invalid bounded training configuration')
    if search_control not in {'action_ranking/1','value_frontier/1'}:raise ValueError('unsupported search control')
    os.environ['MLX_ENABLE_TF32']='0'
    import mlx.core as mx
    mx.set_memory_limit(24<<30)
    data,description=load_dataset(dataset);shape=Shape(**description['identity']['shape'])
    if objective not in ('legacy','matched_controller') or (objective=='matched_controller' and description['identity'].get('training_objective')!=objective):
        raise ValueError('matched objective requires a matching data adapter')
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    initial_weights=initial_manifest=None
    if initial_checkpoint is not None:initial_weights,initial_manifest,_=load(initial_checkpoint)
    config={'dataset_id':description['id'],'seed':seed,'batch_size':batch_size,'epochs':epochs,
            'learning_rate':3e-4,'weight_decay':.01,'betas':[.9,.999],'epsilon':1e-6,'gradient_clip':1.,
            'precision':'float32;MLX_ENABLE_TF32=0',
            'model_source_sha256':sha(Path(model.__file__)),'training_source_sha256':sha(Path(__file__)),
            'initial_checkpoint_id':initial_manifest['id'] if initial_manifest else None}
    config['search_control']=search_control
    if objective!='legacy':
        from . import controller as matched_controller
        config['objective']=objective;config['matched_loss_sha256']=sha(Path(matched_controller.__file__))
    metric=lambda weights,values:metrics(weights,values,mx,matched=objective=='matched_controller')
    rng=np.random.default_rng(seed)
    if (directory/'checkpoint.json').exists():
        weights,manifest,_=load(directory);state=manifest['training']
        if state['configuration']!=config:raise ValueError('training resume identity/configuration differs')
        opt=manifest['optimizer'];path=directory/opt['file']
        if opt['file']!=opt['sha256']+'.safetensors' or sha(path)!=opt['sha256']:raise ValueError('optimizer checksum/path mismatch')
        expected={prefix+k:v.shape for prefix in ('m.','v.') for k,v in weights.items()}
        loaded=read_tensors(path,expected)
        m={k:mx.array(loaded['m.'+k]) for k in weights};v={k:mx.array(loaded['v.'+k]) for k in weights}
        rng.bit_generator.state=state['rng'];p={k:mx.array(v) for k,v in weights.items()}
    else:
        weights=initial_weights if initial_weights is not None else model.initialize(seed);p={k:mx.array(v) for k,v in weights.items()}
        m={k:mx.zeros_like(v) for k,v in p.items()};v={k:mx.zeros_like(v) for k,v in p.items()}
        state={'configuration':config,'epoch':0,'position':0,'order':None,'step':0,
               'best_validation':None,'unimproved':0,'history':[],
               'trained_catalogue':description['identity'].get('catalogue','v1')}
        state['initial_validation']=metric(p,data['validation'])
        state['search_control']=search_control
    sample=trim_batch({k:z[:1] for k,z in data['validation'].items()})
    reference=model.forward({k:np.asarray(z) for k,z in p.items()},sample)
    accelerated=model.forward(p,{k:mx.array(z) for k,z in sample.items()},xp=mx,max_depth=int(sample['level'].max()))
    if not all(np.allclose(reference[k],np.asarray(accelerated[k]),atol=1e-5,rtol=1e-4) for k in reference):
        raise ValueError('MLX precision preflight failed; launch a fresh process with MLX_ENABLE_TF32=0')
    started=time.monotonic();last_save=started;steps_this_job=0
    def checkpoint():
        state['rng']=rng.bit_generator.state
        return save(directory,{k:np.asarray(v) for k,v in p.items()},shape=shape,training=state,
                    optimizer={**{'m.'+k:np.asarray(v) for k,v in m.items()},**{'v.'+k:np.asarray(z) for k,z in v.items()}})
    while state['epoch']<epochs and state['unimproved']<3:
        if state['order'] is None:state['order']=rng.permutation(len(data['train']['root'])).tolist()
        while state['position']<len(state['order']):
            if time.monotonic()-started>seconds-10 or (max_steps is not None and steps_this_job>=max_steps):
                checkpoint();return {'status':'checkpointed','step':state['step'],'epoch':state['epoch']}
            indices=state['order'][state['position']:state['position']+batch_size]
            raw=trim_batch({k:z[indices] for k,z in data['train'].items()});b={k:mx.array(z) for k,z in raw.items()}
            depth=int(raw['level'].max())
            loss,grads=mx.value_and_grad(lambda w:losses(w,b,xp=mx,max_depth=depth,objective=objective))(p)
            norm=mx.sqrt(sum(mx.sum(g*g) for g in grads.values()))
            mx.eval(loss,norm)
            if not np.isfinite(float(loss)) or not np.isfinite(float(norm)):raise ValueError('non-finite loss/gradient; model not saved')
            clip=mx.minimum(1.,1./mx.maximum(norm,1e-12));step=state['step']+1
            for k in p:
                g=grads[k]*clip;m[k]=.9*m[k]+.1*g;v[k]=.999*v[k]+.001*g*g
                p[k]=p[k]*(1-3e-4*.01)-3e-4*(m[k]/(1-.9**step))/(mx.sqrt(v[k]/(1-.999**step))+1e-6)
                # Serialized state is row-major. Keep the live optimizer in the
                # same layout so resuming does not select different GEMM paths.
                p[k]=mx.contiguous(p[k]);m[k]=mx.contiguous(m[k]);v[k]=mx.contiguous(v[k])
            mx.eval(p,m,v)
            state['step']=step;state['position']+=len(indices);steps_this_job+=1
            state['last_loss']=float(loss)
            if time.monotonic()-last_save>=240:checkpoint();last_save=time.monotonic()
        observation={'epoch':state['epoch']+1,'train':metric(p,data['train']),
                     'validation':metric(p,data['validation']),'last_loss':state['last_loss']}
        state['history'].append(observation)
        score=observation['validation']['policy_ce']
        improved=state['best_validation'] is None or score<state['best_validation']-1e-5
        state['unimproved']=0 if improved else state['unimproved']+1
        if improved:state['best_validation']=score
        state['epoch']+=1;state['position']=0;state['order']=None
        checkpoint()
        if improved:save(directory/'best',{k:np.asarray(z) for k,z in p.items()},shape=shape,training=state)
        print(json.dumps({'seed':seed,**observation}),flush=True)
    weights={k:np.asarray(z) for k,z in p.items()}
    sample=trim_batch({k:z[:1] for k,z in data['validation'].items()})
    np_out=model.forward(weights,sample);mx_out=model.forward(p,{k:mx.array(z) for k,z in sample.items()},xp=mx,max_depth=int(sample['level'].max()))
    parity={k:bool(np.allclose(np_out[k],np.asarray(mx_out[k]),atol=1e-5,rtol=1e-4)) for k in np_out}
    report={'schema':'neural-training-pilot/1','seed':seed,'configuration':config,
            'parameters':sum(z.size for z in weights.values()),'history':state['history'],
            'initial_validation':state['initial_validation'],'numpy_mlx_parity':parity,
            'peak_memory_bytes':mx.get_peak_memory(),'job_seconds':time.monotonic()-started,
            'usage':'engineering_only','promotion_ready':False,'blockers':description['promotion_blockers'],
            'checkpoint_id':checkpoint()['id']}
    atomic(directory/'report.json',(json.dumps(report,indent=2)+'\n').encode())
    if not all(parity.values()):raise ValueError('NumPy/MLX parity failed; no promotion')
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare');p.add_argument('corpus',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--train',type=int,default=96);p.add_argument('--validation',type=int,default=32);p.add_argument('--seconds',type=int,default=3500)
    p.add_argument('--reservation-manifest',dest='reservation_manifests',action='append',type=Path,default=[])
    p=sub.add_parser('train');p.add_argument('dataset',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=0);p.add_argument('--epochs',type=int,default=20)
    p.add_argument('--batch-size',type=int,default=256);p.add_argument('--seconds',type=int,default=3500);p.add_argument('--max-steps',type=int)
    p.add_argument('--initial-checkpoint',type=Path)
    p.add_argument('--search-control',choices=['action_ranking/1','value_frontier/1'],default='action_ranking/1')
    p.add_argument('--objective',choices=['legacy','matched_controller'],default='legacy')
    a=parser.parse_args();kwargs=vars(a).copy();command=kwargs.pop('command')
    if command=='prepare':report=prepare(**kwargs)
    else:report=train(kwargs.pop('dataset'),kwargs.pop('output'),**kwargs)
    print(json.dumps({k:report[k] for k in ('schema','parameters','promotion_ready','status','step') if k in report},indent=2))


if __name__=='__main__':main()
